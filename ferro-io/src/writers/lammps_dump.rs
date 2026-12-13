use std::path::Path;
use crate::readers::lammps_dump::LammpsUnits;
use ferro_core::{AtomRef, Frame, Trajectory};
use ferro_core::units::{convert_energy, convert_time, EnergyUnit, TimeUnit};
use std::fs::File;
use std::io::{BufWriter, Write};
use anyhow::{anyhow, bail, Context, Result};
use crate::readers::util::symbol_case;
use crate::lammps_box::{frame_box, lammps_cell, reduce_tilts, BoxParams};


/// Writes a frame's `ITEM: BOX BOUNDS` section: origin `lo` and box `params` from
/// `frame_box`, on the reduced basis (the positions go through the unreduced cell).
fn write_box(w: &mut impl Write, pbc: [bool; 3], lo: [f64; 3], params: BoxParams) -> std::io::Result<()> {
    let (lx, ly, lz, xy, xz, yz) = params;
    // The boundary flags follow pbc (the reader takes them), so a slab does not come back
    // periodic in z; a frame without a cell is ff, whatever its pbc says: the padded box is
    // no period (review 2026-12-10 F3-G2)
    let flags = pbc.map(|p| if p { "pp" } else { "ff" }).join(" ");

    let (bxy, bxz, byz) = reduce_tilts(lx, ly, xy, xz, yz);
    let is_triclinic = bxy != 0.0 || bxz != 0.0 || byz != 0.0;
    if is_triclinic {
        // A triclinic dump's six numbers are *_bound (the box enclosing the tilted cell), not
        // xlo/xhi: the tilt vectors push the box out of [0, l), and the bound takes that in.
        // Written as xlo/xhi, the reader's hi - lo gives too short an edge, and a round trip
        // stays green while both sides are wrong alike (the extxyz stress-sign trap)
        let tilts = [0.0, bxy, bxz, bxy + bxz];
        let (xlo_b, xhi_b) = (lo[0] + tilts.iter().copied().fold(f64::INFINITY, f64::min),
                              lo[0] + lx + tilts.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        let (ylo_b, yhi_b) = (lo[1] + byz.min(0.0), lo[1] + ly + byz.max(0.0));
        writeln!(w, "ITEM: BOX BOUNDS xy xz yz {flags}")?;
        writeln!(w, "{xlo_b:.10} {xhi_b:.10} {bxy:.10}")?;
        writeln!(w, "{ylo_b:.10} {yhi_b:.10} {bxz:.10}")?;
        writeln!(w, "{:.10} {:.10} {byz:.10}", lo[2], lo[2] + lz)?;
    } else {
        writeln!(w, "ITEM: BOX BOUNDS {flags}")?;
        writeln!(w, "{:.10} {:.10}", lo[0], lo[0] + lx)?;
        writeln!(w, "{:.10} {:.10}", lo[1], lo[1] + ly)?;
        writeln!(w, "{:.10} {:.10}", lo[2], lo[2] + lz)?;
    }
    Ok(())
}

/// The name an atom gets in a dump's single `element` column.
///
/// A dump has nowhere to put a second per-atom string, so a site label of the form
/// `<element>_<suffix>` (`P_3`, `O_b`) is folded into that column; the dump reader
/// splits it back apart, so the round trip is exact.
///
/// A label that does not start with `<element>_` is **not** folded: CIF/CP2K/QE site
/// names (`O1`, `Fe1`) would otherwise land in the element column and read back as
/// the bogus element `O1`.
pub fn dump_name<'a>(atom: AtomRef<'a>) -> &'a str {
    match atom.label {
        Some(label) if label.strip_prefix(atom.element).is_some_and(|s| s.starts_with('_')) => label,
        _ => atom.element,
    }
}

/// Writes a LAMMPS dump file.
/// Columns: id type element x y z [vx vy vz] [fx fy fz] \[q\] \[mass\]
/// The mass column is written when any atom of the frame carries an explicit mass; atoms
/// without one get their element's mass.
/// With `units` `None` a trajectory with velocities or forces is an error: the numbers written
/// depend on which `units` the LAMMPS reading them runs.
/// A frame with charges on some atoms only is an error; with `drop_partial` the q column is
/// left out (see `partial_column`).
pub fn write_lammps_dump(
    trajectory: &Trajectory,
    path: &Path,
    units: Option<LammpsUnits>,
    drop_partial: bool,
) -> Result<()> {
    let mut plan = DumpPlan::new(units, drop_partial);
    for frame in &trajectory.frames {
        plan.see(frame);
    }
    let mut w = plan.open(path)?;
    for frame in &trajectory.frames {
        w.write(frame)?;
    }
    w.finish()
}

/// What a frame of a dump can fail on, besides the whole-file checks of [`DumpPlan::open`]
enum Fault {
    Cell(anyhow::Error),
    Name(String),
    Mass(anyhow::Error),
}

/// The dump writer's first pass: every frame is seen before the file is created, so a refusal
/// leaves no half-written file, and the type numbers are fixed over the whole trajectory. The
/// refusals keep the order the writer always checked them in: units, a frame with no box, a
/// partial charge column, then frame by frame its cell, atom names and masses.
pub(crate) struct DumpPlan {
    units: Option<LammpsUnits>,
    drop_partial: bool,
    /// Frames seen
    n: usize,
    /// Whether any frame carries velocities or forces
    vectors: bool,
    /// The first frame with no cell and no atoms
    no_box: Option<usize>,
    /// The first partial charge column refused
    partial: Option<anyhow::Error>,
    /// The first frame that fails a check of its own
    fault: Option<(usize, Fault)>,
    /// The names of the type numbers, in the order met
    elem_types: Vec<String>,
}

impl DumpPlan {
    pub(crate) fn new(units: Option<LammpsUnits>, drop_partial: bool) -> Self {
        DumpPlan { units, drop_partial, n: 0, vectors: false, no_box: None, partial: None, fault: None, elem_types: Vec::new() }
    }

    pub(crate) fn see(&mut self, f: &Frame) {
        let k = self.n;
        self.n += 1;
        self.vectors |= f.velocities().is_some() || f.forces().is_some();
        if self.no_box.is_none() && f.cell.is_none() && f.n_atoms() == 0 {
            self.no_box = Some(k);
        }
        if self.partial.is_none() {
            self.partial = super::partial_column("charge", f, |a| a.charge.is_some(), k, self.drop_partial).err();
        }
        if self.fault.is_none() {
            self.fault = frame_fault(f, k).map(|fault| (k, fault));
        }
        // type 编号在**整条轨迹**上确定一次。逐帧重建会让编号跟着「该帧碰巧先出现
        // 哪个名字」走 —— 元素只有几种时看不出来,但写位点标签时(某帧恰好没有 P_4)
        // 同一个 type 会在不同帧指向不同的东西
        // Names in symbol case, as the reader requires (`fe_3` -> `Fe_3`); `fe` and `Fe` are one type
        for atom in f.atoms() {
            let name = symbol_case(dump_name(atom));
            if !self.elem_types.iter().any(|e| *e == name) {
                self.elem_types.push(name.into_owned());
            }
        }
    }

    /// The first refusal, or the file created and ready for the frames seen
    pub(crate) fn open(self, path: &Path) -> Result<DumpWriter> {
        let path_ = path.display();
        // 先查再建文件，免得报错后留下一个空文件
        if self.units.is_none() && self.vectors {
            bail!(
                "{path_}: the trajectory carries velocities/forces, and their numbers in a dump depend \
                 on the LAMMPS `units` the reader will use; give it explicitly \
                 (CLI: --units real|metal, Python: units=\"real\"|\"metal\")"
            );
        }
        if let Some(k) = self.no_box {
            // the box would be the bounding box of nothing, ±f64::MAX (review R2-10)
            bail!("{path_}: frame {k} has no cell and no atoms, so no box to write");
        }
        if let Some(e) = self.partial {
            return Err(e);
        }
        match self.fault {
            None => {}
            Some((_, Fault::Cell(e))) => return Err(e),
            Some((k, Fault::Name(name))) => {
                bail!("{path_}: frame {k}: atom name {name:?} is not one word, as the dump's element column needs")
            }
            Some((k, Fault::Mass(e))) => return Err(e.context(format!("{path_}: frame {k}: cannot write the mass column"))),
        }
        let file = File::create(path).with_context(|| format!("cannot create {path_}"))?;
        let type_of = self.elem_types.into_iter().enumerate().map(|(i, e)| (e, i + 1)).collect();
        // real: Å/fs (no-op), metal: Å/fs → Å/ps by the factor that turns 1 ps into fs (×1000),
        // the reader's inverse. With units None a trajectory with velocities or forces was
        // refused at the start
        let vscale = match self.units {
            Some(LammpsUnits::Metal) => convert_time(1.0, TimeUnit::Picosecond, TimeUnit::Femtosecond),
            _ => 1.0,
        };
        // real: eV/Å → kcal/(mol·Å), metal: eV/Å (no-op)
        let fscale = match self.units {
            Some(LammpsUnits::Metal) => 1.0,
            // The reader's inverse, through the unit enum (review 2026-10-30 A4-L9)
            _ => convert_energy(1.0, EnergyUnit::EV, EnergyUnit::KcalPerMol),
        };
        Ok(DumpWriter { w: BufWriter::new(file), type_of, vscale, fscale, drop_partial: self.drop_partial, ts: 0 })
    }
}

/// A frame's own refusal: a singular cell, an atom name that is not one word, a mass column
/// an atom cannot fill.
fn frame_fault(f: &Frame, k: usize) -> Option<Fault> {
    // A singular cell fails the fractional conversion halfway through the file (review 2026-10-30 A1-L9)
    if let Some(c) = &f.cell
        && let Err(e) = c.check(&format!("frame {k}: the cell")) {
        return Some(Fault::Cell(e.into()));
    }
    // The element column is one whitespace-separated word: a name with a blank in it (or
    // none at all) would shift every column after it (review 2026-12-10 F3-G5)
    if let Some(a) = f.atoms().find(|a| dump_name(*a).is_empty() || dump_name(*a).contains(char::is_whitespace)) {
        return Some(Fault::Name(dump_name(a).to_string()));
    }
    // An atom with no mass of its own and none in the table would fail the mass column
    // halfway through the file
    if f.atoms().any(|a| a.mass.is_some()) {
        for a in f.atoms() {
            if let Err(e) = a.effective_mass() {
                return Some(Fault::Mass(e.into()));
            }
        }
    }
    None
}

/// The dump writer's second pass: the frames [`DumpPlan`] saw, written in the same order.
pub(crate) struct DumpWriter {
    w: BufWriter<File>,
    type_of: std::collections::HashMap<String, usize>,
    vscale: f64,
    fscale: f64,
    drop_partial: bool,
    /// Frames written so far: the step of a frame without one
    ts: usize,
}

impl DumpWriter {
    pub(crate) fn write(&mut self, frame: &Frame) -> Result<()> {
        let (w, ts, vscale, fscale) = (&mut self.w, self.ts, self.vscale, self.fscale);
        self.ts += 1;
        let n = frame.n_atoms();

        // 有原步号就写原步号，往返后时间相关分析的间隔检查仍看得到原来的步距
        writeln!(w, "ITEM: TIMESTEP")?;
        writeln!(w, "{}", frame.step.unwrap_or(ts as i64))?;
        writeln!(w, "ITEM: NUMBER OF ATOMS")?;
        writeln!(w, "{n}")?;

        let (lo, (lx, ly, lz, xy, xz, yz)) = frame_box(frame);
        let pbc = if frame.cell.is_some() { frame.pbc } else { [false; 3] };
        write_box(w, pbc, lo, (lx, ly, lz, xy, xz, yz))?;

        // ATOMS header
        // A frame's velocity / force arrays have one entry per atom (`set_velocities` checks)
        let vels = frame.velocities();
        let forces = frame.forces();
        let has_vel = vels.is_some();
        let has_force = forces.is_some();
        // DumpPlan refused the frame if its charges were partial and not to be dropped
        let has_charge = super::partial_column("charge", frame, |a| a.charge.is_some(), ts, self.drop_partial)?;
        let has_mass = frame.atoms().any(|a| a.mass.is_some());

        let mut header = "ITEM: ATOMS id type element x y z".to_string();
        if has_vel { header.push_str(" vx vy vz"); }
        if has_force { header.push_str(" fx fy fz"); }
        if has_charge { header.push_str(" q"); }
        if has_mass { header.push_str(" mass"); }
        writeln!(w, "{header}")?;

        let lammps_cell = lammps_cell(lx, ly, lz, xy, xz, yz);
        // The linear map from the cell to the LAMMPS canonical (lower-triangular) cell, the
        // rotation of ASE's `Prism.rot_mat`. Positions, velocities and forces **must take the
        // same map**: rotating positions alone leaves v and f in the old frame for a cell that is
        // not lower-triangular (ASE's lammpsdata / lammpsrun rotate all three).
        // writers/lammps_data.rs writes the same chain for positions only. Not shared: two
        // copies by R6, and this one also rotates vectors (review 2026-12-09 E3-6)
        // Inverted once per frame, not per vector (review 2026-11-06 A3-2)
        let to_frac = frame.cell.as_ref().map(|c| c.to_fractional_matrix()).transpose()?;
        let to_lammps = |v: nalgebra::Vector3<f64>| match &to_frac {
            Some(inv) => lammps_cell.fractional_to_cartesian(inv * v),
            None => v,
        };

        // The rotation is about the box origin: for a cell in a non-canonical orientation with a
        // nonzero origin, the translation to the origin must not rotate along
        let o = frame.cell.as_ref().map_or_else(nalgebra::Vector3::zeros, |c| c.origin);
        for (i, atom) in frame.atoms().enumerate() {
            let name = symbol_case(dump_name(atom));
            // A frame the plan did not see may hold a name it has no type number for
            let tp = *self.type_of.get(name.as_ref())
                .ok_or_else(|| anyhow!("frame {ts}: atom name {name} is in no frame the writer saw before the file was created"))?;
            let pos = to_lammps(atom.position - o) + o;

            write!(w, "{} {tp} {} {:.10} {:.10} {:.10}", i + 1, name, pos.x, pos.y, pos.z)?;
            if let Some(vv) = vels {
                let v = to_lammps(vv[i]);
                write!(w, " {:.10} {:.10} {:.10}", v.x * vscale, v.y * vscale, v.z * vscale)?;
            }
            if let Some(ff) = forces {
                let f = to_lammps(ff[i]);
                write!(w, " {:.10} {:.10} {:.10}", f.x * fscale, f.y * fscale, f.z * fscale)?;
            }
            if has_charge {
                // partial_column has made sure every atom has one
                write!(w, " {:.10}", atom.charge.expect("partial_column checked"))?;
            }
            if has_mass {
                write!(w, " {}", atom.effective_mass()?)?;
            }
            writeln!(w)?;
        }
        Ok(())
    }

    pub(crate) fn finish(mut self) -> Result<()> {
        self.w.flush()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::readers::lammps_dump::read_lammps_dump;
    use ferro_core::{Atom, Cell, Frame, Trajectory};
    use nalgebra::Vector3;

    fn bcc_traj() -> Trajectory {
        let frame = crate::testutil::bcc_fe();
        let mut traj = Trajectory::new();
        traj.add_frame(frame.clone());
        traj.add_frame(frame);
        traj
    }

    /// type 编号在整条轨迹上确定一次。逐帧重建时,某帧碰巧缺一个名字
    /// (标注轨迹里很常见:某帧没有 P_4)会让后续所有编号错位。
    #[test]
    fn test_type_numbering_is_stable_across_frames() {
        let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        let mk = |elems: &[&str]| {
            let mut f = Frame::with_cell(cell.clone(), [true; 3]);
            for (i, e) in elems.iter().enumerate() {
                f.add_atom(Atom::new(*e, Vector3::new(i as f64, 0.0, 0.0)));
            }
            f
        };
        // 帧 0 有 P_4,帧 1 没有 —— 逐帧编号会让帧 1 的 O_b 抢到 type 2
        let traj = Trajectory { frames: vec![mk(&["P_2", "P_4", "O_b"]), mk(&["P_2", "O_b"])],
                                metadata: Default::default() };

        let path = crate::testutil::tmp_path("type_stable.lammpstrj");
        let p = &path;
        write_lammps_dump(&traj, p, Some(LammpsUnits::Real), false).unwrap();

        let text = std::fs::read_to_string(p).unwrap();
        let mut seen: std::collections::HashMap<&str, &str> = std::collections::HashMap::new();
        for line in text.lines() {
            let c: Vec<&str> = line.split_whitespace().collect();
            if c.len() == 6 && c[0].parse::<usize>().is_ok()
                && let Some(prev) = seen.insert(c[2], c[1]) {
                assert_eq!(prev, c[1], "{} 的 type 编号在帧间变了", c[2]);
            }
        }
        assert_eq!(seen.len(), 3, "三种名字各自一个稳定编号: {seen:?}");
    }

    #[test]
    fn test_roundtrip() {
        use crate::readers::lammps_dump::LammpsUnits;
        let path = crate::testutil::tmp_path("bcc_rt.dump");
        let p = &path;
        let orig = bcc_traj();
        write_lammps_dump(&orig, p, Some(LammpsUnits::Real), false).unwrap();

        let loaded = read_lammps_dump(p, Some(LammpsUnits::Real)).unwrap().0;
        assert_eq!(loaded.n_frames(), 2);
        let f = loaded.first().unwrap();
        assert_eq!(f.n_atoms(), 2);
        assert_eq!(f.atom(0).element, "Fe");
    }

    /// An explicit mass (an isotope) survives a dump round trip; the other atoms get their
    /// element's mass in the column and read back with none of their own; no column at all
    /// when no atom has one (review C2-4).
    #[test]
    fn an_explicit_mass_survives_a_roundtrip() {
        let mut traj = bcc_traj();
        let path = crate::testutil::tmp_path(&format!("mass_rt_{}.dump", std::process::id()));
        write_lammps_dump(&traj, &path, Some(LammpsUnits::Real), false).unwrap();
        assert!(!std::fs::read_to_string(&path).unwrap().contains("mass"));

        for frame in &mut traj.frames {
            frame.sites_mut()[0].mass = Some(57.9353);
        }
        write_lammps_dump(&traj, &path, Some(LammpsUnits::Real), false).unwrap();
        let back = read_lammps_dump(&path, Some(LammpsUnits::Real)).unwrap().0;
        let f = back.first().unwrap();
        assert_eq!((f.atom(0).mass, f.atom(1).mass), (Some(57.9353), None));

        // An atom with no mass anywhere is refused before the file is created
        let _ = std::fs::remove_file(&path);
        traj.frames[1].add_atom(Atom::new("Xx", Vector3::new(0.5, 0.5, 0.0)));
        let e = write_lammps_dump(&traj, &path, Some(LammpsUnits::Real), false).unwrap_err();
        assert!(format!("{e:#}").contains("frame 1") && format!("{e:#}").contains("'Xx'"), "{e:#}");
        assert!(!path.exists(), "a refused write must not leave a file");
    }

    /// The dump reader splits `<element>_<suffix>` into element + label; the writer must
    /// fold it back, or a dump -> dump `convert` silently drops every site label.
    /// Labels not of that form (CIF / CP2K site names `O1`, `Fe1`) stay out of the column.
    #[test]
    fn test_site_labels_survive_a_roundtrip() {
        let mut traj = bcc_traj();
        for frame in &mut traj.frames {
            frame.sites_mut()[0].label = Some("Fe_3".into());
            frame.sites_mut()[1].label = Some("Fe1".into());
        }
        let path = crate::testutil::tmp_path(&format!("labels_rt_{}.dump", std::process::id()));
        write_lammps_dump(&traj, &path, Some(LammpsUnits::Real), false).unwrap();
        let back = read_lammps_dump(&path, Some(LammpsUnits::Real)).unwrap().0;
        let f = back.first().unwrap();
        assert_eq!((f.atom(0).element, f.atom(0).label), ("Fe", Some("Fe_3")));
        assert_eq!((f.atom(1).element, f.atom(1).label), ("Fe", None));
        // different names, different types: Fe_3 and Fe are two LAMMPS types
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains(" 1 Fe_3 ") && text.contains(" 2 Fe "), "{text}");
    }

    #[test]
    fn dump_name_folds_only_conforming_labels() {
        // CIF / CP2K / QE site names (O1, Fe1) do not follow <element>_<suffix>;
        // folded into the element column they would read back as the element "O1"
        let atom = |elem: &str, label: Option<&str>| {
            let mut a = ferro_core::Atom::new(elem, nalgebra::Vector3::zeros());
            a.label = label.map(str::to_string);
            a
        };
        assert_eq!(dump_name(atom("P", Some("P_3")).view()), "P_3");   // conforming: folded
        assert_eq!(dump_name(atom("O", Some("O1")).view()), "O");      // CIF site name: not folded
        assert_eq!(dump_name(atom("Fe", Some("Fe1")).view()), "Fe");   // CP2K kind name: not folded
        assert_eq!(dump_name(atom("Zn", Some("Zn")).view()), "Zn");    // same as the element
        assert_eq!(dump_name(atom("Ar", None).view()), "Ar");          // no label
    }

    /// 坐标转进 LAMMPS 规范胞时，速度与力必须跟着同一个变换走。
    ///
    /// 期望值取自**独立实现**：ASE 3.29.0 的 `Prism(cell).vector_to_lammps`
    /// （`ase/calculators/lammps/coordinatetransform.py`），断言写出的文本而非读回，
    /// 理由同下一个测试。`rotated` 是 a 沿 y 的纯旋转胞；`general` 三条边都不沿轴
    #[test]
    fn test_non_lower_triangular_cell_rotates_velocity_and_force() {
        type V = [f64; 3];
        // (名字, 晶胞行, 坐标, 速度 Å/fs, 力 eV/Å, ASE 给出的 r, v, f)
        type Case = (&'static str, [V; 3], V, V, V, [V; 3]);
        let cases: [Case; 2] = [
            ("rotated",
             [[0.0, 4.0, 0.0], [-4.0, 0.0, 0.0], [0.0, 0.0, 4.0]],
             [1.0, 2.0, 3.0], [0.5, 0.0, 0.0], [1.0, 0.0, 0.0],
             [[2.0, -1.0, 3.0], [0.0, -0.5, 0.0], [0.0, -1.0, 0.0]]),
            ("general",
             [[3.1, 0.4, -0.2], [0.7, 4.2, 0.5], [-0.3, 0.9, 5.3]],
             [1.2, -0.4, 2.5], [0.3, -0.7, 0.2], [-1.1, 0.6, 0.9],
             [[0.976982810926, -0.184550872348, 2.619436115402],
              [0.194758011328, -0.695518253611, 0.313566063083],
              [-1.069572685164, 0.845496016435, 0.721907720796]]),
        ];
        for (name, rows, r, v, f, want) in cases {
            let m = nalgebra::Matrix3::from_fn(|i, j| rows[i][j]);
            let mut frame = Frame::with_cell(Cell::from_matrix(m), [true; 3]);
            frame.add_atom(Atom::new("Si", Vector3::from(r)));
            frame.set_velocities(Some(vec![Vector3::from(v)])).unwrap();
            frame.set_forces(Some(vec![Vector3::from(f)])).unwrap();
            let path = crate::testutil::tmp_path(&format!("rot_{name}.dump"));
            // metal：力不换算，速度 Å/fs → Å/ps 乘 1000
            write_lammps_dump(&Trajectory::from_frame(frame), &path, Some(LammpsUnits::Metal), false).unwrap();

            let text = std::fs::read_to_string(&path).unwrap();
            let cols: Vec<f64> = text.lines().last().unwrap()
                .split_whitespace().skip(3).map(|s| s.parse().unwrap()).collect();
            let got = [
                [cols[0], cols[1], cols[2]],
                [cols[3] / 1000.0, cols[4] / 1000.0, cols[5] / 1000.0],
                [cols[6], cols[7], cols[8]],
            ];
            for (q, (g, w)) in ["坐标", "速度", "力"].iter().zip(got.iter().zip(want.iter())) {
                for k in 0..3 {
                    assert!((g[k] - w[k]).abs() < 1e-8, "{name} 的{q}第 {k} 分量：ferro {}，ASE {}", g[k], w[k]);
                }
            }
        }
    }

    /// 三斜时写出的六个数是 `*_bound`，不是 xlo/xhi。
    ///
    /// Asserted on the literal text rather than through a read-back: the reader
    /// applies the inverse of whatever the writer does, so a round-trip stays green
    /// even when both sides share the same wrong convention — the same trap as the
    /// extxyz stress sign. Expected values follow the LAMMPS dump spec,
    /// xlo_bound = xlo + MIN(0,xy,xz,xy+xz) and xhi_bound = xhi + MAX(...).
    #[test]
    fn test_triclinic_writes_bound_not_xlo_xhi() {
        // lx/ly/lz = 10/12/14, xy/xz/yz = 2/-3/1
        let cell = Cell::from_matrix(nalgebra::Matrix3::new(
            10.0, 0.0, 0.0,
            2.0, 12.0, 0.0,
            -3.0, 1.0, 14.0,
        ));
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("Si", Vector3::new(0.5, 0.5, 0.5)));
        let mut traj = Trajectory::new();
        traj.add_frame(frame);
        let path = crate::testutil::tmp_path("tri_w.dump");
        write_lammps_dump(&traj, &path, Some(crate::readers::lammps_dump::LammpsUnits::Metal), false).unwrap();

        let text = std::fs::read_to_string(&path).unwrap();
        let box_lines: Vec<&str> = text
            .lines()
            .skip_while(|l| !l.starts_with("ITEM: BOX BOUNDS"))
            .skip(1)
            .take(3)
            .collect();
        let nums: Vec<Vec<f64>> = box_lines
            .iter()
            .map(|l| l.split_whitespace().map(|s| s.parse().unwrap()).collect())
            .collect();
        // xlo_b = min(0,2,-3,-1) = -3 ; xhi_b = 10 + max(0,2,-3,-1) = 12
        let want = [[-3.0, 12.0, 2.0], [0.0, 13.0, -3.0], [0.0, 14.0, 1.0]];
        for (i, row) in want.iter().enumerate() {
            for (j, w) in row.iter().enumerate() {
                assert!(
                    (nums[i][j] - w).abs() < 1e-9,
                    "box line {i} field {j}: got {}, want {w} (bound, not xlo/xhi)",
                    nums[i][j]
                );
            }
        }
    }

    fn water() -> Frame {
        // 平面分子：z 方向包围盒厚度为 0
        let mut f = Frame::new();
        f.add_atom(Atom::new("O", Vector3::new(1.0, 2.0, 3.0)));
        f.add_atom(Atom::new("H", Vector3::new(1.76, 2.59, 3.0)));
        f.add_atom(Atom::new("H", Vector3::new(0.24, 2.59, 3.0)));
        f
    }

    // 审查 A3 + A15：无胞帧以前按包围盒尺寸写成 0..L、坐标不平移（原子在盒外），
    // 平面分子得到厚度 0 的盒子，边界还硬写 pp
    #[test]
    fn test_cellless_frame_gets_padded_box_and_ff() {
        let path = crate::testutil::tmp_path("ferro_dump_cellless.lammpstrj");
        write_lammps_dump(&Trajectory::from_frame(water()), &path, None, false).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("ITEM: BOX BOUNDS ff ff ff\n"), "无胞帧应写 ff ff ff：\n{text}");

        let f = read_lammps_dump(&path, None).unwrap().0.frames.remove(0);
        assert_eq!(f.pbc, [false; 3]);
        let [a, b, c] = f.cell.as_ref().unwrap().lengths();
        // 包围盒 1.52 × 0.59 × 0，每侧加 1 Å
        for (got, want) in [(a, 1.52 + 2.0), (b, 0.59 + 2.0), (c, 2.0)] {
            assert!((got - want).abs() < 1e-9, "盒长 {got}，应为 {want}");
        }
        for (x, y) in f.atoms().zip(water().atoms()) {
            assert!((x.position - y.position).norm() < 1e-9, "坐标应原样写出");
        }
    }

    /// Review 2026-12-10 F3-G5: a name that is not one word is refused before the file is
    /// created; written, it shifted every column after the element
    #[test]
    fn an_atom_name_that_is_not_one_word_is_refused() {
        let frame = |element: &str, label: Option<&str>| {
            let mut f = Frame::new();
            let mut a = Atom::new(element, Vector3::zeros());
            a.label = label.map(str::to_string);
            f.add_atom(a);
            f.add_atom(Atom::new("H", Vector3::new(1.0, 0.0, 0.0)));
            f
        };
        let path = crate::testutil::tmp_path("ferro_dump_two_words.lammpstrj");
        for (element, label) in [("O", Some("O_b c")), ("O b", None), ("", None)] {
            let _ = std::fs::remove_file(&path);
            let err = write_lammps_dump(&Trajectory::from_frame(frame(element, label)), &path, None, false).unwrap_err();
            assert!(format!("{err:#}").contains("not one word") && !path.exists(), "{element:?} {label:?}: {err:#}");
        }
        write_lammps_dump(&Trajectory::from_frame(frame("O", Some("O_b"))), &path, None, false).unwrap();
    }

    /// Review 2026-12-10 F3-G2: a frame with no cell but pbc set (built by hand, as from
    /// Python) is still written `ff`: the padded box is no period, and `pp` read back as one
    #[test]
    fn a_cellless_frame_is_ff_whatever_its_pbc() {
        let mut f = water();
        f.pbc = [true; 3];
        let path = crate::testutil::tmp_path("ferro_dump_cellless_pbc.lammpstrj");
        write_lammps_dump(&Trajectory::from_frame(f), &path, None, false).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("ITEM: BOX BOUNDS ff ff ff\n"), "{text}");
    }

    // 审查 A14：90° 的 cos 残留 1e-17 量级，以前让正交盒写成三斜
    #[test]
    fn test_orthogonal_cell_from_angles_is_not_triclinic() {
        let cell = Cell::from_lengths_angles(10.0, 11.0, 12.0, 90.0, 90.0, 90.0).unwrap();
        let mut f = Frame::with_cell(cell, [true; 3]);
        f.add_atom(Atom::new("O", Vector3::new(1.0, 2.0, 3.0)));
        let path = crate::testutil::tmp_path("ferro_dump_ortho.lammpstrj");
        write_lammps_dump(&Trajectory::from_frame(f), &path, None, false).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("ITEM: BOX BOUNDS pp pp pp\n"), "正交盒不应写倾斜量：\n{text}");
    }

    // 审查 A15：边界标志按 frame.pbc 写，slab（TTF）往返不变成 TTT
    #[test]
    fn test_boundary_flags_follow_pbc() {
        let cell = Cell::from_matrix(nalgebra::Matrix3::from_diagonal(&Vector3::new(10.0, 10.0, 30.0)));
        let mut f = Frame::with_cell(cell, [true, true, false]);
        f.add_atom(Atom::new("O", Vector3::new(1.0, 2.0, 3.0)));
        let path = crate::testutil::tmp_path("ferro_dump_slab.lammpstrj");
        write_lammps_dump(&Trajectory::from_frame(f), &path, None, false).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains("ITEM: BOX BOUNDS pp pp ff\n"), "slab 应写 pp pp ff：\n{text}");
        assert_eq!(read_lammps_dump(&path, None).unwrap().0.frames[0].pbc, [true, true, false]);
    }
    // 审查 A-12：盒子 lo ≠ 0 时往返丢原点，写出的盒子从 0 起而坐标保留原值，原子落到盒外
    #[test]
    fn test_box_origin_survives_roundtrip() {
        let ortho = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\nITEM: BOX BOUNDS pp pp pp\n\
                     1.5 11.5\n-2.0 8.0\n3.0 13.0\nITEM: ATOMS id type element x y z\n1 1 O 2.0 -1.0 12.0\n";
        let tri = "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n1\nITEM: BOX BOUNDS xy xz yz pp pp pp\n\
                   0.0 12.0 2.0\n-1.0 8.0 -1.0\n3.0 13.0 0.0\nITEM: ATOMS id type element x y z\n1 1 O 2.0 1.0 12.0\n";
        for (tag, text) in [("ortho", ortho), ("tri", tri)] {
            let src = crate::testutil::tmp_path(&format!("ferro_dump_origin_{tag}_in.lammpstrj"));
            let dst = crate::testutil::tmp_path(&format!("ferro_dump_origin_{tag}_out.lammpstrj"));
            std::fs::write(&src, text).unwrap();
            let a = read_lammps_dump(&src, None).unwrap().0;
            write_lammps_dump(&a, &dst, None, false).unwrap();
            let b = read_lammps_dump(&dst, None).unwrap().0;
            let (fa, fb) = (&a.frames[0], &b.frames[0]);
            let (ca, cb) = (fa.cell.as_ref().unwrap(), fb.cell.as_ref().unwrap());
            assert!((ca.origin - cb.origin).norm() < 1e-9, "{tag}: 原点应往返不变，{:?} → {:?}", ca.origin, cb.origin);
            assert!((ca.matrix - cb.matrix).norm() < 1e-9, "{tag}: 晶格应往返不变");
            assert!((fa.positions()[0] - fb.positions()[0]).norm() < 1e-9, "{tag}: 坐标应往返不变");
        }
        // 第一个盒子的原点就是 lo；三斜的原点是 lo_bound 减去倾斜外探量
        let src = crate::testutil::tmp_path("ferro_dump_origin_ortho_in.lammpstrj");
        let o = read_lammps_dump(&src, None).unwrap().0.frames[0].cell.as_ref().unwrap().origin;
        assert!((o - Vector3::new(1.5, -2.0, 3.0)).norm() < 1e-12, "正交盒原点应为 lo，实得 {o:?}");
    }
}
