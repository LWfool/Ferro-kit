use std::path::Path;
use ferro_core::{matrix3_row_major, Frame, Trajectory};
use ferro_core::units::ASE_FS;
use nalgebra::Matrix3;
use std::fs::File;
use std::io::{BufWriter, Write};
use anyhow::{bail, Context, Result};
use crate::readers::util::symbol_case;

/// Which key carries the stress tensor in the comment line.
///
/// Both are legal extxyz and GPUMD reads either, but they are different
/// quantities: `stress` is eV/Å³ with ASE's sign (positive = tension), while
/// `virial` is eV with the sign [`ferro_core::Frame::stress`] already uses
/// (positive = compression). GPUMD prefers `virial` when a file carries both,
/// which is why the NEP path writes that one.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum StressKey {
    /// `stress="..."`, eV/Å³, negated on the way out (ASE convention).
    #[default]
    Stress,
    /// `virial="..."`, eV, `stress * V` with no sign change.
    Virial,
}

/// The columns and keys one frame writes beyond species and positions (review 2026-12-10
/// F3-3: they were a tuple of three bare bools, taken apart by position).
#[derive(Clone, Copy)]
struct Columns {
    masses: bool,
    charges: bool,
    magmoms: bool,
    /// The stress key and the tensor written under it
    stress: Option<(&'static str, Matrix3<f64>)>,
}

/// [`Columns`] for frame `fi`, or why the frame cannot be written.
fn frame_columns(frame: &Frame, fi: usize, stress_key: StressKey, drop_partial: bool) -> Result<Columns> {
    // Only ever one key: two keys are two facts that may contradict each other (the reader
    // cross-checks them for that reason), so there is no call to produce such a file.
    //   stress= is ASE's convention (positive = tension), hence negated
    //   virial= is eV with positive = compression, hence times the volume, sign kept
    let stress = match (&frame.stress, stress_key) {
        (None, _) => None,
        (Some(s), StressKey::Stress) => Some(("stress", -s)),
        (Some(_), StressKey::Virial) => {
            // Frame::virial refuses a stress without a cell (review 2026-11-06 A3-9)
            let v = frame.virial()
                .with_context(|| format!("frame {fi}: cannot write virial= (eV); write stress= instead"))?
                .expect("the frame has a stress");
            Some(("virial", v))
        }
    };
    // The per-atom columns are split on blanks, by ASE and by this crate's reader:
    // a label holding one would shift every column after it (review R2-8)
    if let Some(l) = frame.atoms().filter_map(|a| a.label).find(|l| l.contains(char::is_whitespace)) {
        bail!("frame {fi}: label '{l}' holds a blank, which the extxyz columns cannot carry");
    }
    // The masses used go along; ASE's get_velocities and this repository's reader divide by them,
    // so the round trip is lossless.
    // Masses are written too without velocities when an atom carries an explicit one (an isotope,
    // a dump mass column), or converting would drop it;
    // atoms without one get the element's mass, so the column is always full. An element with
    // neither is an error (review A-3; it used to be written as 1 amu)
    let has_mass = frame.velocities().is_some() || frame.atoms().any(|a| a.mass.is_some());
    if has_mass {
        for a in frame.atoms() {
            a.effective_mass().with_context(|| format!("frame {fi}: cannot write the masses column"))?;
        }
    }
    Ok(Columns {
        masses: has_mass,
        charges: super::partial_column("charge", frame, |a| a.charge.is_some(), fi, drop_partial)?,
        magmoms: super::partial_column("magnetic moment", frame, |a| a.magmom.is_some(), fi, drop_partial)?,
        stress,
    })
}

/// Writes extxyz, a multi-frame trajectory as consecutive blocks. `stress_key` picks the
/// stress key (see [`StressKey`]); with `drop_partial` a charge / magnetic-moment column
/// only some atoms carry is left out rather than refused (see `partial_column`).
pub fn write_extxyz_with(
    trajectory: &Trajectory,
    path: &Path,
    stress_key: StressKey,
    drop_partial: bool,
) -> Result<()> {
    let mut plan = ExtxyzPlan::new(stress_key, drop_partial);
    for frame in &trajectory.frames {
        plan.see(frame);
    }
    let mut w = plan.open(path)?;
    for frame in &trajectory.frames {
        w.write(frame)?;
    }
    w.finish()
}

/// The extxyz writer's first pass: what each frame writes is decided for every frame before
/// the file is created, so a refusal leaves no half-written file; the first frame refused is
/// reported.
pub(crate) struct ExtxyzPlan {
    stress_key: StressKey,
    drop_partial: bool,
    /// Frames seen
    n: usize,
    refused: Option<anyhow::Error>,
}

impl ExtxyzPlan {
    pub(crate) fn new(stress_key: StressKey, drop_partial: bool) -> Self {
        ExtxyzPlan { stress_key, drop_partial, n: 0, refused: None }
    }

    pub(crate) fn see(&mut self, frame: &Frame) {
        if self.refused.is_none() {
            self.refused = frame_columns(frame, self.n, self.stress_key, self.drop_partial).err();
        }
        self.n += 1;
    }

    /// The first refusal, or the file created and ready for the frames seen
    pub(crate) fn open(self, path: &Path) -> Result<ExtxyzWriter> {
        if let Some(e) = self.refused {
            return Err(e);
        }
        let file = File::create(path).with_context(|| format!("cannot create {}", path.display()))?;
        Ok(ExtxyzWriter { w: BufWriter::new(file), stress_key: self.stress_key, drop_partial: self.drop_partial, fi: 0 })
    }
}

/// The extxyz writer's second pass: the frames [`ExtxyzPlan`] saw, written in the same order.
pub(crate) struct ExtxyzWriter {
    w: BufWriter<File>,
    stress_key: StressKey,
    drop_partial: bool,
    /// Frames written so far
    fi: usize,
}

impl ExtxyzWriter {
    pub(crate) fn write(&mut self, frame: &Frame) -> Result<()> {
        // ExtxyzPlan refused the trajectory if any frame failed here
        let Columns { masses: has_mass, charges: has_charge, magmoms: has_magmom, stress } =
            frame_columns(frame, self.fi, self.stress_key, self.drop_partial)?;
        self.fi += 1;
        let w = &mut self.w;
        // Nine numbers in row-major order, the one place the layout is decided (array_order.rs)
        let nine = |m: &Matrix3<f64>| matrix3_row_major(m).map(|v| Num(v).to_string()).join(" ");
        // Line 1: atom count
        writeln!(w, "{}", frame.n_atoms())?;

        // Line 2: key=value comment
        let mut parts: Vec<String> = Vec::new();

        // Lattice (row-major: 9 values = rows a, b, c)
        if let Some(cell) = &frame.cell {
            parts.push(format!("Lattice=\"{}\"", nine(&cell.matrix)));
            let pbc = frame.pbc;
            parts.push(format!("pbc=\"{} {} {}\"",
                bool_str(pbc[0]), bool_str(pbc[1]), bool_str(pbc[2])));
        }

        // Properties spec
        let mut prop_spec = "species:S:1:pos:R:3".to_string();
        if frame.forces().is_some() { prop_spec.push_str(":forces:R:3"); }
        // 速度写成 ASE 认的 momenta（审查 A-2）：ASE 与 GPUMD 都不认 velocities 列。
        if has_mass { prop_spec.push_str(":masses:R:1"); }
        if frame.velocities().is_some() { prop_spec.push_str(":momenta:R:3"); }
        if has_charge { prop_spec.push_str(":charges:R:1"); }
        if has_magmom { prop_spec.push_str(":magmoms:R:1"); }
        // extxyz 的列是自描述的,故位点标签走自己的一列,species 保持纯元素。
        // 这是与 LAMMPS dump 的区别:那边没地方放第二个名字,只能折进 element 列
        let has_label = frame.atoms().any(|a| a.label.is_some());
        if has_label { prop_spec.push_str(":label:S:1"); }
        parts.push(format!("Properties={prop_spec}"));

        if let Some(e) = frame.energy { parts.push(format!("energy={}", Num(e))); }
        // frame.temperature 有意不写。reader 收它,writer 不写:filter / merge 的
        // 输入是 DeePMD npy 系统,那里根本没有温度,开了这个键之后产物里有没有
        // `Temperature=` 就取决于数据走的哪条路 —— 产物形态随来源而变,正是
        // issues.md 反复记的那类静默差异。等 convert 能直读 AIMD 输出时再一起开
        if let Some((key, t)) = stress {
            parts.push(format!("{key}=\"{}\"", nine(&t)));
        }

        writeln!(w, "{}", parts.join(" "))?;

        // Atom lines
        // set_forces / set_velocities keep one vector per atom, so `[i]` is in range
        let forces = frame.forces();
        let vels = frame.velocities();

        for (i, atom) in frame.atoms().enumerate() {
            write!(w, "{} {} {} {}",
                symbol_case(atom.element),
                Num(atom.position.x), Num(atom.position.y), Num(atom.position.z))?;

            if let Some(f) = forces.map(|f| f[i]) {
                write!(w, " {} {} {}", Num(f.x), Num(f.y), Num(f.z))?;
            }
            // Velocities imply has_mass; every mass was checked before the file was created
            if has_mass {
                let m = atom.effective_mass()?;
                write!(w, " {}", Num(m))?;
                if let Some(v) = vels.map(|v| v[i]) {
                    // Å/fs -> amu·Å/(ASE time unit)
                    let p = v * (m / ASE_FS);
                    write!(w, " {} {} {}", Num(p.x), Num(p.y), Num(p.z))?;
                }
            }
            if has_charge {
                // has_charge / has_magmom come from partial_column: every atom has one
                write!(w, " {}", Num(atom.charge.expect("partial_column checked")))?;
            }
            if has_magmom {
                write!(w, " {}", Num(atom.magmom.expect("partial_column checked")))?;
            }
            if has_label {
                // An atom without a label falls back to its element: an S column cannot be
                // left empty, or the columns would not line up
                write!(w, " {}", atom.label.unwrap_or(atom.element))?;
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

/// A number as the file writes it, `{:.10}`: -0.0 and 0.0 do not differ here, but
/// "-0.0000000000" reads like a bug. Written straight into the output rather than through a
/// String per number (review 2026-12-09 E3-3)
struct Num(f64);

impl std::fmt::Display for Num {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let v = if self.0 == 0.0 { 0.0 } else { self.0 };
        write!(f, "{v:.10}")
    }
}

fn bool_str(b: bool) -> &'static str { if b { "T" } else { "F" } }

#[cfg(test)]
mod tests {
    use super::*;
    use crate::readers::extxyz::read_extxyz;
    use ferro_core::{Atom, Cell, Frame, Trajectory};
    use nalgebra::Vector3;

    fn bcc_traj() -> Trajectory {
        let mut frame = crate::testutil::bcc_fe();
        frame.energy = Some(-17.43);
        frame.set_forces(Some(vec![
            Vector3::new(0.1, 0.0, 0.0),
            Vector3::new(-0.1, 0.0, 0.0),
        ])).unwrap();
        Trajectory::from_frame(frame)
    }

    /// A site label gets its own `label:S:1` column and species stays the bare element;
    /// lossless both ways.
    #[test]
    fn test_label_column_roundtrips_without_touching_species() {
        let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        for (elem, label) in [("P", "P_3"), ("O", "O_b"), ("Zn", "Zn")] {
            let mut a = Atom::new(elem, Vector3::new(0.0, 0.0, 0.0));
            a.label = Some(label.to_string());
            frame.add_atom(a);
        }
        let traj = Trajectory::from_frame(frame);

        let path = crate::testutil::tmp_path("label_col.extxyz");
        let p = &path;
        write_extxyz_with(&traj, p, StressKey::Stress, false).unwrap();

        let text = std::fs::read_to_string(p).unwrap();
        assert!(text.contains("label:S:1"), "Properties must declare the label column:\n{text}");
        let atom_line = text.lines().nth(2).unwrap();
        assert!(atom_line.starts_with("P "), "species is still the bare element: {atom_line}");
        assert!(atom_line.ends_with("P_3"), "the label is in its own column: {atom_line}");

        let back = read_extxyz(p).unwrap().0;
        let atoms: Vec<_> = back.frames[0].atoms().collect();
        assert_eq!(atoms[0].element, "P");
        assert_eq!(atoms[0].label, Some("P_3"));
        assert_eq!(atoms[1].element, "O");
        assert_eq!(atoms[1].label, Some("O_b"));
        assert_eq!(atoms[2].label, Some("Zn"));
    }

    // Review A-2: velocities are written as the momenta ASE reads (m·v, ASE time unit), with a
    // masses column. The anchor is the momenta ASE 3.29 writes for the same Å/fs velocities,
    // not this writer's round trip
    #[test]
    fn test_velocities_written_as_ase_momenta() {
        let cell = Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("O", Vector3::new(0.0, 0.0, 0.0)));
        frame.add_atom(Atom::new("H", Vector3::new(0.96, 0.0, 0.0)));
        let v = vec![Vector3::new(0.01, -0.02, 0.03), Vector3::new(0.1, 0.2, -0.3)];
        frame.set_velocities(Some(v.clone())).unwrap();
        let path = crate::testutil::tmp_path("ferro_momenta.extxyz");
        write_extxyz_with(&Trajectory::from_frame(frame), &path, StressKey::Stress, false).unwrap();

        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.contains(":masses:R:1:momenta:R:3"), "masses and momenta columns expected:\n{text}");
        assert!(!text.contains("velocities"), "no velocities column any more:\n{text}");
        let ase = [[1.62877910, -3.25755820, 4.88633731], [1.02619497, 2.05238994, -3.07858491]];
        for (line, want) in text.lines().skip(2).zip(ase) {
            let cols: Vec<f64> = line.split_whitespace().skip(5).map(|s| s.parse().unwrap()).collect();
            for k in 0..3 {
                assert!((cols[k] - want[k]).abs() < 1e-8, "momenta differ from ASE: {line}");
            }
        }
        // Round trip: the velocities ferro reads back are the ones written. The writer is fixed-
        // point {:.10} and momenta are ~10, so the error is ~1e-11, as when Å/fs was written
        let back = read_extxyz(&path).unwrap().0.frames.remove(0).velocities().unwrap().to_vec();
        for (a, b) in back.iter().zip(&v) {
            assert!((a - b).norm() < 1e-9, "round-trip velocity {a:?} != {b:?}");
        }
    }

    #[test]
    fn test_roundtrip() {
        let path = crate::testutil::tmp_path("bcc_rt.extxyz");
        let p = &path;
        let orig = bcc_traj();
        write_extxyz_with(&orig, p, StressKey::Stress, false).unwrap();

        let loaded = read_extxyz(p).unwrap().0;
        let f = loaded.first().unwrap();
        assert_eq!(f.n_atoms(), 2);
        assert_eq!(f.atom(0).element, "Fe");
        assert!((f.energy.unwrap() - (-17.43)).abs() < 1e-6);
        let forces = f.forces().unwrap();
        assert!((forces[0].x - 0.1).abs() < 1e-6);
    }
    #[test]
    fn test_stress_written_in_ase_sign() {
        // The anchor is the text ASE 3.29.0 writes for the same tensor, not this writer's own
        // round trip: with the sign flip missing on both sides, a round trip still passes.
        //   σ_ferro (positive = compressive) = -[[0.01,0.002,0.003],[...]]
        //   the stress= ASE writes for it must be +0.01 0.002 0.003 ...
        use nalgebra::Matrix3;
        let mut traj = bcc_traj();
        traj.frames[0].stress = Some(-Matrix3::new(
            0.01, 0.002, 0.003,
            0.002, 0.02, 0.004,
            0.003, 0.004, 0.03));
        let path = crate::testutil::tmp_path("stress_sign.extxyz");
        write_extxyz_with(&traj, &path, StressKey::Stress, false).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let line = text.lines().nth(1).unwrap();
        assert!(
            line.contains("stress=\"0.0100000000 0.0020000000 0.0030000000 \
0.0020000000 0.0200000000 0.0040000000 0.0030000000 0.0040000000 0.0300000000\""),
            "{line}");
        // No virial=: two keys would be two facts that can contradict each other
        assert!(!line.contains("virial="), "{line}");
    }

    #[test]
    fn test_virial_key_is_stress_times_volume() {
        // NEP 侧要 virial=:eV,正 = 压缩,故乘体积、不变号。锚点仍是外部换算式
        // (dpdata 1.0.2 的 virials = -V * stress_ase),不是本 writer 的往返。
        use nalgebra::Matrix3;
        let mut traj = bcc_traj();
        let vol = traj.frames[0].cell.as_ref().unwrap().volume();
        let sigma = Matrix3::new(0.01, 0.002, 0.003,
                                 0.002, 0.02, 0.004,
                                 0.003, 0.004, 0.03);
        traj.frames[0].stress = Some(-sigma);       // σ_ferro = -σ_ase
        let path = crate::testutil::tmp_path("virial_key.extxyz");
        write_extxyz_with(&traj, &path, StressKey::Virial, false).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let line = text.lines().nth(1).unwrap();
        assert!(line.contains("virial="), "{line}");
        assert!(!line.contains("stress="), "{line}");

        // 读回:reader 对 virial= 除体积、不变号,应回到 σ_ferro
        let back = read_extxyz(&path).unwrap().0;
        let s = back.first().unwrap().stress.unwrap();
        for i in 0..3 {
            for j in 0..3 {
                assert!((s[(i, j)] + sigma[(i, j)]).abs() < 1e-9);
            }
        }
        // 且文本里的数就是 -V*σ_ase
        let first: f64 = line.split("virial=\"").nth(1).unwrap()
            .split_whitespace().next().unwrap().parse().unwrap();
        assert!((first - (-vol * 0.01)).abs() < 1e-6, "{first}");
    }

    #[test]
    fn test_virial_without_cell_is_an_error() {
        use nalgebra::Matrix3;
        let mut traj = bcc_traj();
        traj.frames[0].cell = None;
        traj.frames[0].stress = Some(Matrix3::identity());
        let path = crate::testutil::tmp_path("virial_nocell.extxyz");
        let _ = std::fs::remove_file(&path);
        let e = write_extxyz_with(&traj, &path, StressKey::Virial, false)
            .unwrap_err();
        // Frame::virial's refusal, with the hint (review 2026-11-06 A3-9)
        let e = format!("{e:#}");
        assert!(e.contains("frame 0") && e.contains("without a cell") && e.contains("stress= instead"), "{e}");
        // The refusal used to come after File::create and leave a half-written file
        assert!(!path.exists(), "a refused write must not leave a file");
    }

    // Review A-3: the masses / momenta columns used to take 1 amu for an element with no mass
    #[test]
    fn test_masses_column_of_an_element_with_no_mass_is_an_error() {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("O", Vector3::zeros()));
        frame.add_atom(Atom::new("Xx", Vector3::new(1.0, 0.0, 0.0)));
        let path = crate::testutil::tmp_path("ferro_extxyz_nomass.extxyz");
        let _ = std::fs::remove_file(&path);
        // No velocities and no explicit mass: no masses column, nothing to look up
        write_extxyz_with(&Trajectory::from_frame(frame.clone()), &path, StressKey::Stress, false).unwrap();
        std::fs::remove_file(&path).unwrap();
        frame.set_velocities(Some(vec![Vector3::zeros(); 2])).unwrap();
        let e = write_extxyz_with(&Trajectory::from_frame(frame), &path, StressKey::Stress, false).unwrap_err();
        assert!(format!("{e:#}").contains("frame 0") && format!("{e:#}").contains("'Xx'"), "{e:#}");
        assert!(!path.exists(), "a refused write must not leave a file");
    }

    /// An explicit mass (deuterium here) used to be written only alongside velocities,
    /// so converting a structure without them lost it.
    #[test]
    fn test_explicit_mass_survives_without_velocities() {
        let mut frame = Frame::new();
        let mut d = Atom::new("H", Vector3::zeros());
        d.mass = Some(2.014);
        frame.add_atom(d);
        frame.add_atom(Atom::new("O", Vector3::new(0.96, 0.0, 0.0)));
        let path = crate::testutil::tmp_path("ferro_extxyz_mass.extxyz");
        write_extxyz_with(&Trajectory::from_frame(frame), &path, StressKey::Stress, false).unwrap();
        let back = read_extxyz(&path).unwrap().0.frames.remove(0);
        assert_eq!(back.atom(0).mass, Some(2.014));
        // An atom without one gets the element's mass
        assert!((back.atom(1).mass.unwrap() - 15.999).abs() < 1e-3);
        // No explicit mass and no velocities: no column
        let mut plain = Frame::new();
        plain.add_atom(Atom::new("O", Vector3::zeros()));
        write_extxyz_with(&Trajectory::from_frame(plain), &path, StressKey::Stress, false).unwrap();
        assert!(!std::fs::read_to_string(&path).unwrap().contains("masses"));
    }

    /// The per-atom columns are split on blanks (ASE, this crate's reader), so a label
    /// holding one shifted every column after it. It is refused, naming the label.
    #[test]
    fn test_label_with_a_blank_is_refused() {
        let mut frame = Frame::new();
        let mut a = Atom::new("O", Vector3::zeros());
        a.label = Some("O a".into());
        frame.add_atom(a);
        let path = crate::testutil::tmp_path("ferro_extxyz_blank_label.xyz");
        let _ = std::fs::remove_file(&path);
        let e = write_extxyz_with(&Trajectory::from_frame(frame), &path, StressKey::Stress, false).unwrap_err();
        assert!(format!("{e:#}").contains("'O a'"), "{e:#}");
        assert!(!path.exists(), "a refused write must not leave a file");
    }
}
