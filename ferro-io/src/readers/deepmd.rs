//! DeePMD-kit system directory reader (the `set.*/*.npy` layout).
//!
//! The inverse of [`crate::writers::write_deepmd_npy`], returning a plain
//! [`Trajectory`] like every other reader — the filtering step downstream works
//! on `Trajectory`, so no dataset-specific type crosses a crate boundary.
//!
//! # Two dtypes in the wild
//!
//! dpdata writes `float32` when given `prec=np.float32` (its `deepmd/npy`
//! default is `float64`), ferro writes `float64`. Both are read;
//! the `float32` path widens on load. A file whose dtype is neither is an
//! error rather than a guess.
//!
//! # Shapes
//!
//! Arrays are stored two-dimensional (`reshape([nframes, -1])`), but nothing
//! forbids a `(nframes,)` energy written by hand, so the loader takes the total
//! element count and the frame count and derives the rest.
//!
//! # Virial
//!
//! `virial.npy` holds eV; [`ferro_core::Frame::stress`] holds eV/Å³. The volume
//! comes from `box.npy` (`|det|`) because a DeePMD system carries no
//! `volume.npy`. Reading a virial without a box is an error — there is nothing
//! to divide by.
//!
//! # nopbc
//!
//! dpdata writes a cluster as a `nopbc` marker plus an all-zero `box.npy`; that reads as
//! no cell. A zero box must hold for every frame of the system or for none, and needs the
//! marker. A virial next to it is dropped with a warning when all zeros, an error otherwise.

use crate::Notice;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use ferro_core::{matrix3_from_row_major, Cell, Trajectory};
use super::util::frame_on_prev_sites;
use nalgebra::Vector3;
use ndarray::ArrayD;
use ndarray_npy::read_npy;

/// Keys this reader maps onto `Frame`; anything else in a set is reported.
const KNOWN: &[&str] = &["coord", "box", "energy", "force", "virial"];

/// Reads a DeePMD system directory and reports data this reader cannot carry.
///
/// Keys such as `atom_ener.npy` have no home in `Frame`; they are named in the
/// warnings rather than dropped in silence, because a lost label looks exactly
/// like a label that was never computed.
pub fn read_deepmd_npy(dir: &Path) -> Result<(Trajectory, Vec<Notice>)> {
    let types = read_type_indices(&dir.join("type.raw"))?;
    // Optional to DeePMD-kit (its input.json can carry the map), required here: type.raw holds
    // only indices, and ferro reads no input.json, so without it no atom has an element
    // (review 2026-10-30 A1-L16)
    let map_path = dir.join("type_map.raw");
    if !map_path.is_file() {
        bail!("{}: no type_map.raw; ferro needs it to name the elements of type.raw's indices \
               (DeePMD-kit can take the map from input.json instead, which ferro does not read)",
              dir.display());
    }
    let type_map: Vec<String> =
        super::util::read_text(&map_path)?.split_whitespace().map(str::to_string).collect();
    let natoms = types.len();
    if natoms == 0 {
        bail!("{}: type.raw is empty", dir.display());
    }
    for t in &types {
        if *t >= type_map.len() {
            bail!(
                "{}: type.raw holds index {t} but type_map.raw has {} entries",
                dir.display(), type_map.len()
            );
        }
    }
    // Only the types type.raw uses: a type_map may list elements this system does not hold.
    // dpdata names the types of a dump read without a type_map `TYPE_0`, `TYPE_1`
    for (t, e) in type_map.iter().enumerate().filter(|(t, _)| types.contains(t)) {
        if e.strip_prefix("TYPE_").is_some_and(|d| d.parse::<usize>().is_ok()) {
            bail!("{}: type {t} is {e:?}, dpdata's placeholder for a type with no element; \
                   write its element in type_map.raw", map_path.display());
        }
        super::util::check_symbol_case(e).with_context(|| map_path.display().to_string())?;
    }
    let elements: Vec<&str> = types.iter().map(|t| type_map[*t].as_str()).collect();

    let sets = set_dirs(dir)?;
    // In a mixed-type system type.raw is an all-zero placeholder and the real types are in
    // each set's real_atom_types.npy; reading it as is would silently make every atom
    // type_map[0]. Refuse rather than read: reading without writing would let one filter pass
    // write it back in the standard layout, a better-hidden corruption (full support is on
    // dev/plan/io.md, "DeePMD mixed type")
    if let Some(set) = sets.iter().find(|s| s.join("real_atom_types.npy").exists()) {
        bail!(
            "{}: real_atom_types.npy marks a mixed-type system (type.raw there is only a \
             placeholder); ferro does not support the mixed-type layout yet",
            set.display()
        );
    }
    let nopbc = dir.join("nopbc").exists();

    let mut warnings = Vec::new();
    let mut traj = Trajectory::new();
    let mut system_zero_box: Option<bool> = None;

    for set in &sets {
        let coord = load(set, "coord")?
            .with_context(|| format!("{}: coord.npy is required", set.display()))?;
        if coord.len() % (natoms * 3) != 0 {
            bail!(
                "{}: coord.npy holds {} values, not a multiple of natoms*3 = {}",
                set.display(), coord.len(), natoms * 3
            );
        }
        let nf = coord.len() / (natoms * 3);

        let boxes = load(set, "box")?;
        let energy = load(set, "energy")?;
        let force = load(set, "force")?;
        let virial = load(set, "virial")?;

        for (key, arr, per_frame) in [
            ("box", &boxes, 9usize),
            ("energy", &energy, 1),
            ("force", &force, natoms * 3),
            ("virial", &virial, 9),
        ] {
            if let Some(v) = arr
                && v.len() != nf * per_frame {
                bail!(
                    "{}: {key}.npy holds {} values, expected {} for {nf} frame(s)",
                    set.display(), v.len(), nf * per_frame
                );
            }
        }
        if virial.is_some() && boxes.is_none() {
            bail!("{}: virial.npy without box.npy — no volume to divide by", set.display());
        }
        // dpdata writes a non-periodic system as `nopbc` plus an all-zero box: no cell, not a
        // zero-matrix one. Decided for the whole system, since the writer drops box.npy when any
        // frame has no cell (review 2026-11-22 D3-1)
        let mut virial = virial;
        let zero_box = match &boxes {
            Some(b) => {
                let zero: Vec<bool> = b.as_chunks::<9>().0.iter().map(|r| r.iter().all(|&x| x == 0.0)).collect();
                if let Some(k) = zero.iter().position(|&z| z)
                    && !nopbc {
                    bail!("{}: frame {k}: box.npy is all zeros, but there is no nopbc marker; \
                           a periodic cell cannot be zero", set.display());
                }
                // A set of 0 frames says nothing either way and decides nothing: it used to fix
                // the system as "not zero" and refuse the zero box of the next set (review
                // 2026-12-10 F2-G6)
                match zero.first().copied() {
                    Some(this) => {
                        if zero.iter().any(|&z| z != this) || system_zero_box.is_some_and(|z| z != this) {
                            bail!("{}: box.npy is all zeros on some frames and not on others", set.display());
                        }
                        system_zero_box = system_zero_box.or(Some(this));
                        this
                    }
                    None => false,
                }
            }
            None => false,
        };
        if zero_box
            && let Some(v) = &virial {
            if v.iter().any(|&x| x != 0.0) {
                bail!("{}: virial.npy with an all-zero box.npy, no volume to divide by", set.display());
            }
            let set_name = set.file_name().expect("set_dirs lists set.* by name").to_string_lossy();
            warnings.push(Notice::warning(None, format!(
                "{set_name}/virial.npy is all zeros next to an all-zero box.npy (no cell) and was dropped"
            )));
            virial = None;
        }

        for name in extra_keys(set)? {
            // The source shown is the system directory, so name the set relative to it
            let set_name = set.file_name().expect("set_dirs lists set.* by name").to_string_lossy();
            warnings.push(Notice::warning(None, format!(
                "{set_name}/{name}.npy is not carried by Frame and will be lost if this dataset is written back"
            )));
        }

        // Every length was checked against nf above: rows of 3 and of 9 leave no remainder
        let coord = coord.as_chunks::<3>().0;
        let force = force.as_deref().map(|f| f.as_chunks::<3>().0);
        let boxes = boxes.as_deref().map(|b| b.as_chunks::<9>().0);
        let virial = virial.as_deref().map(|v| v.as_chunks::<9>().0);
        for k in 0..nf {
            let atoms = k * natoms..(k + 1) * natoms;
            let positions = coord[atoms.clone()].iter().map(|&[x, y, z]| Vector3::new(x, y, z)).collect();
            let mut frame = frame_on_prev_sites(traj.frames.last(), elements.iter().map(|&e| (e, None)), positions);

            if let Some(b) = boxes.filter(|_| !zero_box) {
                let cell = Cell::from_matrix(matrix3_from_row_major(&b[k]));
                if let Some(v) = virial {
                    let m = cell.stress_from_virial(&matrix3_from_row_major(&v[k]))
                        .with_context(|| format!("{}: frame {k}", set.display()))?;
                    frame.stress = Some(m);
                }
                frame.cell = Some(cell);
                frame.pbc = [!nopbc; 3];
            }
            if let Some(e) = &energy {
                frame.energy = Some(e[k]);
            }
            if let Some(f) = force {
                frame.set_forces(Some(
                    f[atoms].iter().map(|&[x, y, z]| Vector3::new(x, y, z)).collect(),
                )).expect("one force per atom");
            }
            traj.add_frame(frame);
        }
    }

    if traj.frames.is_empty() {
        bail!("{}: no frames found under set.*", dir.display());
    }
    // `merge` / `filter` call this reader directly, past `read_as`'s check
    super::util::check_finite(&traj.frames, dir)?;
    Ok((traj, warnings))
}

/// `set.*` subdirectories in name order, which is also frame order.
fn set_dirs(dir: &Path) -> Result<Vec<PathBuf>> {
    // An entry that cannot be read is an error, not skipped (review 2026-11-06 A2-33)
    let mut out: Vec<PathBuf> = std::fs::read_dir(dir)
        .and_then(|it| it.map(|e| e.map(|e| e.path())).collect::<std::io::Result<Vec<_>>>())
        .with_context(|| format!("cannot list {}", dir.display()))?
        .into_iter()
        .filter(|p| {
            p.is_dir()
                && p.file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(|n| n.starts_with("set."))
        })
        .collect();
    out.sort();
    if out.is_empty() {
        bail!("{}: no set.* directory (is this a DeePMD system?)", dir.display());
    }
    Ok(out)
}

fn extra_keys(set: &Path) -> Result<Vec<String>> {
    let mut out: Vec<String> = std::fs::read_dir(set)
        .and_then(|it| it.map(|e| e.map(|e| e.path())).collect::<std::io::Result<Vec<_>>>())
        .with_context(|| format!("cannot list {}", set.display()))?
        .into_iter()
        .filter_map(|p| {
            let stem = p.file_stem()?.to_str()?.to_string();
            (p.extension().and_then(|e| e.to_str()) == Some("npy")
                && !KNOWN.contains(&stem.as_str()))
            .then_some(stem)
        })
        .collect();
    out.sort();
    Ok(out)
}

fn load(set: &Path, key: &str) -> Result<Option<Vec<f64>>> {
    let path = set.join(format!("{key}.npy"));
    if !path.exists() {
        return Ok(None);
    }
    // float32 (dpdata with prec=np.float32) and float64 are both read; any other dtype is an error, not a guess
    match read_npy::<_, ArrayD<f64>>(&path) {
        // C order (numpy's default) is already the flat order wanted: take the buffer, not a
        // copy of it, which doubled the peak for coord / force (review 2026-12-09 E2-16)
        Ok(a) if a.is_standard_layout() => Ok(Some(a.into_raw_vec_and_offset().0)),
        Ok(a) => Ok(Some(a.iter().copied().collect())),
        Err(e64) => match read_npy::<_, ArrayD<f32>>(&path) {
            Ok(a) => Ok(Some(a.iter().map(|&x| x as f64).collect())),
            Err(_) => Err(anyhow::Error::new(e64))
                .with_context(|| format!("{}: not a float32/float64 .npy", path.display())),
        },
    }
}

fn read_type_indices(path: &Path) -> Result<Vec<usize>> {
    let text = super::util::read_text(path)?;
    // 一行一个还是一行全部都收：dpdata 的文档说是一行，np.savetxt 写的是一行一个
    text.split_whitespace()
        .map(|t| {
            t.parse::<usize>()
                .with_context(|| format!("{}: `{t}` is not an atom type index", path.display()))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::writers::write_deepmd_npy;
    use ferro_core::{Atom, Frame, Trajectory};
    use nalgebra::Matrix3;

    /// A C-order array hands over its buffer, a Fortran-order one is walked in logical order:
    /// both give the same flat row-major values (review 2026-12-09 E2-16)
    #[test]
    fn load_flattens_c_and_fortran_order_alike() {
        use ndarray::{Array2, ShapeBuilder};
        let d = crate::testutil::tmp_path("deepmd_npy_order");
        std::fs::create_dir_all(&d).unwrap();
        let values = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0];
        let c = Array2::from_shape_vec((2, 3), values.to_vec()).unwrap();
        let mut f = Array2::<f64>::zeros((2, 3).f());
        f.assign(&c);
        ndarray_npy::write_npy(d.join("c.npy"), &c).unwrap();
        ndarray_npy::write_npy(d.join("f.npy"), &f).unwrap();
        assert_eq!(load(&d, "c").unwrap().unwrap(), values);
        assert_eq!(load(&d, "f").unwrap().unwrap(), values);
    }

    #[test]
    fn a_missing_type_map_says_why_it_is_needed() {
        let d = crate::testutil::tmp_path("deepmd_no_map");
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("type.raw"), "0\n").unwrap();
        let _ = std::fs::remove_file(d.join("type_map.raw"));
        let err = format!("{:#}", read_deepmd_npy(&d).unwrap_err());
        assert!(err.contains("no type_map.raw") && err.contains("input.json"), "{err}");
    }
    use ndarray::Array2;
    use ndarray_npy::write_npy;

    fn demo() -> Trajectory {
        let cell = Cell::from_matrix(Matrix3::from_row_slice(&[
            5.0, 0.0, 0.0, 0.1, 6.0, 0.0, 0.2, 0.3, 7.0,
        ]));
        let mut frames = Vec::new();
        for k in 0..3 {
            let mut f = Frame::with_cell(cell.clone(), [true; 3]);
            f.set_atoms(vec![
                Atom::new("O", Vector3::new(k as f64, 0.5, 0.25)),
                Atom::new("Si", Vector3::new(1.0, 0.0, 0.0)),
            ]);
            f.energy = Some(-10.0 - k as f64);
            f.set_forces(Some(vec![
                Vector3::new(0.5, -0.25, 0.125),
                Vector3::new(-0.5, 0.25, -0.125),
            ])).unwrap();
            // 故意不对称：对称矩阵测不出 virial 被转置
            f.stress = Some(Matrix3::from_row_slice(&[
                1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0 + k as f64,
            ]));
            frames.push(f);
        }
        Trajectory { frames, metadata: Default::default() }
    }

    /// A path that does not exist yet, so the writer creates the directory itself; not
    /// `testutil::fresh_dir`, which leaves an empty one (review 2026-12-10 F2-16)
    fn scratch(name: &str) -> PathBuf {
        let d = crate::testutil::tmp_path(name);
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    #[test]
    fn round_trip_preserves_every_label() {
        let d = scratch("ferro_dp_rt");
        let a = demo();
        write_deepmd_npy(&a, &d).unwrap();
        let (b, warn) = read_deepmd_npy(&d).unwrap();
        assert!(warn.is_empty(), "{warn:?}");
        assert_eq!(b.n_frames(), a.n_frames());
        assert!(b.frames.iter().all(|f| f.shares_sites_with(&b.frames[0])), "frames share one site table as read (E2-18)");
        for (x, y) in a.frames.iter().zip(&b.frames) {
            assert_eq!(x.n_atoms(), y.n_atoms());
            for (p, q) in x.atoms().zip(y.atoms()) {
                assert_eq!(p.element, q.element);
                assert_eq!(p.position, q.position);
            }
            assert_eq!(x.energy, y.energy);
            assert_eq!(x.forces(), y.forces());
            assert_eq!(x.cell.as_ref().unwrap().matrix, y.cell.as_ref().unwrap().matrix);
            // stress -> virial -> stress 经过一次乘除体积，不要求逐位相同
            let (s, t) = (x.stress.unwrap(), y.stress.unwrap());
            assert!((s - t).abs().max() < 1e-12, "{s} vs {t}");
        }
        // 往返一致还不够：读写两边同时转置也能往返。直接看盘上的布局 ——
        // box 与 virial 都是行优先，第 0 帧第二个数是 [0][1]，不是 [1][0]
        let set = d.join("set.000");
        let boxes: Array2<f64> = read_npy(set.join("box.npy")).unwrap();
        let virial: Array2<f64> = read_npy(set.join("virial.npy")).unwrap();
        let cell = a.frames[0].cell.as_ref().unwrap();
        assert_eq!(boxes[[0, 3]], cell.matrix[(1, 0)], "box.npy 应为行优先（第二行首个数是 b_x）");
        let v = cell.volume();
        assert!((virial[[0, 1]] - 2.0 * v).abs() < 1e-9, "virial.npy[0][1] 应为 σ_xy·V，不是 σ_yx·V");
        assert!((virial[[0, 3]] - 4.0 * v).abs() < 1e-9, "virial.npy[0][3] 应为 σ_yx·V");
    }

    /// dpdata writes `box.npy` for a non-periodic system too; reading it back and
    /// writing it out again must keep the `nopbc` marker.
    #[test]
    fn nopbc_with_a_box_survives_a_round_trip() {
        let (a, b) = (scratch("ferro_dp_nopbc_rt_a"), scratch("ferro_dp_nopbc_rt_b"));
        write_deepmd_npy(&demo(), &a).unwrap();
        // 补上 nopbc 标记，即 dpdata 产出的团簇 system：有 box.npy，也有 nopbc
        std::fs::write(a.join("nopbc"), "").unwrap();
        let t = read_deepmd_npy(&a).unwrap().0;
        assert!(t.frames.iter().all(|f| f.pbc == [false; 3]), "读入的 nopbc 体系应三向非周期");
        write_deepmd_npy(&t, &b).unwrap();
        assert!(b.join("nopbc").exists(), "写回后 nopbc 标记丢失，团簇变成了周期体系");
        assert!(b.join("set.000/box.npy").exists(), "box.npy 应照原样保留");
        let u = read_deepmd_npy(&b).unwrap().0;
        assert!(u.frames.iter().all(|f| f.pbc == [false; 3]), "再读回应仍为非周期");
    }

    /// dpdata's own non-periodic layout, `nopbc` plus an all-zero `box.npy`, reads as no cell, and
    /// writing it back leaves `box.npy` out (review 2026-11-22 D3-1)
    #[test]
    fn nopbc_with_a_zero_box_reads_as_no_cell() {
        let (a, b) = (scratch("ferro_dp_nopbc_zero_a"), scratch("ferro_dp_nopbc_zero_b"));
        write_deepmd_npy(&demo(), &a).unwrap();
        std::fs::write(a.join("nopbc"), "").unwrap();
        std::fs::remove_file(a.join("set.000/virial.npy")).unwrap();
        write_npy(a.join("set.000/box.npy"), &Array2::<f64>::zeros((3, 9))).unwrap();
        let t = read_deepmd_npy(&a).unwrap().0;
        assert!(t.frames.iter().all(|f| f.cell.is_none() && f.pbc == [false; 3]), "a zero box under nopbc is no cell");
        write_deepmd_npy(&t, &b).unwrap();
        assert!(b.join("nopbc").exists() && !b.join("set.000/box.npy").exists(), "written back without box.npy");
    }

    /// A virial needs a volume; an all-zero box under `nopbc` has none. An all-zero virial
    /// there is a placeholder and is dropped with a warning
    #[test]
    fn a_virial_with_a_zero_box_is_an_error_unless_all_zero() {
        let d = scratch("ferro_dp_nopbc_zero_virial");
        write_deepmd_npy(&demo(), &d).unwrap();
        std::fs::write(d.join("nopbc"), "").unwrap();
        write_npy(d.join("set.000/box.npy"), &Array2::<f64>::zeros((3, 9))).unwrap();
        let err = read_deepmd_npy(&d).unwrap_err().to_string();
        assert!(err.contains("virial.npy with an all-zero box.npy"), "{err}");

        write_npy(d.join("set.000/virial.npy"), &Array2::<f64>::zeros((3, 9))).unwrap();
        let (t, warn) = read_deepmd_npy(&d).unwrap();
        assert!(t.frames.iter().all(|f| f.cell.is_none() && f.stress.is_none()));
        assert!(warn.iter().any(|w| w.message.contains("virial.npy is all zeros")), "{warn:?}");
    }

    /// A zero box without the `nopbc` marker is broken data, not a cluster
    #[test]
    fn a_zero_box_without_nopbc_is_an_error() {
        let d = scratch("ferro_dp_zero_box_pbc");
        write_deepmd_npy(&demo(), &d).unwrap();
        std::fs::remove_file(d.join("set.000/virial.npy")).unwrap();
        write_npy(d.join("set.000/box.npy"), &Array2::<f64>::zeros((3, 9))).unwrap();
        let err = read_deepmd_npy(&d).unwrap_err().to_string();
        assert!(err.contains("frame 0") && err.contains("no nopbc marker"), "{err}");
    }

    /// Zero and real boxes in one system would read as frames with and without a cell, and
    /// the writer would then drop every box
    #[test]
    fn zero_and_real_boxes_mixed_are_an_error() {
        let d = scratch("ferro_dp_nopbc_mixed_box");
        write_deepmd_npy(&demo(), &d).unwrap();
        std::fs::write(d.join("nopbc"), "").unwrap();
        std::fs::remove_file(d.join("set.000/virial.npy")).unwrap();
        let mut b: Array2<f64> = read_npy(d.join("set.000/box.npy")).unwrap();
        b.row_mut(0).fill(0.0);
        write_npy(d.join("set.000/box.npy"), &b).unwrap();
        let err = read_deepmd_npy(&d).unwrap_err().to_string();
        assert!(err.contains("all zeros on some frames"), "{err}");
    }

    /// Review 2026-12-10 F2-G6: a set of 0 frames says nothing about the box; it used to
    /// fix the system as "not a zero box", and the zero box of the next set was refused
    #[test]
    fn an_empty_set_does_not_decide_the_zero_box() {
        let d = scratch("ferro_dp_nopbc_empty_set");
        write_deepmd_npy(&demo(), &d).unwrap();
        std::fs::write(d.join("nopbc"), "").unwrap();
        std::fs::remove_file(d.join("set.000/virial.npy")).unwrap();
        write_npy(d.join("set.000/box.npy"), &Array2::<f64>::zeros((3, 9))).unwrap();
        std::fs::rename(d.join("set.000"), d.join("set.001")).unwrap();
        let coord: Array2<f64> = read_npy(d.join("set.001/coord.npy")).unwrap();
        std::fs::create_dir(d.join("set.000")).unwrap();
        write_npy(d.join("set.000/coord.npy"), &Array2::<f64>::zeros((0, coord.ncols()))).unwrap();
        write_npy(d.join("set.000/box.npy"), &Array2::<f64>::zeros((0, 9))).unwrap();
        let t = read_deepmd_npy(&d).unwrap().0;
        assert!(t.n_frames() == 3 && t.frames.iter().all(|f| f.cell.is_none()));
    }

    /// dpdata writes float32 with `prec=np.float32`; the reader must widen rather than refuse.
    #[test]
    fn float32_arrays_are_accepted() {
        let d = scratch("ferro_dp_f32");
        write_deepmd_npy(&demo(), &d).unwrap();
        let set = d.join("set.000");
        // Overwrite coord.npy with float32, as dpdata with prec=np.float32 writes it
        let a: Array2<f32> = Array2::from_shape_vec(
            (3, 6),
            vec![
                0.0, 0.5, 0.25, 1.0, 0.0, 0.0,
                1.0, 0.5, 0.25, 1.0, 0.0, 0.0,
                2.0, 0.5, 0.25, 1.0, 0.0, 0.0,
            ],
        )
        .unwrap();
        write_npy(set.join("coord.npy"), &a).unwrap();
        let t = read_deepmd_npy(&d).unwrap().0;
        assert_eq!(t.n_frames(), 3);
        assert_eq!(t.frames[2].positions()[0], Vector3::new(2.0, 0.5, 0.25));
    }

    #[test]
    fn unknown_keys_are_reported_not_dropped_silently() {
        let d = scratch("ferro_dp_extra");
        write_deepmd_npy(&demo(), &d).unwrap();
        let a: Array2<f64> = Array2::zeros((3, 2));
        write_npy(d.join("set.000").join("atom_ener.npy"), &a).unwrap();
        let (_, warn) = read_deepmd_npy(&d).unwrap();
        assert_eq!(warn.len(), 1);
        assert!(warn[0].message.contains("atom_ener"), "{warn:?}");
    }

    /// `merge` / `filter` call this reader directly, so it refuses a nan coordinate itself
    /// (review 2026-11-13 C1-12)
    #[test]
    fn a_nan_coordinate_is_an_error() {
        let d = scratch("ferro_dp_nan");
        let mut t = demo();
        t.frames[1].positions_mut()[1].x = f64::NAN;
        write_deepmd_npy(&t, &d).unwrap();
        let err = read_deepmd_npy(&d).unwrap_err().to_string();
        assert!(err.contains("frame 1, atom 1") && err.contains("not finite"), "{err}");
    }

    #[test]
    fn a_wrong_length_array_is_an_error() {
        let d = scratch("ferro_dp_bad");
        write_deepmd_npy(&demo(), &d).unwrap();
        let a: Array2<f64> = Array2::zeros((2, 9)); // 只有 2 帧，coord 有 3 帧
        write_npy(d.join("set.000").join("box.npy"), &a).unwrap();
        let err = read_deepmd_npy(&d).unwrap_err().to_string();
        assert!(err.contains("box.npy"), "{err}");
    }

    // 审查 A6：mixed type 的 type.raw 是全 0 占位，以前照读，所有原子都成了 type_map[0]
    #[test]
    fn a_mixed_type_system_is_refused() {
        let d = scratch("ferro_dp_mixed");
        write_deepmd_npy(&demo(), &d).unwrap();
        let a: Array2<i64> = Array2::zeros((3, 2));
        write_npy(d.join("set.000").join("real_atom_types.npy"), &a).unwrap();
        let err = format!("{:#}", read_deepmd_npy(&d).unwrap_err());
        assert!(err.contains("mixed") && err.contains("set.000"), "应点名 mixed 与 set，实得：{err}");
    }
}
