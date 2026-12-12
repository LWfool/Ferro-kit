use std::fmt::Write as _;
use ferro_core::Frame;
use anyhow::{Context, Result};

/// 单帧的三张结构卡片 `[(卡片名, 原文)]`：ATOMIC_SPECIES（质量 + 赝势文件名）、CELL_PARAMETERS 与
/// ATOMIC_POSITIONS（均为 angstrom），原文从卡片首行起、以换行结尾。`pseudos` 为 元素 → 赝势文件名，
/// 须覆盖帧内全部元素。`ferro.jobs` 生成 QE 任务用它，QE 卡片格式只此一份。
/// Each card is returned on its own, so the caller never has to split a joined text again.
pub fn qe_structure_cards(frame: &Frame, pseudos: &[(String, String)]) -> Result<Vec<(String, String)>> {
    // 无胞时 pw.x 拒收 ibrav = 0 的输入（审查 D-M9），宁可在写之前报错
    let cell = frame.cell.as_ref().context("QE input needs a periodic cell (CELL_PARAMETERS)")?;
    // A singular or non-finite cell, as the other structure writers refuse (review 2026-12-10 F3-G3)
    cell.check("the cell")?;

    let mut w = String::new();
    writeln!(w, "ATOMIC_SPECIES")?;
    for elem in frame.unique_elements() {
        // The atoms' own mass (explicit, else the table; neither is an error, never 1 amu,
        // review A-3). QE has one species per element, so one element with two masses
        // cannot be written
        let masses = frame.atoms().filter(|a| a.element == elem)
            .map(|a| a.effective_mass()).collect::<ferro_core::Result<Vec<f64>>>()?;
        // unique_elements lists the frame's own elements, so `masses` is not empty
        let mass = super::one_mass(&elem, &masses, "QE writes one species (one mass) per element")?;
        let pseudo = pseudos.iter().find(|(e, _)| *e == elem)
            .map(|(_, p)| p)
            .with_context(|| format!("no pseudopotential given for {elem}"))?;
        writeln!(w, "  {elem}  {mass}  {pseudo}")?;
    }
    let species = std::mem::take(&mut w);

    writeln!(w, "CELL_PARAMETERS {{angstrom}}")?;
    for i in 0..3 {
        let r = cell.matrix.row(i);
        writeln!(w, "  {:.10}  {:.10}  {:.10}", r[0], r[1], r[2])?;
    }
    let cell_parameters = std::mem::take(&mut w);

    writeln!(w, "ATOMIC_POSITIONS {{angstrom}}")?;
    // Relative to the cell origin (a LAMMPS lo), which pw.x has no place for; the same rule as
    // the VASP and CP2K writers (review 2026-11-13, user decision)
    for atom in frame.atoms() {
        let p = atom.position - cell.origin;
        writeln!(w, "  {}  {:.10}  {:.10}  {:.10}", atom.element, p.x, p.y, p.z)?;
    }
    Ok(vec![
        ("ATOMIC_SPECIES".into(), species),
        ("CELL_PARAMETERS".into(), cell_parameters),
        ("ATOMIC_POSITIONS".into(), w),
    ])
}


#[cfg(test)]
mod tests {
    use super::*;
    use crate::readers::qe::parse_qe_input_parts;
    use crate::readers::read_qe_input;
    use crate::testutil::write_tmp as tmp;
    use ferro_core::Atom;
    use nalgebra::Vector3;

    /// Review 2026-12-10 F3-G3: a singular or non-finite cell is refused, as the POSCAR, CIF,
    /// PDB and LAMMPS writers do
    #[test]
    fn a_cell_refused_by_check_is_an_error() {
        for m in [nalgebra::Matrix3::<f64>::zeros(), nalgebra::Matrix3::from_diagonal_element(f64::NAN)] {
            let mut frame = ferro_core::Frame::with_cell(ferro_core::Cell::from_matrix(m), [true; 3]);
            frame.add_atom(ferro_core::Atom::new("Fe", nalgebra::Vector3::zeros()));
            assert!(qe_structure_cards(&frame, &[("Fe".into(), "Fe.upf".into())]).is_err(), "{m}");
        }
    }

    #[test]
    fn test_cards_round_trip() {
        let cards = qe_structure_cards(&crate::testutil::bcc_fe(), &[("Fe".into(), "Fe.pbe.UPF".into())]).unwrap();
        let names: Vec<&str> = cards.iter().map(|(n, _)| n.as_str()).collect();
        assert_eq!(names, ["ATOMIC_SPECIES", "CELL_PARAMETERS", "ATOMIC_POSITIONS"]);
        for (name, text) in &cards {
            assert!(text.starts_with(name.as_str()) && text.ends_with('\n'), "{text}");
        }
        let cards: String = cards.iter().map(|(_, t)| format!("{t}\n")).collect();
        assert!(cards.contains("  Fe  55.845  Fe.pbe.UPF"), "{cards}");
        let text = format!("&SYSTEM\n  ibrav = 0, nat = 2, ntyp = 1\n/\n{cards}");
        let f = read_qe_input(&tmp("bcc_cards.qe", &text)).unwrap().frames.remove(0);
        assert_eq!(f.n_atoms(), 2);
        assert!((f.atom(1).position - Vector3::repeat(1.435)).norm() < 1e-9);
        let [a, ..] = f.cell.as_ref().unwrap().lengths();
        assert!((a - 2.87).abs() < 1e-9);
        // 卡片部分不含 namelist，拆分后原样落在 cards 里
        assert_eq!(parse_qe_input_parts(&text).unwrap().cards.trim_end(), cards.trim_end());
    }

    /// A box origin (a LAMMPS lo) is taken off: pw.x has no place for it
    #[test]
    fn positions_are_written_relative_to_the_cell_origin() {
        let mut cell = ferro_core::Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        cell.origin = Vector3::new(-5.0, -5.0, -5.0);
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("O", Vector3::new(-4.0, 0.0, 4.5)));
        let cards = qe_structure_cards(&frame, &[("O".to_string(), "O.UPF".to_string())]).unwrap();
        let pos = &cards.iter().find(|(n, _)| n == "ATOMIC_POSITIONS").unwrap().1;
        assert!(pos.contains("O  1.0000000000  5.0000000000  9.5000000000"), "{pos}");
    }

    /// ATOMIC_SPECIES fell back to 1 amu for an unknown element and ignored explicit
    /// masses (review R2-1; review A-3 removed that fallback from the other writers).
    #[test]
    fn test_species_mass_is_the_atoms_mass() {
        let with_masses = |masses: [Option<f64>; 2], element: &str| {
            let mut f = crate::testutil::bcc_fe();
            let atoms: Vec<Atom> = f.atoms().zip(masses).map(|(a, m)| {
                Atom { element: element.into(), mass: m, ..a.to_atom() }
            }).collect();
            f.set_atoms(atoms);
            f
        };
        let pseudo = |e: &str| [(e.to_string(), "X.UPF".to_string())];
        let species = |f: &Frame, e: &str| qe_structure_cards(f, &pseudo(e)).map(|c| c[0].1.clone());

        // An explicit mass (an isotope) is written, not the table's
        let s = species(&with_masses([Some(57.9353), Some(57.9353)], "Fe"), "Fe").unwrap();
        assert!(s.contains("  Fe  57.9353  X.UPF"), "{s}");
        // Written in full, not cut to 4 decimals; a difference within SAME_MASS_TOL is one mass
        let s = species(&with_masses([Some(57.93527425), Some(57.9352743)], "Fe"), "Fe").unwrap();
        assert!(s.contains("  Fe  57.93527425  X.UPF"), "{s}");
        // No mass anywhere is an error, never 1 amu
        let e = species(&with_masses([None, None], "Fe1"), "Fe1").unwrap_err();
        assert!(format!("{e:#}").contains("no mass for element 'Fe1'"), "{e:#}");
        // One species per element: two masses for one element cannot be written
        let e = species(&with_masses([Some(55.845), Some(57.9353)], "Fe"), "Fe").unwrap_err();
        // Worded as writers/lammps_data.rs words it, naming both masses (review 2026-11-06 A3-17)
        assert!(format!("{e:#}").contains("atoms of element Fe carry different masses (55.845 and 57.9353)"), "{e:#}");
        // The spread over all atoms counts: three masses each within the tolerance of the
        // first are twice it apart (review of C7-4)
        let mut f = with_masses([Some(57.0), Some(57.0 + 0.9e-6)], "Fe");
        let mut third = f.atom(0).to_atom();
        third.mass = Some(57.0 - 0.9e-6);
        third.position.x += 0.5;
        f.add_atom(third);
        let e = species(&f, "Fe").unwrap_err();
        assert!(format!("{e:#}").contains("carry different masses"), "{e:#}");
        // A NaN mass passes every comparison; it is refused
        let e = species(&with_masses([Some(f64::NAN), Some(f64::NAN)], "Fe"), "Fe").unwrap_err();
        assert!(format!("{e:#}").contains("mass NaN is not a finite number"), "{e:#}");
    }

    #[test]
    fn test_structure_cards_refuse_incomplete_input() {
        let e = qe_structure_cards(&crate::testutil::bcc_fe(), &[]).unwrap_err();
        assert!(format!("{e:#}").contains("no pseudopotential given for Fe"), "{e:#}");
        let mut mol = Frame::new();
        mol.add_atom(Atom::new("O", Vector3::zeros()));
        let e = qe_structure_cards(&mol, &[("O".into(), "O.UPF".into())]).unwrap_err();
        assert!(format!("{e:#}").contains("periodic cell"), "无胞应报错（D-M9）：{e:#}");
    }
}
