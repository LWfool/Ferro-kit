use std::fmt::Write as _;
use ferro_core::Frame;
use anyhow::{Context, Result};

/// The CP2K `&CELL` and `&COORD` sections of one frame (Å, kind names = element symbols), for
/// `ferro.jobs` to put inside `&FORCE_EVAL/&SUBSYS`; the caller writes `&KIND` (basis set,
/// pseudopotential) per element. Coordinates are relative to the cell origin, as CP2K's cell
/// starts at 0; [`crate::readers::read_cp2k_inp`] reads back the cell and those coordinates,
/// with origin 0
pub fn cp2k_structure_sections(frame: &Frame) -> Result<String> {
    let cell = frame.cell.as_ref().context("CP2K input needs a cell (&CELL)")?;
    // A singular or non-finite cell, as the other structure writers refuse (review 2026-12-10 F3-G3)
    cell.check("the cell")?;
    // PERIODIC values from input_cp2k_subsys.F: X Y Z XY XZ YZ XYZ NONE
    let axes: String = ['X', 'Y', 'Z'].iter().zip(frame.pbc).filter(|(_, p)| *p).map(|(c, _)| *c).collect();
    let periodic = if axes.is_empty() { "NONE".to_string() } else { axes };

    let mut w = String::new();
    writeln!(w, "&CELL")?;
    for (name, i) in [("A", 0), ("B", 1), ("C", 2)] {
        let r = cell.matrix.row(i);
        writeln!(w, "  {name}  {:.10}  {:.10}  {:.10}", r[0], r[1], r[2])?;
    }
    writeln!(w, "  PERIODIC {periodic}")?;
    writeln!(w, "&END CELL")?;
    writeln!(w, "&COORD")?;
    // CP2K's cell starts at 0 and has no origin to give it: a box origin (a LAMMPS lo) is taken
    // off, so the atoms sit in the cell CP2K builds, which matters for a non-periodic axis
    // (review 2026-11-13, user decision)
    for atom in frame.atoms() {
        let p = atom.position - cell.origin;
        writeln!(w, "  {}  {:.10}  {:.10}  {:.10}", atom.element, p.x, p.y, p.z)?;
    }
    writeln!(w, "&END COORD")?;
    Ok(w)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::readers::read_cp2k_inp;
    use crate::testutil::write_tmp as tmp;
    use ferro_core::{Atom, Cell};
    use nalgebra::{Matrix3, Vector3};

    /// Review 2026-12-10 F3-G3: a singular or non-finite cell is refused, as the POSCAR, CIF,
    /// PDB and LAMMPS writers do
    #[test]
    fn a_cell_refused_by_check_is_an_error() {
        for m in [nalgebra::Matrix3::<f64>::zeros(), nalgebra::Matrix3::from_diagonal_element(f64::NAN)] {
            let mut frame = ferro_core::Frame::with_cell(ferro_core::Cell::from_matrix(m), [true; 3]);
            frame.add_atom(ferro_core::Atom::new("Fe", nalgebra::Vector3::zeros()));
            assert!(cp2k_structure_sections(&frame).is_err(), "{m}");
        }
    }

    #[test]
    fn test_round_trip_triclinic() {
        let m = Matrix3::new(10.0, 0.0, 0.0, 2.0, 12.0, 0.0, -3.0, 1.0, 14.0);
        let mut frame = Frame::with_cell(Cell::from_matrix(m), [true, true, false]);
        frame.add_atom(Atom::new("Zr", Vector3::new(1.0, 2.0, 3.0)));
        frame.add_atom(Atom::new("O", Vector3::new(4.5, 5.25, 6.125)));
        let text = format!("&FORCE_EVAL\n&SUBSYS\n{}&END SUBSYS\n&END FORCE_EVAL\n",
                           cp2k_structure_sections(&frame).unwrap());
        let back = read_cp2k_inp(&tmp("rt.inp", &text)).unwrap().0;
        let f = back.first().unwrap();
        assert!((f.cell.as_ref().unwrap().matrix - m).norm() < 1e-9, "the cell reads back as written (rows = lattice vectors)");
        assert_eq!(f.pbc, [true, true, false], "PERIODIC XY reads back");
        assert_eq!((f.atom(0).element, f.atom(1).element), ("Zr", "O"));
        assert!((f.atom(1).position - Vector3::new(4.5, 5.25, 6.125)).norm() < 1e-9);
    }

    /// A box origin (a LAMMPS lo) is taken off the coordinates: CP2K's cell starts at 0
    #[test]
    fn coordinates_are_written_relative_to_the_cell_origin() {
        let mut cell = Cell::from_matrix(Matrix3::from_diagonal_element(10.0));
        cell.origin = Vector3::new(-5.0, -5.0, -5.0);
        let mut frame = Frame::with_cell(cell, [false; 3]);
        frame.add_atom(Atom::new("O", Vector3::new(-4.0, 0.0, 4.5)));
        let text = format!("&FORCE_EVAL\n&SUBSYS\n{}&END SUBSYS\n&END FORCE_EVAL\n",
                           cp2k_structure_sections(&frame).unwrap());
        let back = read_cp2k_inp(&tmp("origin.inp", &text)).unwrap().0;
        assert!((back.first().unwrap().atom(0).position - Vector3::new(1.0, 5.0, 9.5)).norm() < 1e-9, "{text}");
    }

    #[test]
    fn test_no_cell_is_an_error() {
        let mut frame = Frame::new();
        frame.add_atom(Atom::new("O", Vector3::zeros()));
        assert!(cp2k_structure_sections(&frame).is_err(), "无胞应报错，不写不完整的 &CELL");
    }
}
