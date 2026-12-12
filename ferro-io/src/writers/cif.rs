use std::path::Path;
use std::collections::{HashMap, HashSet};
use ferro_core::Trajectory;
use std::fs::File;
use std::io::{BufWriter, Write};
use anyhow::{Context, Result};

/// Writes one structure as a CIF `data_` block in fractional coordinates
/// (`_atom_site_fract_*`) with P1 symmetry. Several frames are refused: CIF is written
/// one structure per file, since VESTA / Materials Studio show only a first block.
///
/// A cell-less frame is an error: CIF describes a crystal, and a non-periodic structure
/// belongs in xyz / extxyz (as with the POSCAR writer). It used to be written as a
/// Cartn-only block without cell parameters, which ferro itself could not read back.
pub fn write_cif(trajectory: &Trajectory, path: &Path) -> Result<()> {
    let path_ = path.display();
    // Checked before the file is created, so a refusal leaves nothing half-written
    let frame = super::single_frame(trajectory, "CIF")?;
    let cell = frame.cell.as_ref().context(
        "the frame has no cell; CIF requires a periodic frame (write a non-periodic \
         structure as .xyz or .extxyz)")?;
    // A singular cell fails the fractional conversion halfway through the atoms (review 2026-10-30 A1-L9)
    cell.check("the cell")?;
    let file = File::create(path).with_context(|| format!("cannot create {path_}"))?;
    let mut w = BufWriter::new(file);

    // data block name
    let block_name = trajectory.metadata.title
        .as_deref()
        .map(sanitize_block_name)
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "structure".to_string());

    writeln!(w, "data_{block_name}")?;
    writeln!(w)?;

    let [a, b, c] = cell.lengths();
    let [alpha, beta, gamma] = cell.angles();

    writeln!(w, "_cell_length_a         {a:.10}")?;
    writeln!(w, "_cell_length_b         {b:.10}")?;
    writeln!(w, "_cell_length_c         {c:.10}")?;
    writeln!(w, "_cell_angle_alpha       {alpha:.10}")?;
    writeln!(w, "_cell_angle_beta        {beta:.10}")?;
    writeln!(w, "_cell_angle_gamma       {gamma:.10}")?;
    writeln!(w)?;
    writeln!(w, "_space_group_name_H-M   'P 1'")?;
    writeln!(w, "_space_group_IT_number  1")?;
    writeln!(w)?;

    writeln!(w, "loop_")?;
    writeln!(w, "_atom_site_label")?;
    writeln!(w, "_atom_site_type_symbol")?;
    writeln!(w, "_atom_site_fract_x")?;
    writeln!(w, "_atom_site_fract_y")?;
    writeln!(w, "_atom_site_fract_z")?;

    // `_atom_site_label` is unique (review R2-7): an automatic label skips every name an
    // explicit label holds, anywhere in the frame, and a repeated explicit label gets
    // `_2`, `_3`, ... An empty label is no label: written, it was an empty token and the
    // loop's columns shifted (review 2026-12-10 F3-G5)
    fn label_of(a: ferro_core::AtomRef<'_>) -> Option<&str> { a.label.filter(|l| !l.is_empty()) }
    let explicit: HashSet<&str> = frame.atoms().filter_map(label_of).collect();
    let mut used: HashSet<String> = HashSet::new();
    let mut counters: HashMap<&str, usize> = HashMap::new();
    // Per explicit label, the suffix its search stopped at. A name passed over is used or
    // held for good, so the next search resumes there: from `_2` each time, N repeats of
    // one label cost N² (review 2026-12-10 F3-G5)
    let mut next_suffix: HashMap<&str, usize> = HashMap::new();
    let to_frac = cell.to_fractional_matrix()?;
    for atom in frame.atoms() {
        let label = if let Some(l) = label_of(atom) {
            let k0 = next_suffix.entry(l).or_insert(1);
            let (k, c) = (*k0..).map(|k| (k, if k == 1 { l.to_string() } else { format!("{l}_{k}") }))
                .find(|(_, c)| !used.contains(c) && (c == l || !explicit.contains(c.as_str())))
                .expect("an unbounded range finds a free name");
            *k0 = k + 1;
            c
        } else {
            let n = counters.entry(atom.element).or_insert(0);
            loop {
                *n += 1;
                let c = format!("{}{n}", atom.element);
                if !used.contains(&c) && !explicit.contains(c.as_str()) { break c; }
            }
        };
        // Relative to the cell origin (a LAMMPS lo), which CIF has no place for; the rule of the
        // POSCAR, QE and CP2K writers (review 2026-11-22 D3-5)
        let frac = to_frac * (atom.position - cell.origin);
        writeln!(
            w,
            "{:<8} {:<4} {:>14.10} {:>14.10} {:>14.10}",
            quote(&label), atom.element, frac.x, frac.y, frac.z
        )?;
        used.insert(label);
    }

    writeln!(w)?;
    w.flush()?;
    Ok(())
}

/// A CIF value as one token: quoted when it holds a blank or starts with a character
/// that would make it something else (a tag, a comment, a quoted or text field)
fn quote(s: &str) -> String {
    let special = s.starts_with(['_', '#', '$', '\'', '"', ';', '[', ']']);
    if !s.contains(char::is_whitespace) && !special {
        s.to_string()
    } else if s.contains('\'') {
        format!("\"{s}\"")
    } else {
        format!("'{s}'")
    }
}

fn sanitize_block_name(s: &str) -> String {
    s.chars()
        .map(|c| if c.is_alphanumeric() || c == '_' || c == '-' { c } else { '_' })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::readers::cif::read_cif;
    use ferro_core::{Atom, Frame, Trajectory};
    use nalgebra::Vector3;

    /// A box origin (a LAMMPS lo) is taken off, as POSCAR does (review 2026-11-22 D3-5)
    #[test]
    fn positions_are_written_relative_to_the_cell_origin() {
        let mut cell = ferro_core::Cell::from_lengths_angles(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).unwrap();
        cell.origin = Vector3::new(-5.0, -5.0, -5.0);
        let mut frame = Frame::with_cell(cell, [true; 3]);
        frame.add_atom(Atom::new("O", Vector3::new(-4.0, 0.0, 4.5)));
        let path = crate::testutil::tmp_path("ferro_cif_origin.cif");
        write_cif(&Trajectory::from_frame(frame), &path).unwrap();
        let p = read_cif(&path).unwrap().frames[0].positions()[0];
        assert!((p - Vector3::new(1.0, 5.0, 9.5)).norm() < 1e-8, "{p}");
    }

    /// `_atom_site_label` must be unique and one token. An automatic label used to take a
    /// name an explicit label held, a repeated explicit label was written twice, and a
    /// label with a space shifted the loop's columns.
    #[test]
    fn test_labels_are_unique_and_quoted() {
        let cell = ferro_core::Cell::from_lengths_angles(5.0, 5.0, 5.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        let mut add = |el: &str, label: Option<&str>, x: f64| {
            let mut a = Atom::new(el, Vector3::new(x, 0.0, 0.0));
            a.label = label.map(Into::into);
            frame.add_atom(a);
        };
        add("Fe", None, 0.0);
        add("Fe", Some("Fe1"), 1.0);
        add("O", Some("O a"), 2.0);
        add("O", Some("O a"), 3.0);
        let path = crate::testutil::tmp_path("ferro_cif_labels.cif");
        write_cif(&Trajectory::from_frame(frame), &path).unwrap();
        let back = read_cif(&path).unwrap();
        let labels: Vec<_> = back.frames[0].atoms().map(|a| a.label.map(str::to_string)).collect();
        assert_eq!(labels, [Some("Fe2"), Some("Fe1"), Some("O a"), Some("O a_2")].map(|l| l.map(Into::into)));
    }

    /// Review 2026-12-10 F3-G5: an empty label is no label, not an empty token that shifts
    /// the loop's columns; a label repeated many times still gets `_2`, `_3`, ... in order
    #[test]
    fn an_empty_label_is_none_and_repeats_number_in_order() {
        let cell = ferro_core::Cell::from_lengths_angles(5.0, 5.0, 5.0, 90.0, 90.0, 90.0).unwrap();
        let mut frame = Frame::with_cell(cell, [true; 3]);
        for (k, label) in ["", "O", "O", "O_3", "O"].into_iter().enumerate() {
            let mut a = Atom::new("O", Vector3::new(k as f64 * 0.5, 0.0, 0.0));
            a.label = Some(label.to_string());
            frame.add_atom(a);
        }
        let path = crate::testutil::tmp_path("ferro_cif_empty_label.cif");
        write_cif(&Trajectory::from_frame(frame), &path).unwrap();
        let labels: Vec<_> = read_cif(&path).unwrap().frames[0].atoms().map(|a| a.label.unwrap().to_string()).collect();
        assert_eq!(labels, ["O1", "O", "O_2", "O_3", "O_4"]);
    }

    /// Cell and fractional coordinates go out with 10 decimals, as in the other writers:
    /// `.6` / `.4` lost up to 1e-4 Å per conversion of a triclinic cell (review 2026-11-06 D9)
    #[test]
    fn test_cell_and_coordinates_keep_ten_decimals() {
        let cell = ferro_core::Cell::from_lengths_angles(7.123456789, 8.2, 9.3, 81.23456789, 92.5, 103.75).unwrap();
        let mut frame = Frame::with_cell(cell.clone(), [true; 3]);
        let at = cell.fractional_to_cartesian(Vector3::new(0.123456789012, 0.5, 0.987654321098));
        frame.add_atom(Atom::new("Fe", at));
        let path = crate::testutil::tmp_path("ferro_cif_precision.cif");
        write_cif(&Trajectory::from_frame(frame), &path).unwrap();
        let back = read_cif(&path).unwrap();
        let d = (back.frames[0].positions()[0] - at).norm();
        assert!(d < 1e-8, "position moved {d} A");
        let m = back.frames[0].cell.as_ref().unwrap().matrix - cell.matrix;
        assert!(m.norm() < 1e-8, "cell moved {}", m.norm());
    }

    #[test]
    fn test_roundtrip_periodic() {
        let path = crate::testutil::tmp_path("bcc_fe_rt.cif");
        let path_str = &path;

        let mut traj = Trajectory::from_frame(crate::testutil::bcc_fe());
        traj.metadata.title = Some("BCC_Fe".to_string());
        write_cif(&traj, path_str).unwrap();

        let loaded = read_cif(path_str).unwrap();
        assert_eq!(loaded.n_frames(), 1);
        let frame = loaded.first().unwrap();
        assert_eq!(frame.n_atoms(), 2);
        assert_eq!(frame.atom(0).element, "Fe");

        let [a, ..] = frame.cell.as_ref().unwrap().lengths();
        assert!((a - 2.87).abs() < 1e-4);
    }

    #[test]
    fn test_cell_less_frame_is_an_error() {
        let path = crate::testutil::tmp_path("water_nocell.cif");
        let _ = std::fs::remove_file(&path);

        let mut frame = Frame::new();
        frame.add_atom(Atom::new("O", Vector3::new(0.0, 0.0, 0.119)));
        let e = write_cif(&Trajectory::from_frame(frame), &path).unwrap_err();
        assert!(format!("{e:#}").contains("has no cell"), "{e:#}");
        assert!(format!("{e:#}").contains(".xyz"), "报错应指向 xyz：{e:#}");
        assert!(!path.exists(), "报错时不应留下半截文件");
    }
}
