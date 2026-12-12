// One public path per item (review A-12): everything is reached from the crate root
mod format;
mod lammps_box;
mod notice;
mod readers;
mod writers;

/// Two masses closer than this are one mass (amu). Used by the QE / LAMMPS data writers'
/// one-mass-per-element check (`writers::one_mass`) and by the QE and LAMMPS dump readers'
/// "is this the table's mass" test, which keep a mass explicit only past it; the QE and dump
/// round trips need the two sides to agree. The LAMMPS data reader does not use it: a Masses
/// value is always explicit (review 2026-11-13 C7-4)
const SAME_MASS_TOL: f64 = 1e-6;

pub use format::{
    is_deepmd_system, read, read_as, read_charge_grid, write, write_numbered, numbered_paths, Format, ReadOptionMisfit, ReadOptions, ReadReport,
    WriteOptions, WriteReport,
};

pub use notice::{Level, Notice};

#[cfg(test)]
pub(crate) mod testutil;

pub use readers::{
    read_aimd_as, read_aimd,
    sniff, AimdFormat, AimdStats,
    read_deepmd_npy,
    read_chgcar,
    read_cube_as_chg,
    read_lammps_dump,
    read_qe_out,
    parse_qe_input_parts, write_namelists, Namelist, QeInputParts,
    AtomStyle, LammpsUnits,
};
pub use writers::{
    set_bounds, write_deepmd_npy, write_deepmd_npy_bounds, write_deepmd_npy_sets,
    poscar_string,
    write_extxyz_with, StressKey,
    write_lammps_data, write_lammps_dump, dump_name,
    qe_structure_cards, cp2k_structure_sections,
    write_cube,
    write_table, TableFormat,
};
