//! File reader modules.

pub mod xyz;
pub mod pdb;
pub mod cif;
pub mod vasp;
pub mod chgcar;
pub mod extxyz;
pub mod lammps_data;
pub mod lammps_dump;
pub mod cp2k;
pub mod aimd;
pub mod cp2k_md;
pub mod cp2k_sp;
pub mod vasp_outcar;
pub mod vasprun;
pub mod deepmd;
pub mod qe;
pub mod qe_out;
pub mod cube;

pub(crate) mod util;
mod spacegroup;

#[cfg(test)]
pub use xyz::read_xyz;
pub(crate) use xyz::read_xyz_into;
pub use pdb::read_pdb;
pub use cif::read_cif;
pub use vasp::read_poscar;
pub use chgcar::read_chgcar;
pub use extxyz::is_extxyz;
#[cfg(test)]
pub use extxyz::read_extxyz;
pub(crate) use extxyz::read_extxyz_into;
pub use lammps_data::{read_lammps_data, AtomStyle};
pub use lammps_dump::{apply_type_map, LammpsUnits};
#[cfg(test)]
pub use lammps_dump::read_lammps_dump;
pub(crate) use lammps_dump::{check_type_map, map_type, read_lammps_dump_into};
pub use cp2k::read_cp2k_inp;
pub use aimd::{read_aimd_as, read_aimd, sniff, AimdFormat, AimdStats};
pub use deepmd::read_deepmd_npy;
pub use qe::{read_qe_input, parse_qe_input_parts, write_namelists, Namelist, QeInputParts};
pub use cube::read_cube_as_chg;
