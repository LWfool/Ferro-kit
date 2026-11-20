mod box_builder;
mod compounds;
mod merge;
mod supercell;
mod typing;
mod vacuum;

pub use box_builder::{build_box, Component, PackedBox, DEFAULT_MIN_DIST, DEFAULT_RELAX_STEPS};
pub use merge::merge_frames;
pub use supercell::{find_supercell_dims, make_supercell, MAX_SUPERCELL_ATOMS};
pub use typing::apply_type_labels;
pub use vacuum::add_vacuum;

/// The way out when a structure operation meets a structure without a cell; shared by
/// `make_supercell`, `add_vacuum` and the CLI's auto-sized supercell, which refuse it in one
/// wording (review of 0e453ec).
pub const NO_CELL: &str = "this structure has none; read it from a format that stores one \
                           (POSCAR, CIF, extxyz with Lattice=, LAMMPS data)";
