//! Subcommand implementations.
//!
//! Grouping follows **what a command produces**, not which crate implements it:
//! `traj` emits stacked tables, `map` emits 3-D grid files, `net` emits topology
//! statistics, `build` emits new structure files, `dataset` emits machine-learning
//! training sets, and `convert` / `info` / `bader` are one-offs at the top level.

pub mod bader;
pub mod build;
pub mod convert;
pub mod dataset;
pub mod info;
pub mod map;
pub mod net;
pub mod traj;
