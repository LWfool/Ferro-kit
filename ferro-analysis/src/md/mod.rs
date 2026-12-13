//! Sub-modules for MD trajectory post-processing analysis.
//!
//! Current implementations:
//!   - [`gr`]       — radial distribution function g(r) and coordination number CN(r)
//!   - [`sq`]       — structure factor S(q) via Fourier transform of g(r)
//!   - [`msd`]      — mean squared displacement (all origins via FFT, TOR unwrapping)
//!   - [`angle`]    — bond angle distribution
//!   - [`vanhove`]  — van Hove self-correlation function Gs(r, τ)
//!   - [`vacf`]     — velocity autocorrelation and Green–Kubo diffusion
//!   - [`rotcorr`]  — rotational autocorrelation of a bond / plane vector
//!   - [`bondlife`] — intermittent and continuous bond lifetimes
//!   - [`shell`]    — first-shell cutoffs from the first minimum of g(r)
//!   - [`correlate`] — FFT autocorrelation shared by msd, vacf, rotcorr and bondlife; [`TrackedFrames`], the
//!     frames the time-correlation analyses keep when read one at a time
//!   - [`scattering_data`] — X-ray form factors and neutron lengths for S(q)
//!   - `cube_*`     — spatial maps written as Gaussian cube files
//!
pub(crate) mod gr;
pub(crate) mod sq;
pub(crate) mod msd;
pub(crate) mod angle;
pub(crate) mod vanhove;
pub(crate) mod vacf;
pub(crate) mod rotcorr;
pub(crate) mod cube_density;
pub(crate) mod cube_jump;
pub(crate) mod cube_radius;
pub(crate) mod cube_sdf;
pub(crate) mod scattering_data;
pub(crate) mod correlate;
pub(crate) mod bondlife;
pub(crate) mod shell;

pub(crate) mod util;

pub use gr::{GrAccumulator, GrParams, GrResult, GroupBy, calc_gr, sorted_keys, sorted_types};
pub use sq::{SqParams, SqResult, SqWeighting, calc_sq_from_gr};
pub use msd::{MsdFit, MsdParams, MsdResult, calc_msd};
pub use correlate::TrackedFrames;
pub use angle::{AngleAccumulator, AngleParams, AngleResult, calc_angle};
pub use vanhove::{VanHoveParams, VanHoveResult, calc_vanhove};
pub use vacf::{VacfParams, VacfResult, calc_vacf};
pub use bondlife::{BondLifeParams, BondLifeResult, calc_bondlife};
pub use shell::{first_shell_cutoffs, shell_cutoffs, ShellCutoff, SHELL_GR_PARAMS};
pub use rotcorr::{Legendre, RotCorrParams, RotCorrResult, RotVector, calc_rotcorr};
pub use cube_density::{CubeMode, CubeDensityAccumulator, CubeDensityParams, CubeDensityResult, calc_cube_density};
pub use cube_jump::{JumpPosition, CubeJumpParams, CubeJumpResult, calc_cube_jump};
pub use cube_radius::{CubeRadiusAccumulator, CubeRadiusParams, CubeRadiusResult, calc_cube_radius};
pub use cube_sdf::{ClusterSdfParams, ClusterFamily, RmsdStats, ClusterSdfResult, calc_cluster_sdf};
