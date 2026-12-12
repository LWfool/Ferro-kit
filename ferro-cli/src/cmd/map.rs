//! `ferro map` — spatial distribution maps.
//!
//! Grouped separately from `ferro traj` because the product is different: **one 3-D
//! `.cube` grid file per input**, not a table. That makes this the single exception to
//! the batch output rules — no stacked CSV, no `[inputs]` block — and the file
//! name must carry the input stem or a second input would overwrite the first.
//!
//! The traversal and failure handling are still the shared ones; error handling should
//! not exist in two versions.

use anyhow::{anyhow, Result};
use clap::{Args, Subcommand};
use ferro_analysis::{
    calc_chg_sdf, calc_cluster_sdf, ChgSdfParams, ClusterSdfParams, CubeDensityAccumulator,
    CubeDensityParams, CubeMode, CubeRadiusAccumulator, CubeRadiusParams,
};
use ferro_core::Trajectory;
use ferro_io::{read_cube_as_chg, write_cube};
use std::path::PathBuf;

use crate::args::common::{CommonArgs, Frames};
use crate::batch;

#[derive(Subcommand, Debug)]
pub enum MapCmd {
    /// Time-averaged number density [atoms/Å³] per voxel
    Density(GridCmd),
    /// Time-averaged speed |v| per voxel (needs frame velocities)
    Velocity(GridCmd),
    /// Time-averaged force magnitude |f| per voxel (needs frame forces)
    Force(GridCmd),
    /// Hard-sphere spatial occupancy map
    Radius(RadiusCmd),
    /// Cluster spatial distribution function (Qn-type, Kabsch alignment)
    Sdf(SdfCmd),
    /// Charge-density cluster SDF from QE pp.x cubes (--cubes, not -i)
    ChgSdf(ChgSdfCmd),
}

/// Voxel grid shared by density / velocity / force / radius.
#[derive(Args, Debug)]
pub struct GridKnobs {
    /// Grid points along the a axis
    #[arg(long, default_value = "50")]
    pub nx: usize,
    /// Grid points along the b axis
    #[arg(long, default_value = "50")]
    pub ny: usize,
    /// Grid points along the c axis
    #[arg(long, default_value = "50")]
    pub nz: usize,
    /// Only include these elements, e.g. Fe,O
    #[arg(long, value_delimiter = ',')]
    pub elements: Option<Vec<String>>,
}

#[derive(Args, Debug)]
pub struct GridCmd {
    #[command(flatten)]
    pub common: CommonArgs,
    #[command(flatten)]
    pub grid: GridKnobs,
}

#[derive(Args, Debug)]
pub struct RadiusCmd {
    #[command(flatten)]
    pub common: CommonArgs,
    #[command(flatten)]
    pub grid: GridKnobs,
    /// Hard-sphere radius cutoff [Å]
    #[arg(long, default_value = "0.7")]
    pub radius: f64,
}

/// Cluster identification shared by `sdf` and `chg-sdf`.
#[derive(Args, Debug)]
pub struct ClusterKnobs {
    /// Target Qn cluster level (0/1/2/3)
    #[arg(long, default_value = "3")]
    pub qn: u8,
    /// Network-former element
    #[arg(long, default_value = "P")]
    pub former: String,
    /// Ligand (bridging) element
    #[arg(long, default_value = "O")]
    pub ligand: String,
    /// Former-ligand bond cutoff [Å]
    #[arg(long, default_value = "2.4")]
    pub cutoff_fl: f64,
    /// Modifier element (e.g. Zn); omit if none
    #[arg(long)]
    pub modifier: Option<String>,
    /// Modifier-ligand cutoff [Å]
    #[arg(long, default_value = "2.8")]
    pub cutoff_ml: f64,
    /// RMSD warning threshold [Å]
    #[arg(long, default_value = "0.5")]
    pub rmsd_warn: f64,
}

#[derive(Args, Debug)]
pub struct SdfCmd {
    #[command(flatten)]
    pub common: CommonArgs,
    #[command(flatten)]
    pub cluster: ClusterKnobs,
    /// Voxel size [Å]
    #[arg(long, default_value = "0.1")]
    pub grid_res: f64,
    /// Gaussian broadening sigma [voxels]
    #[arg(long, default_value = "1.5")]
    pub sigma: f64,
    /// Grid boundary padding [Å]
    #[arg(long, default_value = "3.0")]
    pub padding: f64,
}

#[derive(Args, Debug)]
pub struct ChgSdfCmd {
    #[command(flatten)]
    pub cluster: ClusterKnobs,
    /// QE pp.x cube files (one per MD frame)
    #[arg(long = "cubes", required = true, num_args = 1..)]
    pub cube_files: Vec<PathBuf>,
    /// Directory to write the cubes into (default: current dir)
    #[arg(short, long, value_name = "DIR")]
    pub output: Option<PathBuf>,

    /// Batch tag appended to the product name: chg_sdf_Q<n>[_<suffix>].cube
    #[arg(short, long, value_name = "SUFFIX")]
    pub suffix: Option<String>,

    /// Create the output directory without asking (required when there is no terminal)
    #[arg(long)]
    pub mkdir: bool,
    /// Sub-grid boundary margin [Å]
    #[arg(long = "chg-padding", default_value = "6.0")]
    pub chg_padding: f64,
    /// Parallel threads (default: all CPU cores)
    #[arg(long)]
    pub ncore: Option<usize>,
}

// ─── 分派 ────────────────────────────────────────────────────────────────────

pub fn run(cmd: &MapCmd) -> Result<usize> {
    match cmd {
        MapCmd::Density(c)  => run_grid(c, CubeMode::Density, "density"),
        MapCmd::Velocity(c) => run_grid(c, CubeMode::Velocity, "velocity"),
        MapCmd::Force(c)    => run_grid(c, CubeMode::Force, "force"),
        MapCmd::Radius(c)   => run_radius(c),
        MapCmd::Sdf(c)      => run_sdf(c),
        MapCmd::ChgSdf(c)   => run_chg_sdf(c).map(|_| 0),
    }
}

/// One grid file per input: [`batch::drive`] with nothing to stack afterwards.
///
/// `map` has no type selection, so its `Output` carries no label; `body` gets the
/// input's label for the file name. Not called `drive`: it sat beside `batch::drive`,
/// whose closure and return differ (review 2026-12-09 E6-9).
///
/// Only `sdf` (suspended with its rewrite, `dev/plan/suspended.md`) reads its input whole;
/// the grids read it frame by frame through [`each_input_frames`], its twin.
fn each_input(
    common: &CommonArgs,
    body: impl Fn(&Trajectory, &str, &batch::Output) -> Result<()>,
) -> Result<usize> {
    let (_ok, failures, _) = batch::drive(common, None, |inp, traj, out| body(traj, &inp.label, out))?;
    Ok(failures.len())
}

/// [`each_input`] with the input read frame by frame ([`batch::drive_frames`]), for the grids
/// that sum frame by frame. Two helpers rather than one: they differ only in the line they wrap.
fn each_input_frames(
    common: &CommonArgs,
    body: impl Fn(Frames, &str, &batch::Output) -> Result<()>,
) -> Result<usize> {
    let (_ok, failures, _) = batch::drive_frames(common, None, |inp, frames, out| body(frames, &inp.label, out))?;
    Ok(failures.len())
}

/// `name` is the subcommand, and the first segment of the product name.
fn run_grid(c: &GridCmd, mode: CubeMode, name: &str) -> Result<usize> {
    let params = CubeDensityParams {
        nx: c.grid.nx,
        ny: c.grid.ny,
        nz: c.grid.nz,
        elements: c.grid.elements.clone(),
        mode,
    };
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    params.validate()?;
    // --elements is the selection segment, `all` without it, as in traj msd (review 2026-10-30 A5-M1)
    let selection = batch::set_label(c.grid.elements.as_ref())?;
    each_input_frames(&c.common, |mut frames, input, out| {
        let mut acc = CubeDensityAccumulator::new(&params)?;
        frames.chunks(|chunk| Ok(acc.push(chunk)?))?;
        let result = acc.finish()?;

        let path = out.join(&batch::product_name(&[name, &selection, input], out.suffix.as_deref(), "cube"));
        crate::outpath::claim(&path);
        write_cube(&result.cube, &path)?;
        outln!(
            "Cube ({name}) -> {}  [{} frames, {} atoms]",
            path.display(), result.n_frames, result.n_atoms
        );
        Ok(())
    })
}

fn run_radius(c: &RadiusCmd) -> Result<usize> {
    let params = CubeRadiusParams {
        nx: c.grid.nx,
        ny: c.grid.ny,
        nz: c.grid.nz,
        radius: c.radius,
        elements: c.grid.elements.clone(),
    };
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    params.validate()?;
    let selection = batch::set_label(c.grid.elements.as_ref())?;
    each_input_frames(&c.common, |mut frames, input, out| {
        let mut acc = CubeRadiusAccumulator::new(&params)?;
        frames.chunks(|chunk| Ok(acc.push(chunk)?))?;
        let result = acc.finish()?;

        let path = out.join(&batch::product_name(&["radius", &selection, input], out.suffix.as_deref(), "cube"));
        crate::outpath::claim(&path);
        write_cube(&result.cube, &path)?;
        outln!(
            "Cube (radius={:.3}Å) -> {}  [{} frames, {} atoms]",
            params.radius, path.display(), result.n_frames, result.n_atoms
        );
        Ok(())
    })
}

fn run_sdf(c: &SdfCmd) -> Result<usize> {
    let params = ClusterSdfParams {
        former: c.cluster.former.clone(),
        ligand: c.cluster.ligand.clone(),
        target_qn: c.cluster.qn,
        former_ligand_cutoff: c.cluster.cutoff_fl,
        modifier: c.cluster.modifier.clone(),
        modifier_cutoff: c.cluster.cutoff_ml,
        grid_res: c.grid_res,
        sigma: c.sigma,
        padding: c.padding,
        rmsd_warn_threshold: c.cluster.rmsd_warn,
    };
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    params.validate()?;
    // Q<n> is the selection segment, as chg-sdf names it
    let qn = format!("Q{}", c.cluster.qn);
    each_input(&c.common, |traj, input, out| {
        let result = calc_cluster_sdf(traj, &params)?
            .ok_or_else(|| anyhow!("No Q{} clusters found in trajectory", c.cluster.qn))?;

        let multi_family = result.families.len() > 1;

        // 按签名排序,保证文件命名可复现
        let mut families: Vec<_> = result.families.values().collect();
        families.sort_by(|a, b| a.signature.cmp(&b.signature));

        let mut total_files = 0usize;
        for (fam_idx, family) in families.iter().enumerate() {
            let fam = if multi_family { format!("fam{fam_idx}") } else { String::new() };
            let mut labels: Vec<_> = family.grids.keys().collect();
            labels.sort();
            for label in &labels {
                let name = batch::product_name(&["sdf", &fam, label, &qn, input], out.suffix.as_deref(), "cube");
                let path = out.join(&name);
                crate::outpath::claim(&path);
                write_cube(&family.grids[*label], &path)?;
                total_files += 1;
            }
            outln!(
                "Family {:?}  ({} clusters, RMSD mean={:.3} max={:.3} Å, {} warnings)  → {}",
                family.signature,
                family.n_clusters,
                family.rmsd_stats.mean,
                family.rmsd_stats.max,
                family.rmsd_stats.n_warned,
                out.join(&batch::product_name(&["sdf", &fam, "*", &qn, input], out.suffix.as_deref(), "cube"))
                    .display(),
            );
        }
        outln!(
            "SDF Q{} done: {} frames, {} clusters total, {total_files} cube files written",
            c.cluster.qn, result.n_frames, result.n_clusters_total,
        );
        Ok(())
    })
}

/// `chg-sdf` takes `--cubes` instead of `-i`: it aggregates many cube files into ONE
/// SDF, the opposite of the batch model. Splitting it into a per-file command plus a
/// weighted cross-file average needs a new intermediate product format and is tracked
/// separately in `dev/plan.md`.
fn run_chg_sdf(c: &ChgSdfCmd) -> Result<()> {
    let params = ChgSdfParams {
        former: c.cluster.former.clone(),
        ligand: c.cluster.ligand.clone(),
        target_qn: c.cluster.qn,
        former_ligand_cutoff: c.cluster.cutoff_fl,
        modifier: c.cluster.modifier.clone(),
        modifier_cutoff: c.cluster.cutoff_ml,
        padding: c.chg_padding,
        rmsd_warn_threshold: c.cluster.rmsd_warn,
    };
    // 取值范围在建目录、读第一个文件之前查完（审查 M3）
    params.validate()?;

    // 这个命令不走 CommonArgs(它吃 --cubes 而不是 -i),所以 Output 自己拼,-s 也自己查
    batch::check_suffix(c.suffix.as_deref())?;
    // Expanded, de-duplicated and checked like `-i`: a file named twice used to be read
    // twice and weigh double in the average (review 2026-10-30 A5-M8)
    let cubes = batch::expand_inputs(&c.cube_files)?;
    let out = batch::Output {
        dir: c.output.clone(),
        suffix: c.suffix.clone(),
        mkdir: c.mkdir,
        ..Default::default()
    };
    out.prepare()?;

    // The same line as CommonArgs::init_threads, kept apart on purpose (decisions.md, R6:
    // chg-sdf has no CommonArgs, and a free function for one line saves nothing; review R7-9)
    if let Some(n) = c.ncore {
        rayon::ThreadPoolBuilder::new().num_threads(n).build_global().ok();
    }

    let mut pairs = Vec::with_capacity(cubes.len());
    for path in &cubes {
        let (frame, chg) = read_cube_as_chg(path)
            .map_err(|e| anyhow!("读取 {} 失败: {e}", path.display()))?;
        pairs.push((frame, chg));
    }

    let result = calc_chg_sdf(&pairs, &params)
        .ok_or_else(|| anyhow!("未找到 Q{} 团簇，请检查参数", c.cluster.qn))?;

    let multi_family = result.families.len() > 1;
    let mut families: Vec<_> = result.families.values().collect();
    families.sort_by(|a, b| a.signature.cmp(&b.signature));

    let mut total_files = 0usize;
    for (fam_idx, family) in families.iter().enumerate() {
        // 一个结果由全部 --cubes 合成，故没有输入段
        let fam = if multi_family { format!("fam{fam_idx}") } else { String::new() };
        let qn = format!("Q{}", c.cluster.qn);
        let path = out.join(&batch::product_name(&["chg_sdf", &fam, &qn], out.suffix.as_deref(), "cube"));
        crate::outpath::claim(&path);
        write_cube(&family.cube, &path)?;
        total_files += 1;
        outln!(
            "Family {:?}  ({} clusters, RMSD mean={:.3} max={:.3} Å, {} warnings)  → {}",
            family.signature,
            family.n_clusters,
            family.rmsd_stats.mean,
            family.rmsd_stats.max,
            family.rmsd_stats.n_warned,
            path.display(),
        );
    }
    outln!(
        "ChgSDF Q{} done: {} frames, {} clusters total, {total_files} cube files written",
        c.cluster.qn, result.n_frames, result.n_clusters_total,
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use clap::Parser;

    #[derive(Parser)]
    struct Wrap {
        #[command(subcommand)]
        cmd: MapCmd,
    }

    /// 坏参数必须在读文件、建目录之前报错（审查 M3）。输入文件不存在：若先读文件，
    /// 报的会是「找不到输入」而不是参数错误；`-o` 目录不存在且给了 --mkdir：若先建
    /// 目录，测试结束时它就在
    #[test]
    fn test_bad_values_fail_before_any_file_or_directory() {
        let out = std::env::temp_dir().join(format!("ferro_m3_map_must_not_exist_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&out);
        for (args, want) in [
            ("density --nx 0", "nx must be >= 1"),
            ("velocity --nz 0", "nz must be >= 1"),
            ("radius --radius 0", "radius must be"),
            ("sdf --grid-res 0", "grid-res must be"),
            ("sdf --sigma=-1", "sigma must be a finite number >= 0"),
            ("sdf --padding inf", "padding must be a finite number >= 0"),
        ] {
            let mut argv = vec!["map"];
            argv.extend(args.split_whitespace());
            argv.extend(["-i", "no_such_input.lammpstrj", "-o", out.to_str().unwrap(), "--mkdir"]);
            let w = Wrap::try_parse_from(&argv).unwrap_or_else(|e| panic!("{args}: {e}"));
            let err = format!("{:#}", run(&w.cmd).expect_err(args));
            assert!(err.contains(want), "{args}：应报「{want}」，实际 {err}");
            assert!(!out.exists(), "{args}：参数错误时不该建 -o 目录");
        }
    }

    /// `--elements` is a selection segment, as in `traj msd`: a rerun with another selection
    /// used to overwrite `density_<input>.cube` silently (review 2026-10-30 A5-M1).
    #[test]
    fn test_element_selection_is_in_the_product_name() {
        let dir = std::env::temp_dir().join(format!("ferro_map_selection_names_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let input = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/70Z30P00A_NVT_5.lammpstrj");
        for extra in [&["density", "--elements", "P"][..], &["density", "--elements", "P,O,O"],
                      &["density"], &["radius", "--elements", "P"]] {
            let mut argv = vec!["map"];
            argv.extend(extra);
            argv.extend(["-i", input, "--nx", "4", "--ny", "4", "--nz", "4", "-o", dir.to_str().unwrap(), "--mkdir"]);
            run(&Wrap::try_parse_from(&argv).unwrap().cmd).unwrap();
        }
        for name in ["density_P_70Z30P00A_NVT_5.cube", "density_O-P_70Z30P00A_NVT_5.cube",
                     "density_all_70Z30P00A_NVT_5.cube", "radius_P_70Z30P00A_NVT_5.cube"] {
            assert!(dir.join(name).exists(), "{name} missing");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// 审查 E2-6：全部输入都失败时 map 要像 traj / net 一样报错，而不是安静地返回
    #[test]
    fn test_every_input_failing_is_an_error() {
        let dir = std::env::temp_dir().join(format!("ferro_map_all_fail_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let bad = dir.join("broken.lammpstrj");
        std::fs::write(&bad, "not a dump\n").unwrap();
        let argv = ["map", "density", "-i", bad.to_str().unwrap(), "-o", dir.to_str().unwrap()];
        let w = Wrap::try_parse_from(argv).unwrap();
        let err = format!("{:#}", run(&w.cmd).expect_err("all inputs failed"));
        assert!(err.contains("every input failed"), "{err}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
