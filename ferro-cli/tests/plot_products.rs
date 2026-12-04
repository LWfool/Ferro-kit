//! `tests/plot_products/` holds real products of these commands, which ferro-py's pytest draws
//! with every figure of `ferro-py plot`. Their column lines must stay what the commands write
//! today, and so must the parts of the `#` header that `ferro.plot.common.read_header` reads: a
//! renamed column otherwise leaves pytest green on the stale copy (review 2026-11-22 D7-7).
//! When this fails, regenerate the products with the commands below.

use std::path::{Path, PathBuf};
use std::process::Command;

const TRAJ: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/43Z43P15A_NPT_5.lammpstrj");
const PRODUCTS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/plot_products");

/// The commands, each with the products it writes that are kept.
const RUNS: &[(&[&str], &[&str])] = &[
    (&["traj", "gr", "-a", "P", "-b", "O", "--r-max", "6", "--dr", "0.05"], &["gr_P-O.csv"]),
    (&["traj", "sq", "--q-max", "10", "--dq", "0.25", "--dr", "0.05"], &["sq.csv"]),
    (&["traj", "angle", "-a", "O", "-b", "P", "-c", "O", "--d-angle", "2"], &["angle_O-P-O.csv"]),
    (&["traj", "msd", "--dt", "1000", "--fit-range", "0.2,0.9"], &["msd_all.csv"]),
    (&["net", "--P-O=2.3", "--Al-O=2.4", "--Zn-O=2.6"],
     &["network_qn.csv", "network_coordination.csv", "network_linkage.csv"]),
];

/// What ferro-py's plot reads besides the data: the keys of the `key = value` lines before
/// `[inputs]` (as `read_header` splits them), `[inputs]`'s column line and the data's column
/// line. Values are left out, so a product is stale only when a name changes.
fn shape(path: &Path) -> Vec<String> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let header: Vec<&str> = text.lines().filter_map(|l| l.strip_prefix("# ")).collect();
    let mut out = Vec::new();
    for (i, line) in header.iter().enumerate() {
        if *line == "[inputs]" {
            out.push(format!("[inputs] {}", header.get(i + 1).unwrap_or(&"").split_whitespace().collect::<Vec<_>>().join(" ")));
            break;
        }
        if let Some((key, _)) = line.split_once('=') {
            out.push(format!("key {}", key.trim()));
        }
    }
    out.push(format!("columns {}", text.lines().find(|l| !l.starts_with('#')).unwrap_or_default()));
    out
}

#[test]
fn kept_plot_products_have_today_s_columns() {
    // Removed when the test ends, failed or not
    struct Cleanup(PathBuf);
    impl Drop for Cleanup {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }
    let out: PathBuf = std::env::temp_dir().join(format!("ferro_plot_products_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&out);
    let _cleanup = Cleanup(out.clone());
    for (args, names) in RUNS {
        let run = Command::new(env!("CARGO_BIN_EXE_ferro"))
            .args(*args)
            .args(["-i", TRAJ, "-o", out.to_str().unwrap(), "--mkdir"])
            .output()
            .unwrap();
        assert!(run.status.success(), "ferro {}: {}", args.join(" "), String::from_utf8_lossy(&run.stderr));
        for name in *names {
            assert_eq!(
                shape(&out.join(name)),
                shape(&Path::new(PRODUCTS).join(name)),
                "tests/plot_products/{name} is stale: regenerate it with \
                 `ferro {} -i {TRAJ} -o <dir> --mkdir` and copy <dir>/{name} there",
                args.join(" ")
            );
        }
    }
    // Names, not a count of entries: a .DS_Store left by Finder is no product
    let mut kept: Vec<String> = std::fs::read_dir(PRODUCTS).unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.ends_with(".csv"))
        .collect();
    kept.sort();
    let mut listed: Vec<String> = RUNS.iter().flat_map(|(_, n)| n.iter().map(|n| n.to_string())).collect();
    listed.sort();
    assert_eq!(kept, listed, "a kept product no command here writes, or one missing");
}
