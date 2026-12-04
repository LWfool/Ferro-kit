//! `tests/plot_products/` holds real products of these commands, which ferro-py's pytest draws
//! with every figure of `ferro-py plot`. Their column lines must stay what the commands write
//! today: a renamed column otherwise leaves pytest green on the stale copy (review 2026-11-22
//! D7-7). When this fails, regenerate the products with the commands below.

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

/// The first line that is not a `#` comment: the column names.
fn columns(path: &Path) -> String {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines().find(|l| !l.starts_with('#')).unwrap_or_default().to_string()
}

#[test]
fn kept_plot_products_have_today_s_columns() {
    let out: PathBuf = std::env::temp_dir().join(format!("ferro_plot_products_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&out);
    for (args, names) in RUNS {
        let run = Command::new(env!("CARGO_BIN_EXE_ferro"))
            .args(*args)
            .args(["-i", TRAJ, "-o", out.to_str().unwrap(), "--mkdir"])
            .output()
            .unwrap();
        assert!(run.status.success(), "ferro {}: {}", args.join(" "), String::from_utf8_lossy(&run.stderr));
        for name in *names {
            assert_eq!(
                columns(&out.join(name)),
                columns(&Path::new(PRODUCTS).join(name)),
                "tests/plot_products/{name} is stale: regenerate it with `ferro {} -i {TRAJ}`",
                args.join(" ")
            );
        }
    }
    let kept = std::fs::read_dir(PRODUCTS).unwrap().count();
    assert_eq!(kept, RUNS.iter().map(|(_, n)| n.len()).sum::<usize>(), "a kept product no command here writes");
    let _ = std::fs::remove_dir_all(&out);
}
