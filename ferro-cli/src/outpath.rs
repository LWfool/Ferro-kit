//! Creating output directories, with the user's consent.
//!
//! Every command takes its destination as `-o`, a path whose parent may not exist yet.
//! Creating it silently turns a typo into a stray directory tree that looks like a
//! successful run, so the terminal asks first. Scripts have no one to ask, hence
//! `--mkdir`: non-interactive runs must say up front that creating is fine.
//!
//! It is called **before the first input is read**, so a bad path fails next to the
//! other parameter errors rather than after an hour of analysis. `convert` is the
//! exception: it creates its one directory without asking, so it waits until there is
//! something to write and a failed read leaves no empty directory.
//!
//! It also keeps the list of existing files a run replaced, so every command says so the
//! same way, in one note at the end (review 2026-11-13 C5-17).

use std::io::{BufRead, IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use anyhow::{bail, Result};

/// Whether a `-o` yet to be made names a file rather than a directory: an extension of a
/// format ferro writes or reads (`result.csv` is not one; see below), or `POSCAR` /
/// `CONTCAR` with or without an extension (review 2026-11-22 D6-3). Not `Format::from_name`'s
/// prefix rule, which reads POSCAR_frames as a POSCAR too: `-o poscars` / `-o POSCAR_frames`
/// are natural directory names (review of 785aaf6). A `.csv`, the old habit of analysis
/// commands, counts too. A trailing `/` says it is a directory (`-o train.data/`), the way out
/// the refusal names (review of a319386).
pub fn looks_like_a_file(dir: &Path) -> bool {
    if dir.to_string_lossy().ends_with(std::path::is_separator) {
        return false;
    }
    let name = dir.file_name().and_then(|n| n.to_str()).unwrap_or_default().to_uppercase();
    let poscar = ["POSCAR", "CONTCAR"].iter().any(|p| name == *p || name.starts_with(&format!("{p}.")));
    let ext = dir.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
    poscar || ext == "csv" || ferro_io::Format::from_name(Path::new(&format!("x.{ext}"))).is_some()
}

/// Makes sure `dir` is a usable directory, asking before creating it. A missing one whose name
/// looks like a file (`result.csv`, `out.extxyz`) is refused before anything is asked or made:
/// only convert used to refuse it, the other commands made a directory `result.csv/` (review
/// 2026-11-22 D6-5, user decision).
pub fn ensure_dir(dir: &Path, mkdir: bool) -> Result<()> {
    if dir.as_os_str().is_empty() {
        return Ok(());
    }
    if dir.exists() {
        if !dir.is_dir() {
            bail!("-o '{}' exists and is not a directory", dir.display());
        }
        return Ok(());
    }
    if looks_like_a_file(dir) {
        bail!("-o is the output directory, and '{}' looks like a file name; products are named \
               by the command (see its Output section). A directory of that name: end it with /",
              dir.display());
    }
    if !mkdir && !approved(dir)? {
        bail!("no output directory: '{}' was not created", dir.display());
    }
    std::fs::create_dir_all(dir)
        .map_err(|e| anyhow::anyhow!("cannot create '{}': {e}", dir.display()))?;
    outln!("Created: {}", dir.display());
    Ok(())
}

/// The existing files this run has replaced.
static REPLACED: Mutex<Vec<PathBuf>> = Mutex::new(Vec::new());

/// Call just before writing the product `path`: a file already there is one this run replaces.
pub fn claim(path: &Path) {
    if path.is_file() {
        REPLACED.lock().unwrap().push(path.to_path_buf());
    }
}

/// Drops what was claimed: `--overwrite` asked for the replacing, so it is no news.
pub fn forget() {
    REPLACED.lock().unwrap().clear();
}

/// One note for the files the run replaced. `dataset` has no `-s`, so `suffix` = false
/// leaves it out of the advice.
pub fn report_overwritten(suffix: bool) {
    let mut replaced = std::mem::take(&mut *REPLACED.lock().unwrap());
    replaced.sort();
    replaced.dedup();
    if let Some(first) = replaced.first() {
        crate::report::note(
            crate::report::PROGRAM,
            format!(
                "overwrote {} existing file(s), {} first; give {}another -o to keep both",
                replaced.len(),
                first.display(),
                if suffix { "-s SUFFIX or " } else { "" }
            ),
        );
    }
}

/// Asks on the terminal; refuses to guess when there is no terminal to ask.
///
/// The prompt goes to stderr so that `ferro ... > out.txt` still shows it, and the
/// answer defaults to no — the question exists to catch a mistyped path, and a
/// reflexive Enter should not create one.
fn approved(dir: &Path) -> Result<bool> {
    if !std::io::stdin().is_terminal() {
        bail!(
            "output directory '{}' does not exist, and there is no terminal to ask. \
             Pass --mkdir to create it.",
            dir.display()
        );
    }
    err!("Directory '{}' does not exist. Create it? [y/N] ", dir.display());
    std::io::stderr().flush().ok();
    let mut answer = String::new();
    std::io::stdin().lock().read_line(&mut answer)?;
    Ok(matches!(answer.trim(), "y" | "Y" | "yes" | "Yes"))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!("ferro_outpath_{}_{name}", std::process::id()))
    }

    #[test]
    fn an_existing_directory_needs_no_permission() {
        let d = tmp("existing");
        std::fs::create_dir_all(&d).unwrap();
        ensure_dir(&d, false).unwrap();
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn mkdir_creates_the_whole_chain() {
        let d = tmp("a").join("b").join("c");
        let _ = std::fs::remove_dir_all(tmp("a"));
        ensure_dir(&d, true).unwrap();
        assert!(d.is_dir());
        let _ = std::fs::remove_dir_all(tmp("a"));
    }

    /// A missing -o named like a file is refused even with --mkdir, for every command; an
    /// existing directory of that name is used, and POSCAR_frames is a directory name
    /// (review 2026-11-22 D6-5)
    #[test]
    fn a_missing_dir_named_like_a_file_is_refused() {
        for name in ["result.csv", "out.extxyz", "POSCAR", "CONTCAR.relaxed"] {
            let d = tmp("named").join(name);
            let _ = std::fs::remove_dir_all(&d);
            let e = ensure_dir(&d, true).unwrap_err().to_string();
            assert!(e.contains("looks like a file name") && !d.exists(), "{name}: {e}");
        }
        let d = tmp("old.csv");
        std::fs::create_dir_all(&d).unwrap();
        ensure_dir(&d, true).unwrap();
        let _ = std::fs::remove_dir_all(&d);
        let d = tmp("named").join("POSCAR_frames");
        ensure_dir(&d, true).unwrap();
        // A trailing / makes it a directory (review of a319386)
        let d = tmp("named").join("train.data/");
        ensure_dir(&d, true).unwrap();
        assert!(d.is_dir());
        let _ = std::fs::remove_dir_all(tmp("named"));
    }

    /// A file where a directory belongs is a mistake worth naming, not something to
    /// discover halfway through writing the products.
    #[test]
    fn a_file_in_the_directorys_place_is_refused() {
        let f = tmp("not_a_dir");
        std::fs::write(&f, "x").unwrap();
        let err = ensure_dir(&f, true).unwrap_err().to_string();
        assert!(err.contains("is not a directory"), "{err}");
        let _ = std::fs::remove_file(&f);
    }

    /// The test runner has no terminal, so this exercises the non-interactive path:
    /// without `--mkdir` the run stops instead of guessing.
    #[test]
    fn without_a_terminal_and_without_mkdir_it_refuses() {
        let d = tmp("never_created");
        let _ = std::fs::remove_dir_all(&d);
        let err = ensure_dir(&d, false).unwrap_err().to_string();
        assert!(err.contains("--mkdir"), "{err}");
        assert!(!d.exists());
    }
}
