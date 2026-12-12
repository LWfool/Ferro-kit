//! Rules the manifests must keep, which no compiler checks.

use std::path::{Path, PathBuf};

fn manifest(dir: &str) -> String {
    let path: PathBuf = Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join(dir).join("Cargo.toml");
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The `ferro-*` names on the dependency lines of a manifest: every table whose header holds
/// `dependencies` (dev, build and target tables too), keys, `[dependencies.ferro-x]` headers,
/// `package = ` renames and paths alike. Comments are skipped.
fn ferro_dependencies(text: &str) -> Vec<String> {
    let mut found = Vec::new();
    let mut in_deps = false;
    for line in text.lines().map(str::trim) {
        if line.starts_with('#') {
            continue;
        }
        if line.starts_with('[') {
            in_deps = line.contains("dependencies");
        }
        if !in_deps {
            continue;
        }
        let line = line.split('#').next().unwrap_or_default();
        for (k, _) in line.match_indices("ferro-") {
            let name: String = line[k..].chars().take_while(|c| c.is_ascii_alphanumeric() || *c == '-').collect();
            if !found.contains(&name) {
                found.push(name);
            }
        }
    }
    found
}

/// CLAUDE.md「分层铁律」: the middle crates depend on ferro-core alone among ferro crates, and
/// ferro-core and ferro-render on none. Only convention held it; one added dependency line broke
/// it with no test failing (review 2026-12-10 F8-5)
#[test]
fn middle_crates_depend_on_no_other_ferro_crate() {
    for (krate, allowed) in [
        ("ferro-core", &[][..]),
        ("ferro-render", &[]),
        ("ferro-io", &["ferro-core"]),
        ("ferro-structure", &["ferro-core"]),
        ("ferro-analysis", &["ferro-core"]),
    ] {
        let extra: Vec<String> = ferro_dependencies(&manifest(krate))
            .into_iter()
            .filter(|d| !allowed.contains(&d.as_str()))
            .collect();
        assert!(extra.is_empty(), "{krate} depends on {extra:?}; shared types go down into ferro-core");
    }
}

#[test]
fn every_form_of_a_dependency_line_is_seen() {
    let text = "[package]\nname = \"ferro-io\"\n\n[dependencies]\n# ferro-render in a comment\n\
        ferro-core = { path = \"../ferro-core\" }\nio = { package = \"ferro-io\", path = \"../x\" }\n\n\
        [dependencies.ferro-analysis]\npath = \"../ferro-analysis\"\n\n\
        [target.'cfg(unix)'.dev-dependencies]\nferro-structure = { path = \"../ferro-structure\" }\n";
    assert_eq!(ferro_dependencies(text), ["ferro-core", "ferro-io", "ferro-analysis", "ferro-structure"]);
}

/// The first `key = "value"` of `table` in a manifest.
fn field(text: &str, table: &str, key: &str) -> String {
    let body = text.split(&format!("[{table}]\n")).nth(1).unwrap_or_else(|| panic!("no [{table}]"));
    body.lines()
        .take_while(|l| !l.starts_with('['))
        .find_map(|l| l.strip_prefix(key)?.trim_start().strip_prefix('=').map(|v| v.trim().trim_matches('"').to_string()))
        .unwrap_or_else(|| panic!("no {key} in [{table}]"))
}

/// ferro-python is its own workspace and cannot inherit `workspace.package`: its version,
/// edition and rust-version are written a second time, which pytest compared for the version
/// only and only at a tag (review 2026-12-10 F8-2, user decision D10 = A)
#[test]
fn ferro_python_keeps_the_workspace_version_edition_and_msrv() {
    let (root, python) = (manifest("."), manifest("ferro-python"));
    for key in ["version", "edition", "rust-version"] {
        assert_eq!(field(&python, "package", key), field(&root, "workspace.package", key),
                   "ferro-python/Cargo.toml {key} differs from the root's workspace.package");
    }
}
