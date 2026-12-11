//! Shared plumbing for AIMD output readers (CP2K, VASP, Quantum ESPRESSO).
//!
//! The three formats print different things, but a caller collecting frames
//! into a dataset asks the same questions of all of them: how many steps did
//! the file claim, how many survived, and why did the rest go. [`AimdStats`]
//! answers those; [`sniff`] decides which reader to hand the file to.

use std::path::Path;

use anyhow::{bail, Result};
use ferro_core::Trajectory;

/// Which AIMD program wrote a file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AimdFormat {
    Cp2kMd,
    Cp2kSp,
    VaspOutcar,
    VaspXml,
    QeOut,
}

impl AimdFormat {
    /// Human-readable name, for messages. Not [`crate::Format::name`], which is the short
    /// name in the format table (`CP2K output` for both CP2K logs): two audiences, two
    /// wordings, kept apart on purpose (review 2026-10-30 A1-L13).
    pub fn name(self) -> &'static str {
        match self {
            Self::Cp2kMd => "CP2K MD output",
            Self::Cp2kSp => "CP2K single-point output",
            Self::VaspOutcar => "VASP OUTCAR",
            Self::VaspXml => "VASP vasprun.xml",
            Self::QeOut => "Quantum ESPRESSO pw.x output",
        }
    }

    /// How this reader decides a frame's SCF converged.
    ///
    /// The two VASP paths do not use the same criterion, and a caller comparing
    /// drop counts between them deserves to be told which one applied.
    pub fn convergence_rule(self) -> &'static str {
        match self {
            Self::Cp2kMd => "SCF run converged",
            Self::Cp2kSp => "SCF run converged",
            Self::VaspOutcar => "EDIFF reached",
            Self::VaspXml => "SCF steps < NELM",
            Self::QeOut => "no `convergence NOT achieved`",
        }
    }
}

/// What a reader dropped, and what the file claimed to hold.
///
/// Frame dropping happens inside the readers because every criterion needs the
/// surrounding text (the SCF marker above the anchor, the block line count, the
/// first frame's composition); the counts travel out so the caller can report
/// them instead of a reader printing behind its back.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AimdStats {
    pub format: AimdFormat,
    /// Frame anchors seen, i.e. steps the file claims
    pub n_steps: usize,
    pub n_kept: usize,
    pub n_scf_failed: usize,
    pub n_incomplete: usize,
    pub n_bad_composition: usize,
    /// CP2K MD frames with no cell line after the force block: the run did not print
    /// `&MOTION/&PRINT/&CELL` to `__STD_OUT__`. Kept apart from `n_incomplete` so the
    /// report can name the cause instead of calling every frame broken.
    pub n_no_cell: usize,
    /// Frames with a `nan` / `inf` coordinate, e.g. the last step of a run that blew up.
    /// Dropped here as the other bad frames are; every other reader refuses the file
    /// (review 2026-11-13 C1-12)
    pub n_not_finite: usize,
    /// Frames whose block offsets differ from the first frame's.
    ///
    /// CP2K only — the VASP readers anchor every block by token and never
    /// count on an offset, so they have nothing to drift.
    pub n_layout_drift: usize,
    /// Restart markers in the file; > 1 means the run was restarted in place.
    ///
    /// CP2K only: a restarted VASP run writes a separate OUTCAR rather than
    /// appending, so this stays 0 there.
    pub n_restarts: usize,
    /// First and last step number the file claims.
    ///
    /// The span a file covers, not the frames that survived. Restarting from a
    /// checkpoint makes two files overlap here, and a caller concatenating them
    /// can only show that overlap if it knows the spans.
    pub steps: Option<(i64, i64)>,
    /// Program version the file reports, when it prints one.
    pub version: Option<String>,
    /// Why that version deserves a second look, or `None` when it does not.
    ///
    /// CP2K reprints its log layout between releases, and ferro has fixtures
    /// for only some of them. A reader that recognises the blocks anyway still
    /// says so here rather than printing behind the caller's back — same rule
    /// as the drop counts above.
    pub version_note: Option<String>,
}

impl AimdStats {
    pub fn new(format: AimdFormat) -> Self {
        Self {
            format,
            n_steps: 0,
            n_kept: 0,
            n_scf_failed: 0,
            n_incomplete: 0,
            n_bad_composition: 0,
            n_no_cell: 0,
            n_not_finite: 0,
            n_layout_drift: 0,
            n_restarts: 0,
            steps: None,
            version: None,
            version_note: None,
        }
    }

    pub fn n_dropped(&self) -> usize {
        self.n_scf_failed + self.n_incomplete + self.n_bad_composition + self.n_no_cell
            + self.n_not_finite
    }

    /// The parts of [`n_dropped`](Self::n_dropped), one wording for every message that
    /// reports them, so they always add up (review 2026-10-30 A1-M3)
    pub fn breakdown(&self) -> String {
        format!(
            "{} SCF not converged ({}), {} incomplete, {} composition, {} no cell line, \
             {} not finite",
            self.n_scf_failed, self.format.convergence_rule(), self.n_incomplete,
            self.n_bad_composition, self.n_no_cell, self.n_not_finite
        )
    }
}

/// The value of CP2K's `GLOBAL| Run type` line, when the head holds one.
fn run_type(head: &str) -> Option<String> {
    head.lines()
        .find_map(|l| {
            // token-prefix match; the readers' copies stay unshared (review D-2,
            // reason on cp2k_sp.rs::starts_with_tokens)
            let mut it = l.split_whitespace();
            ["GLOBAL|", "Run", "type"].iter().all(|t| it.next() == Some(*t))
                // The word after the three, not the line's last: a line cut after `type` has
                // no run type, and used to read as one named `type`, so MD (review 2026-12-10 F2-G7)
                .then(|| it.next().map(str::to_string))
        })
        .flatten()
}

/// How far [`sniff`] reads looking for CP2K's run type.
const SNIFF_MAX_LINES: usize = 5000;

/// Takes `step` as the last step of the span a file covers, and as the first when the span
/// is still empty ([`AimdStats::steps`]). The four AIMD readers call this one.
pub(crate) fn extend_span(span: &mut Option<(i64, i64)>, step: i64) {
    *span = Some((span.map_or(step, |(first, _)| first), step));
}

/// Identifies an AIMD output file by its content, not by its name.
///
/// Naming cannot carry this: VASP writes `OUTCAR` with no extension at all,
/// people rename it to `run.outcar`, and `.out` is too generic to belong to
/// any one program. The banners are unambiguous and cost one read of the head
/// of the file.
pub fn sniff(path: &Path) -> Result<AimdFormat> {
    let mut lines = super::util::text_lines(path)?;
    let mut head = String::new();
    let mut cp2k = false;
    // Every banner is in the first few lines, but CP2K's `GLOBAL| Run type` comes
    // after its input echo and the build information, which grow with the input
    // (line 46 in a fixture). So: 96 lines, and past that keep going only while a
    // CP2K banner waits for its run type, up to a cap that bounds a non-matching file.
    for n in 0.. {
        let Some(line) = lines.next().transpose()? else { break };
        let found_run_type = line.contains("GLOBAL| Run type");
        cp2k |= line.contains("CP2K|");
        head.push_str(&line);
        head.push('\n');
        if found_run_type || (n >= 96 && !cp2k) || n >= SNIFF_MAX_LINES {
            break;
        }
    }

    // vasprun's <?xml is always line 1, and OUTCAR's " vasp.6.4.2 ..." is line 1 too.
    // CP2K's banner comes later, within the head read above (96 lines, longer while a CP2K
    // banner waits for its run type); the OUTCAR check scans all of that head
    if head.contains("<?xml") || head.contains("<modeling>") {
        return Ok(AimdFormat::VaspXml);
    }
    if head.contains("CP2K|") || head.contains("**** **** ******  **  PROGRAM STARTED") {
        // 同一个 .out 扩展名下 CP2K 写两种完全不同的布局,由它自己的 run type
        // 区分。读不到那一行就说出来:此前默认按 MD 走,于是一份被裁过头的单点
        // 日志会静默变成「MD 找不到 Step number 锚点」,报的错与真正的原因无关
        return match run_type(&head).as_deref() {
            Some("ENERGY") | Some("ENERGY_FORCE") => Ok(AimdFormat::Cp2kSp),
            Some(_) => Ok(AimdFormat::Cp2kMd),
            None => bail!(
                "{}: a CP2K banner but no `GLOBAL| Run type` line, so the MD and \
                 single-point layouts cannot be told apart",
                path.display()
            ),
        };
    }
    // After CP2K, whose head may hold `vasp.` at a line start: an input named vasp.inp, or a
    // `PROGRAM STARTED IN` path wrapped before a `vasp.x` directory. An OUTCAR has no `CP2K|`.
    // Anchored to the line start all the same (review 2026-11-22 D2-1)
    if head.lines().any(|l| l.trim_start().starts_with("vasp.")) {
        return Ok(AimdFormat::VaspOutcar);
    }
    if head.contains("Program PWSCF") {
        return Ok(AimdFormat::QeOut);
    }
    // QE 的其他程序（GIPAW、pp.x……）横幅格式相同，点名说出来，别让人以为是没认出 QE
    if let Some(program) = head.lines()
        .find_map(|l| l.trim_start().strip_prefix("Program ")?.split_whitespace().next())
        .filter(|_| head.contains("Quantum ESPRESSO") || head.contains("quantum-espresso"))
    {
        bail!(
            "{}: a Quantum ESPRESSO `{program}` output; ferro reads pw.x (`Program PWSCF`) output only",
            path.display()
        );
    }
    bail!(
        "{}: cannot tell which program wrote this. Recognised: VASP OUTCAR \
         (a `vasp.X.Y` banner), VASP vasprun.xml (an `<?xml` declaration), \
         CP2K output (a `CP2K|` banner) and pw.x output (a `Program PWSCF` banner)",
        path.display()
    )
}

/// Reads an AIMD output as the given format, reporting what was dropped.
///
/// The format is a parameter rather than something decided here, so a caller
/// holding a better answer than the banner — the user, typically — can say so.
pub fn read_aimd_as(path: &Path, fmt: AimdFormat) -> Result<(Trajectory, AimdStats)> {
    let (mut traj, mut stats) = match fmt {
        AimdFormat::Cp2kMd => super::cp2k_md::read_cp2k_md(path),
        AimdFormat::Cp2kSp => super::cp2k_sp::read_cp2k_sp(path),
        AimdFormat::VaspOutcar => super::vasp_outcar::read_vasp_outcar(path),
        AimdFormat::VaspXml => super::vasprun::read_vasprun(path),
        AimdFormat::QeOut => super::qe_out::read_qe_out(path),
    }?;
    let before = traj.frames.len();
    traj.frames.retain(|f| super::util::first_non_finite(f).is_none());
    stats.n_not_finite = before - traj.frames.len();
    stats.n_kept -= stats.n_not_finite;
    // At least one frame, for every format. CP2K and QE already refuse with a more
    // specific hint; the VASP readers returned an empty trajectory, which `collect`
    // then joined to the run's other files (see the test below).
    if traj.frames.is_empty() {
        bail!(
            "parsing {}: no usable frame: {} step(s), {} dropped ({})",
            path.display(), stats.n_steps, stats.n_dropped(), stats.breakdown()
        );
    }
    // The readers already share one table between identical neighbours as they read
    // (review 2026-12-09 E2-18). This joins the frames `retain` above just made neighbours:
    // two that a dropped frame used to separate may hold equal tables (review 2026-12-10
    // F2-13). Python's `read_output` and `collect` come this way (review 2026-11-06 A8-2)
    traj.share_sites();
    Ok((traj, stats))
}

/// Reads any recognised AIMD output, identifying the format by its banner.
pub fn read_aimd(path: &Path) -> Result<(Trajectory, AimdStats)> {
    read_aimd_as(path, sniff(path)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    fn p(name: &str) -> PathBuf {
        PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../tests")).join(name)
    }

    /// A file whose every step was dropped is an error for every format, not an empty
    /// trajectory: `collect` skips an error, but an empty Ok joined the run's other
    /// files and poisoned the composition check, losing the good file with it.
    #[test]
    fn a_file_with_no_usable_frame_is_an_error_for_vasp_too() {
        let text = std::fs::read_to_string(p("vasp_OUTCAR_2frames")).unwrap();
        let head: String = text.lines().take(1800).map(|l| format!("{l}\n")).collect();
        let f = crate::testutil::tmp_path(&format!("ferro_outcar_no_frame_{}", std::process::id()));
        std::fs::write(&f, head).unwrap();
        let err = read_aimd_as(&f, AimdFormat::VaspOutcar).unwrap_err().to_string();
        assert!(err.contains("no usable frame"), "{err}");
        let _ = std::fs::remove_file(&f);
    }

    /// A frame with a nan coordinate (a run that blew up) is dropped and counted, as an
    /// unconverged one is, instead of failing the file (review 2026-11-13 C1-12)
    #[test]
    fn a_frame_with_a_nan_coordinate_is_dropped_and_counted() {
        let (good, _) = read_aimd(&p("qe75_md.out")).unwrap();
        let text = std::fs::read_to_string(p("qe75_md.out")).unwrap();
        // The first ATOMIC_POSITIONS block is frame 1 (frame 0 is the input geometry; the
        // last block has no energy after it and is no frame)
        let at = text.find("ATOMIC_POSITIONS").unwrap();
        let x = at + text[at..].find("0.8433996476").unwrap();
        let bad = format!("{}NaN{}", &text[..x], &text[x + "0.8433996476".len()..]);
        let f = crate::testutil::tmp_path(&format!("ferro_qe_nan_{}", std::process::id()));
        std::fs::write(&f, bad).unwrap();
        let (traj, st) = read_aimd_as(&f, AimdFormat::QeOut).unwrap();
        assert_eq!(traj.n_frames(), good.n_frames() - 1);
        assert_eq!((st.n_not_finite, st.n_kept), (1, traj.n_frames()));
        assert!(st.breakdown().contains("1 not finite"), "{}", st.breakdown());
        let _ = std::fs::remove_file(&f);
    }

    /// Every AIMD format leaves one shared site table, as `read_as` does; cp2k and qe used to give
    /// each frame its own on this path, which Python's `read_output` and collect take
    /// (review 2026-11-06 A8-2)
    #[test]
    fn frames_share_one_site_table() {
        for f in ["cp2k_md_3frames.out", "qe75_md.out", "vasp_OUTCAR_2frames"] {
            let (traj, _) = read_aimd(&p(f)).unwrap();
            assert!(traj.frames.iter().all(|fr| fr.shares_sites_with(&traj.frames[0])), "{f}");
        }
    }

    #[test]
    fn sniffs_by_content_not_by_name() {
        // 这两份 fixture 的名字都不是 VASP 自己写出来的名字
        assert_eq!(sniff(&p("vasp_OUTCAR_2frames")).unwrap(), AimdFormat::VaspOutcar);
        assert_eq!(sniff(&p("vasp_vasprun_2frames.xml")).unwrap(), AimdFormat::VaspXml);
    }

    /// Review 2026-12-10 F2-G7: a `GLOBAL| Run type` line cut after `type` names no run type
    #[test]
    fn a_run_type_line_cut_before_its_value_names_none() {
        assert_eq!(run_type(" GLOBAL| Run type                 MD\n").as_deref(), Some("MD"));
        assert_eq!(run_type(" GLOBAL| Run type\n"), None);
    }

    /// `vasp.` inside a CP2K line (an input named vasp.inp) is no OUTCAR banner; the banner
    /// opens its line (review 2026-11-22 D2-1)
    #[test]
    fn a_cp2k_log_naming_vasp_inp_is_still_cp2k() {
        let f = crate::testutil::tmp_path(&format!("ferro_cp2k_vasp_inp_{}.out", std::process::id()));
        let text = " CP2K| version string: CP2K version 2025.2\n \
                    GLOBAL| Input file name                                    vasp.inp\n \
                    GLOBAL| Run type                                                 MD\n";
        std::fs::write(&f, text).unwrap();
        assert_eq!(sniff(&f).unwrap(), AimdFormat::Cp2kMd);
        // CP2K wraps a long start directory, and a `vasp.x` component can open the next line
        let wrapped = " **** **** ******  **  PROGRAM STARTED IN /home/user/project/aaaaaaaa\n \
                       **** **** ******  **                       \n \
                                                                  vasp.compare/run1\n \
                       CP2K| version string: CP2K version 2025.2\n \
                       GLOBAL| Run type                                     ENERGY_FORCE\n";
        std::fs::write(&f, wrapped).unwrap();
        assert_eq!(sniff(&f).unwrap(), AimdFormat::Cp2kSp);
        let _ = std::fs::remove_file(&f);
    }

    /// Two CP2K layouts share the `.out` extension; the run type tells them apart.
    #[test]
    fn a_cp2k_out_is_split_by_its_run_type_not_its_extension() {
        assert_eq!(sniff(&p("cp2k_md_3frames.out")).unwrap(), AimdFormat::Cp2kMd);
        assert_eq!(sniff(&p("5Al_0003_1500K_f394.out")).unwrap(), AimdFormat::Cp2kSp);
    }

    #[test]
    fn a_run_type_line_is_found_wherever_cp2k_puts_it() {
        let head = " GLOBAL| Run type                                          ENERGY_FORCE\n";
        assert_eq!(run_type(head).as_deref(), Some("ENERGY_FORCE"));
        // MD_PAR| 之类的别行不该被当成 run type
        assert_eq!(run_type(" MD_PAR| Ensemble type   NVT\n"), None);
    }

    /// A CP2K file with no run type is ambiguous, and says so.
    ///
    /// Defaulting to MD used to hide this: a truncated single-point log became
    /// "MD| Step number not found", an error about the wrong thing entirely.
    #[test]
    fn a_cp2k_file_without_a_run_type_says_so() {
        let f = crate::testutil::tmp_path("ferro_no_run_type.out");
        std::fs::write(&f, " CP2K| version string: CP2K version 2025.2\n hello\n").unwrap();
        let msg = format!("{:#}", sniff(&f).unwrap_err());
        assert!(msg.contains("Run type"), "{msg}");
        let _ = std::fs::remove_file(&f);
    }

    /// A long input echo pushes `GLOBAL| Run type` past the first 96 lines; the
    /// banner is still read as CP2K and the run type still found (review C-9).
    #[test]
    fn a_late_cp2k_run_type_is_still_found() {
        let f = crate::testutil::tmp_path("ferro_late_run_type.out");
        let echo: String = (0..300).map(|i| format!(" ECHO| line {i}\n")).collect();
        let text = format!(" CP2K| version string: CP2K version 2025.2\n{echo} GLOBAL| Run type    ENERGY_FORCE\n");
        std::fs::write(&f, text).unwrap();
        assert_eq!(sniff(&f).unwrap(), AimdFormat::Cp2kSp);
        let _ = std::fs::remove_file(&f);
    }

    #[test]
    fn an_unrecognised_file_names_what_is_recognised() {
        let f = crate::testutil::tmp_path("nothing.out");
        std::fs::write(&f, "hello\nworld\n").unwrap();
        let e = sniff(&f).unwrap_err();
        let msg = format!("{e:#}");
        for expect in ["OUTCAR", "vasprun.xml", "CP2K"] {
            assert!(msg.contains(expect), "{msg}");
        }
    }

    #[test]
    fn the_convergence_rule_is_named_per_format() {
        // 两条 VASP 路径判据不同,丢帧数对不上时得说得清为什么
        assert_ne!(
            AimdFormat::VaspOutcar.convergence_rule(),
            AimdFormat::VaspXml.convergence_rule()
        );
    }

    #[test]
    #[ignore = "reads the multi-hundred-MB files under examples/"]
    fn the_full_files_agree_with_dpdata() {
        let (o, os) = read_aimd(
            std::path::Path::new("../examples/vasp/50Z50P_0.970_3000K.outcar")).unwrap();
        assert_eq!(o.n_frames(), 2000, "dpdata reads 2000 frames");
        assert_eq!(os.n_restarts, 1, "1..1575 then 1..425");
        assert_eq!(os.n_incomplete, 1, "step 1576 was cut off mid-run");

        let (x, xs) = read_aimd(
            std::path::Path::new("../examples/vasp/vasprun.xml")).unwrap();
        assert_eq!(x.n_frames(), 425);
        assert_eq!(xs.n_dropped(), 0);

        // vasprun 恰好是那份 OUTCAR 的第二段:末帧必须是同一个构型
        let a = o.frames.last().unwrap();
        let b = x.frames.last().unwrap();
        assert!((a.energy.unwrap() - b.energy.unwrap()).abs() < 1e-8);
        for i in [0usize, 296] {
            let (pa, pb) = (a.atom(i).position, b.atom(i).position);
            // OUTCAR 打 5 位小数,vasprun 打分数坐标全精度
            assert!((pa - pb).norm() < 1e-4, "atom {i}: {pa:?} vs {pb:?}");
        }
    }

    /// Every part of `n_dropped` is in the breakdown; the old VASP message left out the
    /// no-cell count, so "5 dropped (0 SCF, 0 incomplete, 0 composition)" could happen.
    #[test]
    fn breakdown_names_every_part_of_n_dropped() {
        let mut s = AimdStats::new(AimdFormat::Cp2kMd);
        (s.n_scf_failed, s.n_incomplete, s.n_bad_composition, s.n_no_cell) = (1, 2, 3, 4);
        let b = s.breakdown();
        for part in ["1 SCF not converged", "2 incomplete", "3 composition", "4 no cell line"] {
            assert!(b.contains(part), "{part}: {b}");
        }
        assert_eq!(s.n_dropped(), 10);
    }
}
