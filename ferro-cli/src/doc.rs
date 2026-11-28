//! `ferro doc` — the user manual, compiled into the binary.
//!
//! The manual lives in `docs/src/` as mdBook sources and is embedded here with
//! `include_str!`. Reading it from disk would work only when the source tree is
//! at hand, which is exactly the situation a `cargo install`ed binary is not in.
//! At a few hundred KB it is a rounding error next to the basis-set tables
//! already inside.
//!
//! Topics are named after the subcommand tree (`ferro doc dataset filter`), so
//! the pointer a help page prints is the next command to type rather than a path
//! to go looking for. Pages that describe no single command keep a flat name.
//!
//! Redirected output is the markdown as written, so `ferro doc net > net.md`
//! is the source file. On a terminal it goes through `ferro-render` first: the
//! tables are what breaks when read raw (`|---|---|` source never lines up),
//! and a renderer written here costs no dependency where every library one
//! costs dozens.

use ferro_render as render;

use std::io::{IsTerminal, Write};
use std::process::{Command, Stdio};

use anyhow::Result;

/// One manual page: how it is addressed, and what it contains.
struct Page {
    /// What the user types after `ferro doc`.
    topic: &'static str,
    /// The mdBook source path, shown when listing.
    source: &'static str,
    text: &'static str,
    /// A `##` heading within `text`, when the topic is one section of a page.
    ///
    /// `convert`, `info` and `bader` have no page of their own — they are
    /// sections of the CLI reference. Printing its thousand-odd lines for a
    /// three-line question is not an answer, and splitting the reference into
    /// per-command files would leave the one complete reference in pieces.
    section: Option<&'static str>,
}

/// Every page of `docs/src/` except `python/`, which only `ferro-py doc` serves (CLAUDE.md),
/// in `SUMMARY.md` order.
///
/// The order is the manual's own, not alphabetical: `ferro doc` with no topic
/// prints this list, and a reader scanning it should meet the pages in the order
/// the book introduces them.
const PAGES: &[Page] = &[
    Page {
        topic: "introduction",
        source: "introduction.md",
        text: include_str!("../../docs/src/introduction.md"),
        section: None,
    },
    Page {
        topic: "installation",
        source: "installation.md",
        text: include_str!("../../docs/src/installation.md"),
        section: None,
    },
    Page {
        topic: "data-model",
        source: "data-model.md",
        text: include_str!("../../docs/src/data-model.md"),
        section: None,
    },
    Page {
        topic: "traj gr",
        source: "analysis/gr.md",
        text: include_str!("../../docs/src/analysis/gr.md"),
        section: None,
    },
    Page {
        topic: "traj sq",
        source: "analysis/sq.md",
        text: include_str!("../../docs/src/analysis/sq.md"),
        section: None,
    },
    Page {
        topic: "traj msd",
        source: "analysis/msd.md",
        text: include_str!("../../docs/src/analysis/msd.md"),
        section: None,
    },
    Page {
        topic: "traj angle",
        source: "analysis/angle.md",
        text: include_str!("../../docs/src/analysis/angle.md"),
        section: None,
    },
    Page {
        topic: "traj vanhove",
        source: "analysis/vanhove.md",
        text: include_str!("../../docs/src/analysis/vanhove.md"),
        section: None,
    },
    Page {
        topic: "traj vacf",
        source: "analysis/vacf.md",
        text: include_str!("../../docs/src/analysis/vacf.md"),
        section: None,
    },
    Page {
        topic: "traj rotcorr",
        source: "analysis/rotcorr.md",
        text: include_str!("../../docs/src/analysis/rotcorr.md"),
        section: None,
    },
    Page {
        topic: "traj bondlife",
        source: "analysis/bondlife.md",
        text: include_str!("../../docs/src/analysis/bondlife.md"),
        section: None,
    },
    Page {
        topic: "map density",
        source: "analysis/cube-density.md",
        text: include_str!("../../docs/src/analysis/cube-density.md"),
        section: None,
    },
    Page {
        topic: "map radius",
        source: "analysis/cube-radius.md",
        text: include_str!("../../docs/src/analysis/cube-radius.md"),
        section: None,
    },
    Page {
        topic: "map sdf",
        source: "analysis/cube-sdf.md",
        text: include_str!("../../docs/src/analysis/cube-sdf.md"),
        section: None,
    },
    Page {
        topic: "map chg-sdf",
        source: "analysis/chg-sdf.md",
        text: include_str!("../../docs/src/analysis/chg-sdf.md"),
        section: None,
    },
    Page {
        topic: "net",
        source: "analysis/network.md",
        text: include_str!("../../docs/src/analysis/network.md"),
        section: None,
    },
    Page {
        topic: "build",
        source: "build.md",
        text: include_str!("../../docs/src/build.md"),
        section: None,
    },
    Page {
        topic: "build supercell",
        source: "build.md § ferro build supercell",
        text: include_str!("../../docs/src/build.md"),
        section: Some("## `ferro build supercell`"),
    },
    Page {
        topic: "build vacuum",
        source: "build.md § ferro build vacuum",
        text: include_str!("../../docs/src/build.md"),
        section: Some("## `ferro build vacuum`"),
    },
    Page {
        topic: "build merge",
        source: "build.md § ferro build merge",
        text: include_str!("../../docs/src/build.md"),
        section: Some("## `ferro build merge`"),
    },
    Page {
        topic: "build box",
        source: "build.md § ferro build box",
        text: include_str!("../../docs/src/build.md"),
        section: Some("## `ferro build box`"),
    },
    Page {
        topic: "dataset collect",
        source: "dataset/collect.md",
        text: include_str!("../../docs/src/dataset/collect.md"),
        section: None,
    },
    Page {
        topic: "dataset filter",
        source: "dataset/filter.md",
        text: include_str!("../../docs/src/dataset/filter.md"),
        section: None,
    },
    Page {
        topic: "dataset merge",
        source: "dataset/merge.md",
        text: include_str!("../../docs/src/dataset/merge.md"),
        section: None,
    },
    // ferro-python 的概览（构成、依赖、职责、架构）。它的用法手册 docs/src/python/ 只由
    // `ferro-py doc` 收录，这里不收 —— 两处收录同一份手册迟早走样
    Page {
        topic: "python",
        source: "python.md",
        text: include_str!("../../docs/src/python.md"),
        section: None,
    },
    Page {
        topic: "convert",
        source: "cli-reference.md § ferro convert",
        text: include_str!("../../docs/src/cli-reference.md"),
        section: Some("## `ferro convert`"),
    },
    Page {
        topic: "info",
        source: "cli-reference.md § ferro info",
        text: include_str!("../../docs/src/cli-reference.md"),
        section: Some("## `ferro info`"),
    },
    Page {
        topic: "bader",
        source: "cli-reference.md § ferro bader",
        text: include_str!("../../docs/src/cli-reference.md"),
        section: Some("## `ferro bader`"),
    },
    Page {
        topic: "plotting",
        source: "plotting.md",
        text: include_str!("../../docs/src/plotting.md"),
        section: None,
    },
    Page {
        topic: "cli-reference",
        source: "cli-reference.md",
        text: include_str!("../../docs/src/cli-reference.md"),
        section: None,
    },
    Page {
        topic: "changelog",
        source: "changelog.md",
        text: include_str!("../../docs/src/changelog.md"),
        section: None,
    },
];

/// Topics that are one command's page but reachable under a shorter name too.
///
/// `map velocity` and `map force` share the density page because the three modes
/// differ only in what they accumulate into the same grid.
const ALIASES: &[(&str, &str)] = &[
    ("map velocity", "map density"),
    ("map force", "map density"),
    ("network", "net"),
    ("gr", "traj gr"),
    ("sq", "traj sq"),
    ("msd", "traj msd"),
    ("angle", "traj angle"),
    ("vanhove", "traj vanhove"),
    ("vacf", "traj vacf"),
    ("rotcorr", "traj rotcorr"),
    ("bondlife", "traj bondlife"),
    ("collect", "dataset collect"),
    ("filter", "dataset filter"),
    // No bare "merge": `build merge` exists too, and the alias sent it to dataset only
    // (review 2026-10-30 A7-L10); `ferro doc merge` now lists the topics
];

/// Prints one topic, or the list of topics when none is given.
pub fn run(topic: &[String]) -> Result<()> {
    if topic.is_empty() {
        out!("{}", topic_list());
        return Ok(());
    }
    let asked = topic.join(" ").to_lowercase();
    match find_page(&asked) {
        Some(page) => page_out(&body(page)),
        None => {
            // A mistyped topic gets the list, not just "no": it is right at hand. The error
            // goes out through main like every other command's, after the list (review
            // 2026-11-06 A6-25: this was the one command that exited on its own)
            err!("{}", topic_list());
            errln!();
            anyhow::bail!("no manual page for `{asked}`");
        }
    }
    Ok(())
}

/// The page a (lower-cased) topic names, through [`ALIASES`] first. Shared by [`run`]
/// and the test that every help page's `ferro doc <topic>` line resolves.
fn find_page(asked: &str) -> Option<&'static Page> {
    let resolved = ALIASES
        .iter()
        .find(|(from, _)| *from == asked)
        .map(|(_, to)| *to)
        .unwrap_or(asked);
    PAGES.iter().find(|p| p.topic == resolved)
}

/// The part of the page this topic addresses.
///
/// A whole file when `section` is `None`, otherwise from that heading up to the
/// next one of the same level — the sub-headings under it belong to the section.
fn body(page: &Page) -> String {
    let Some(head) = page.section else {
        return page.text.to_string();
    };
    let level = head.chars().take_while(|c| *c == '#').count();
    let mut out = String::new();
    let mut inside = false;
    // A `#` line inside a fence is a shell comment, not a heading.
    let mut fenced = false;
    for line in page.text.lines() {
        if line.trim_start().starts_with("```") {
            fenced = !fenced;
        }
        if line == head {
            inside = true;
        } else if inside
            && !fenced
            && line.starts_with('#')
            && line.chars().take_while(|c| *c == '#').count() <= level
        {
            break;
        }
        if inside {
            out.push_str(line);
            out.push('\n');
        }
    }
    if out.is_empty() {
        // 小节标题改了名而表没跟上 —— 与其给空白,不如给整页
        return page.text.to_string();
    }
    out
}

fn topic_list() -> String {
    let width = PAGES.iter().map(|p| p.topic.len()).max().unwrap_or(0);
    let mut s = String::from("ferro doc — the user manual\n\nTopics:\n");
    for p in PAGES {
        s.push_str(&format!("  {:<width$}  {}\n", p.topic, p.source));
    }
    s.push_str("\nRead one with:\n  ferro doc dataset filter\n");
    s
}

/// Writes the page out, through `$PAGER` when there is a terminal to page for.
///
/// `git` and `man` behave this way: interactive output is paged, redirected
/// output is not, so `ferro doc net > net.md` stays a plain file. A missing or
/// unusable pager falls back to printing rather than failing — the page is what
/// was asked for; how it scrolls is not.
fn page_out(text: &str) {
    if !std::io::stdout().is_terminal() {
        out!("{text}");
        return;
    }
    let rendered = render::render(text, render::terminal_width(), render::Style::for_terminal());
    let text = rendered.as_str();
    let pager = std::env::var("PAGER").unwrap_or_else(|_| "less -R".to_string());
    let mut parts = pager.split_whitespace();
    let Some(program) = parts.next() else {
        out!("{text}");
        return;
    };

    let spawned = Command::new(program)
        .args(parts)
        .stdin(Stdio::piped())
        .spawn();
    let Ok(mut child) = spawned else {
        out!("{text}");
        return;
    };
    if let Some(stdin) = child.stdin.as_mut() {
        // Pressing q before the end gives the write EPIPE: a normal exit, not an error
        let _ = stdin.write_all(text.as_bytes());
    }
    let _ = child.wait();
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An unknown topic is an `Err` for main to report, not an exit from inside `run`.
    #[test]
    fn an_unknown_topic_is_an_error() {
        let err = run(&["no-such-topic".to_string()]).unwrap_err().to_string();
        assert!(err.contains("no manual page for `no-such-topic`"), "{err}");
    }

    /// Review 2026-10-30 A5-L3: the `ferro doc <topic>` a help page sends the reader to
    /// must exist; CLAUDE.md says a page missing from PAGES leaves it pointing nowhere,
    /// and that was kept by memory alone
    #[test]
    fn every_doc_topic_named_in_the_help_pages_resolves() {
        let help = include_str!("help.rs");
        let mut n = 0;
        for (i, m) in help.match_indices("ferro doc ") {
            let line = help[i + m.len()..].lines().next().unwrap_or("");
            let topic: String = line.chars()
                .take_while(|c| c.is_ascii_alphanumeric() || *c == ' ' || *c == '-')
                .collect();
            let topic = topic.trim();
            if topic.is_empty() {
                continue; // `ferro doc <topic>` in prose
            }
            n += 1;
            assert!(find_page(&topic.to_lowercase()).is_some(), "help.rs sends to `ferro doc {topic}`, which has no page");
        }
        assert!(n >= 20, "only {n} `ferro doc` references found; the scan is broken");
    }

    #[test]
    fn every_topic_is_unique() {
        let mut seen: Vec<&str> = PAGES.iter().map(|p| p.topic).collect();
        seen.sort_unstable();
        let n = seen.len();
        seen.dedup();
        assert_eq!(seen.len(), n, "two pages share a topic name");
    }

    #[test]
    fn every_alias_points_at_a_real_topic() {
        for (from, to) in ALIASES {
            assert!(
                PAGES.iter().any(|p| p.topic == *to),
                "alias `{from}` points at `{to}`, which is not a topic"
            );
            assert!(
                !PAGES.iter().any(|p| p.topic == *from),
                "alias `{from}` shadows a real topic"
            );
        }
    }

    #[test]
    fn whole_pages_follow_the_summary() {
        // The python/ sub-pages belong to `ferro-py doc` only; see the "python" entry of PAGES
        let summary: Vec<&str> = include_str!("../../docs/src/SUMMARY.md")
            .lines()
            .filter_map(|l| Some(l.split_once("](")?.1.split_once(')')?.0))
            .filter(|src| !src.starts_with("python/"))
            .collect();
        let pages: Vec<&str> = PAGES.iter().filter(|p| p.section.is_none()).map(|p| p.source).collect();
        assert_eq!(pages, summary);
    }

    #[test]
    fn every_section_heading_is_present() {
        for p in PAGES {
            let Some(head) = p.section else { continue };
            assert!(
                p.text.lines().any(|l| l == head),
                "`{}` addresses `{head}`, which {} does not contain",
                p.topic,
                p.source
            );
            assert!(body(p).lines().count() > 5, "`{}` resolves to almost nothing", p.topic);
        }
    }

    #[test]
    fn a_comment_in_a_fence_does_not_end_the_section() {
        let page = Page {
            topic: "t",
            source: "t.md",
            text: "## A\n\n```bash\n# a comment\nferro x\n```\n\nafter\n\n## B\n\nb\n",
            section: Some("## A"),
        };
        assert_eq!(body(&page), "## A\n\n```bash\n# a comment\nferro x\n```\n\nafter\n\n");
    }

    #[test]
    fn no_page_is_empty() {
        for p in PAGES {
            assert!(p.text.len() > 200, "{} looks truncated", p.source);
        }
    }

    /// Everything but whitespace, escape codes and the characters that are
    /// markup on one side and decoration on the other.
    fn content(s: &str) -> String {
        const MARKUP: &str = "#*`>|-=+\\[]()•│─═┌┬┐├┼┤└┴┘";
        let mut out = String::new();
        let mut chars = s.chars();
        while let Some(c) = chars.next() {
            if c == '\x1b' {
                // 跳过整段 SGR:ESC [ ... m
                for d in chars.by_ref() {
                    if d == 'm' {
                        break;
                    }
                }
            } else if !c.is_whitespace() && !MARKUP.contains(c) {
                out.push(c);
            }
        }
        out
    }

    /// `[text](url)` becomes `[text]` for a relative url: the renderer prints only the text
    /// of a link to another manual page (review 2026-11-13 C5-10). The manual's relative
    /// links all name a `.md` page or a `#anchor`; `\mathrm{AC}[x](m)` in a formula is no link.
    /// Same rule as the renderer, `ferro-render/src/markdown.rs::inline`
    fn drop_relative_urls(s: &str) -> String {
        let mut out = String::new();
        let mut rest = s;
        while let Some(at) = rest.find("](") {
            let tail = &rest[at + 2..];
            let end = tail.find(')').unwrap();
            let url = &tail[..end];
            let relative = url.starts_with('#') || url.ends_with(".md") || url.contains(".md#");
            out.push_str(&rest[..at + 1]);
            if !relative {
                out.push_str(&rest[at + 1..at + 3 + end]);
            }
            rest = &tail[end + 1..];
        }
        out.push_str(rest);
        out
    }

    #[test]
    fn rendering_loses_no_content() {
        // 渲染只许换排版,不许丢字、改字。围栏行与表格对齐行本身是标记,渲染后不出现。
        // 宽度给足时表格不折行,顺序也必须一致;窄终端下单元格折行,屏幕逐行读会把
        // 相邻列的片段交错,那时只能比字符多重集。
        // 两种样式都不开 unicode:那条路上行内公式被改写成 Unicode,字符本来就该变,
        // 它的正确性由 ferro-render 里 latex 的测试钉住;框线与项目符号在这里本就被滤掉
        use render::{render, Style};
        let sorted = |s: String| {
            let mut v: Vec<char> = s.chars().collect();
            v.sort_unstable();
            v
        };
        for style in [Style { ansi: true, unicode: false }, Style { ansi: false, unicode: false }] {
            for p in PAGES {
                let src = body(p);
                let without_markup: String = src
                    .lines()
                    .filter(|l| !l.trim_start().starts_with("```"))
                    .filter(|l| !(l.starts_with('|') && l.chars().all(|c| "|-: ".contains(c))))
                    .collect::<Vec<_>>()
                    .join("\n");
                let want = content(&drop_relative_urls(&without_markup));

                let got = content(&render(&src, 10_000, style));
                if want != got {
                    let at = want.chars().zip(got.chars()).take_while(|(a, b)| a == b).count();
                    let near: String = want.chars().skip(at.saturating_sub(40)).take(80).collect();
                    let near_got: String = got.chars().skip(at.saturating_sub(40)).take(80).collect();
                    panic!("`{}` ({style:?}) 在第 {at} 个字符处分岔\n原文:{near}\n渲染:{near_got}", p.topic);
                }
                assert!(
                    sorted(want.clone()) == sorted(content(&render(&src, 80, style))),
                    "`{}` ({style:?}) 在 80 列下丢了或多了字符",
                    p.topic
                );
            }
        }
    }
}
