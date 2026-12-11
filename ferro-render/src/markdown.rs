//! Markdown → terminal text: blocks, inline marks, word wrap, tables.
//!
//! Three extension points that do not touch each other:
//!
//! - a new block type is a variant in [`split_blocks`] plus one `render_*`
//! - a new inline mark is one more flag on [`Look`], set in [`inline`]
//! - a change of style stays inside the `render_*` functions
//!
//! Formulas are handed to [`crate::latex`] as opaque spans.

use std::fmt::Write as _;

use crate::latex::latex;

/// What the terminal can be trusted to show.
#[derive(Clone, Copy, Debug)]
pub struct Style {
    /// SGR escape codes: bold, colour, underline.
    pub ansi: bool,
    /// Bullets and box-drawing characters outside ASCII.
    pub unicode: bool,
}

impl Style {
    pub fn for_terminal() -> Self {
        // Windows 的老 conhost 不认 ANSI,代码页也未必显示得了框线字符 ——
        // 在那里宁可朴素也要能读,不去赌控制台的配置
        if cfg!(windows) {
            return Style { ansi: false, unicode: false };
        }
        Style {
            ansi: ansi_allowed(std::env::var_os("NO_COLOR"), std::env::var_os("TERM")),
            unicode: true,
        }
    }
}

/// no-color.org: only a non-empty `NO_COLOR` turns colour off; `TERM=dumb` has no
/// escape codes either (review R9-8).
fn ansi_allowed(no_color: Option<std::ffi::OsString>, term: Option<std::ffi::OsString>) -> bool {
    no_color.is_none_or(|v| v.is_empty()) && term.is_none_or(|t| t != "dumb")
}

/// Prose is not reflowed wider than this, however wide the terminal is.
const MAX_TEXT_WIDTH: usize = 100;

/// Columns of the terminal on stdout: the tty itself, then `$COLUMNS`, then 80.
pub fn terminal_width() -> usize {
    tty_width()
        .or_else(|| std::env::var("COLUMNS").ok()?.trim().parse().ok())
        .filter(|&w| w > 0)
        .unwrap_or(80)
}

#[cfg(unix)]
fn tty_width() -> Option<usize> {
    // SAFETY: winsize 是纯数据结构,全零是合法值;ioctl 只往里写,失败时返回 -1
    let mut ws: libc::winsize = unsafe { std::mem::zeroed() };
    let rc = unsafe { libc::ioctl(libc::STDOUT_FILENO, libc::TIOCGWINSZ, &mut ws) };
    (rc == 0 && ws.ws_col > 0).then_some(ws.ws_col as usize)
}

// Windows 不查控制台:退回 COLUMNS / 80,排版差一点但照样能读
#[cfg(not(unix))]
fn tty_width() -> Option<usize> {
    None
}

/// Renders a manual page for a terminal `width` columns wide.
pub fn render(md: &str, width: usize, style: Style) -> String {
    let text_width = width.clamp(20, MAX_TEXT_WIDTH);
    let blocks: Vec<String> = split_blocks(md)
        .iter()
        .map(|b| match b {
            Block::Heading { level, text } => render_heading(*level, text, text_width, style),
            Block::Para { indent, text } => render_para(*indent, text, text_width, style),
            Block::Code { indent, lines } => render_code(*indent, lines),
            Block::Quote(lines) => render_quote(lines, text_width, style),
            Block::List(items) => render_list(items, text_width, style),
            Block::Rule => rule(if style.unicode { '─' } else { '-' }, text_width),
            Block::Table(lines) => render_table(lines, width.max(20), style),
            Block::Math(lines) => render_math(lines, text_width, style),
        })
        .collect();
    let mut out = blocks.join("\n\n");
    out.push('\n');
    out
}

// ─── 块切分 ─────────────────────────────────────────────────────────────

#[derive(Debug, PartialEq)]
enum Block<'a> {
    Heading { level: usize, text: &'a str },
    /// Source lines joined with single spaces; wrapping is redone at render.
    Para { indent: usize, text: String },
    /// Fence lines dropped, the fence's own indentation removed.
    Code { indent: usize, lines: Vec<&'a str> },
    Table(Vec<&'a str>),
    /// Lines with the `>` marker removed; an empty line separates paragraphs.
    Quote(Vec<&'a str>),
    List(Vec<Item>),
    Rule,
    /// `$$` lines as written, delimiters included; converted at render.
    Math(Vec<&'a str>),
}

#[derive(Debug, PartialEq)]
struct Item {
    indent: usize,
    /// `-`, `*`, `+`, or a number with its dot.
    marker: String,
    text: String,
}

/// Cuts a page into blocks by looking only at how each line starts.
fn split_blocks(md: &str) -> Vec<Block<'_>> {
    let lines: Vec<&str> = md.lines().collect();
    let mut blocks = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let line = lines[i];
        let trimmed = line.trim_start();
        let indent = line.len() - trimmed.len();
        if trimmed.is_empty() {
            i += 1;
        } else if trimmed.starts_with("```") {
            // 列表项里的围栏整体缩进,正文去掉同样的缩进才对得齐
            let mut body = Vec::new();
            i += 1;
            while i < lines.len() && !lines[i].trim_start().starts_with("```") {
                let l = lines[i];
                // ASCII blanks only: a multi-byte blank (U+3000) is content, and cutting at
                // `indent` bytes inside one panicked (review 2026-11-13 C5-9)
                let strip = l.len() - l.trim_start_matches([' ', '\t']).len();
                body.push(&l[strip.min(indent)..]);
                i += 1;
            }
            i += 1; // 闭合围栏;文件末尾没闭合时越过末尾,循环条件兜住
            blocks.push(Block::Code { indent, lines: body });
        } else if trimmed.starts_with("$$") {
            let start = i;
            // trailing blanks are not content: `$$  ` opens a block (review R9-3)
            let t = trimmed.trim_end();
            let single = t.len() > 2 && t.ends_with("$$");
            i += 1;
            if !single {
                while i < lines.len() {
                    let closed = lines[i].trim_end().ends_with("$$");
                    i += 1;
                    if closed {
                        break;
                    }
                }
            }
            blocks.push(Block::Math(lines[start..i].to_vec()));
        } else if let Some(level) = heading_level(line) {
            blocks.push(Block::Heading { level, text: line[level..].trim() });
            i += 1;
        } else if is_rule(line) {
            blocks.push(Block::Rule);
            i += 1;
        } else if trimmed.starts_with('|') {
            let start = i;
            while i < lines.len() && lines[i].trim_start().starts_with('|') {
                i += 1;
            }
            blocks.push(Block::Table(lines[start..i].to_vec()));
        } else if trimmed.starts_with('>') {
            let mut body = Vec::new();
            while i < lines.len() && lines[i].trim_start().starts_with('>') {
                let rest = &lines[i].trim_start()[1..];
                body.push(rest.trim_prefix(' '));
                i += 1;
            }
            blocks.push(Block::Quote(body));
        } else if list_marker(trimmed).is_some() {
            let mut items: Vec<Item> = Vec::new();
            while i < lines.len() {
                let l = lines[i];
                let t = l.trim_start();
                if let Some((marker, rest)) = list_marker(t) {
                    items.push(Item {
                        indent: l.len() - t.len(),
                        marker: marker.to_string(),
                        text: rest.trim().to_string(),
                    });
                } else if t.is_empty() || starts_block(l) {
                    break;
                } else if let Some(last) = items.last_mut() {
                    // 续行:缩进的与不缩进的(惰性续行)都归上一项
                    last.text.push(' ');
                    last.text.push_str(t.trim_end());
                }
                i += 1;
            }
            blocks.push(Block::List(items));
        } else {
            let mut text = String::new();
            while i < lines.len() && !lines[i].trim().is_empty() && !starts_block(lines[i]) {
                if !text.is_empty() {
                    text.push(' ');
                }
                text.push_str(lines[i].trim());
                i += 1;
            }
            blocks.push(Block::Para { indent, text });
        }
    }
    blocks
}

/// Whether a line opens a block other than a paragraph — which also ends one.
fn starts_block(line: &str) -> bool {
    let t = line.trim_start();
    t.starts_with("```")
        || t.starts_with("$$")
        || t.starts_with('|')
        || t.starts_with('>')
        || heading_level(line).is_some()
        || is_rule(line)
        || list_marker(t).is_some()
}

fn heading_level(line: &str) -> Option<usize> {
    let level = line.chars().take_while(|&c| c == '#').count();
    ((1..=6).contains(&level) && line[level..].starts_with(' ')).then_some(level)
}

fn is_rule(line: &str) -> bool {
    line.len() >= 3 && line.chars().all(|c| c == '-')
}

/// `- x`, `* x`, `+ x` or `12. x` → the marker and the rest.
fn list_marker(t: &str) -> Option<(&str, &str)> {
    for bullet in ["- ", "* ", "+ "] {
        if let Some(rest) = t.strip_prefix(bullet) {
            return Some((&t[..1], rest));
        }
    }
    let digits = t.chars().take_while(|c| c.is_ascii_digit()).count();
    if digits > 0 && t[digits..].starts_with(". ") {
        return Some((&t[..digits + 1], &t[digits + 2..]));
    }
    None
}

// ─── 行内 ───────────────────────────────────────────────────────────────

/// The marks in effect on a run of text. Marks nest, so this is a set of
/// flags rather than one kind per span.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct Look {
    bold: bool,
    italic: bool,
    code: bool,
    math: bool,
    link: bool,
    dim: bool,
    /// A math span whose text is already converted by [`prerender`]
    rendered: bool,
}

impl Look {
    fn or(self, o: Look) -> Look {
        Look {
            bold: self.bold || o.bold,
            italic: self.italic || o.italic,
            code: self.code || o.code,
            math: self.math || o.math,
            link: self.link || o.link,
            dim: self.dim || o.dim,
            rendered: self.rendered || o.rendered,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
struct Span {
    text: String,
    look: Look,
}

/// The one inline parser: a single left-to-right scan.
///
/// Not a chain of `replace` calls — marks exclude each other (`**` inside code
/// is not bold, a link's text can be bold), and a replace chain breaks the
/// moment a third mark is added. Code and math are opaque: nothing inside them
/// is parsed.
fn inline(text: &str) -> Vec<Span> {
    let chars: Vec<char> = text.chars().collect();
    let mut out = Vec::new();
    let mut buf = String::new();
    let mut look = Look::default();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        match c {
            '`' => {
                let run = run_len(&chars, i, '`');
                match find_run(&chars, i + run, '`', run) {
                    Some(j) => {
                        flush(&mut out, &mut buf, look);
                        let inner: String = chars[i + run..j].iter().collect();
                        out.push(Span {
                            text: inner.trim().to_string(),
                            look: look.or(Look { code: true, ..Look::default() }),
                        });
                        i = j + run;
                    }
                    None => {
                        buf.extend(&chars[i..i + run]);
                        i += run;
                    }
                }
            }
            '$' if chars.get(i + 1).is_some_and(|n| !n.is_whitespace() && *n != '$') => {
                // Pandoc's rule: the closing `$` follows a non-blank and is not followed
                // by a digit, so `$5 and $6` stays text (review R9-4)
                let close = (i + 2..chars.len()).find(|&j| {
                    chars[j] == '$'
                        && !chars[j - 1].is_whitespace()
                        && !chars.get(j + 1).is_some_and(|n| n.is_ascii_digit())
                });
                match close {
                    Some(j) => {
                        flush(&mut out, &mut buf, look);
                        out.push(Span {
                            text: chars[i + 1..j].iter().collect(),
                            look: look.or(Look { math: true, ..Look::default() }),
                        });
                        i = j + 1;
                    }
                    None => {
                        buf.push(c);
                        i += 1;
                    }
                }
            }
            '*' if chars.get(i + 1) == Some(&'*') => {
                // 只有后面还有闭合的 ** 才当粗体开头,否则是字面的星号
                if look.bold || contains(&chars[i + 2..], &['*', '*']) {
                    flush(&mut out, &mut buf, look);
                    look.bold = !look.bold;
                } else {
                    buf.push_str("**");
                }
                i += 2;
            }
            '*' => {
                let opens = !look.italic
                    && chars.get(i + 1).is_some_and(|n| !n.is_whitespace())
                    && contains(&chars[i + 1..], &['*']);
                let closes = look.italic && i > 0 && !chars[i - 1].is_whitespace();
                if opens || closes {
                    flush(&mut out, &mut buf, look);
                    look.italic = !look.italic;
                } else {
                    buf.push(c);
                }
                i += 1;
            }
            '[' => match link_at(&chars, i) {
                Some((label, url, end)) => {
                    flush(&mut out, &mut buf, look);
                    let base = look.or(Look { link: true, ..Look::default() });
                    for s in inline(&label) {
                        out.push(Span { text: s.text, look: base.or(s.look) });
                    }
                    // A link to another manual page or an `#anchor` means nothing in a
                    // terminal and widened tables past the screen: its text alone is printed
                    // (review 2026-11-13 C5-10). Any other target (https, mailto) is kept.
                    // Same rule as `ferro-cli/src/doc.rs::drop_relative_urls`
                    let relative = url.starts_with('#') || url.ends_with(".md") || url.contains(".md#");
                    if !relative {
                        out.push(Span { text: format!(" ({url})"), look: Look { dim: true, ..Look::default() } });
                    }
                    i = end;
                }
                None => {
                    buf.push(c);
                    i += 1;
                }
            },
            '\\' if chars.get(i + 1).is_some_and(|n| n.is_ascii_punctuation()) => {
                buf.push(chars[i + 1]);
                i += 2;
            }
            _ => {
                buf.push(c);
                i += 1;
            }
        }
    }
    flush(&mut out, &mut buf, look);
    out
}

fn flush(out: &mut Vec<Span>, buf: &mut String, look: Look) {
    if !buf.is_empty() {
        out.push(Span { text: std::mem::take(buf), look });
    }
}

fn run_len(chars: &[char], from: usize, c: char) -> usize {
    chars[from..].iter().take_while(|&&x| x == c).count()
}

/// Start of the next run of exactly `len` copies of `c` at or after `from`.
fn find_run(chars: &[char], from: usize, c: char, len: usize) -> Option<usize> {
    let mut j = from;
    while j < chars.len() {
        if chars[j] == c {
            let n = run_len(chars, j, c);
            if n == len {
                return Some(j);
            }
            j += n;
        } else {
            j += 1;
        }
    }
    None
}

/// Whether `needle` occurs in `hay` outside code spans: a closing mark inside code
/// is opaque, so it cannot close anything (review R9-7).
fn contains(hay: &[char], needle: &[char]) -> bool {
    let mut j = 0;
    while j < hay.len() {
        if hay[j] == '`' {
            let run = run_len(hay, j, '`');
            j = find_run(hay, j + run, '`', run).map_or(j + run, |k| k + run);
        } else if needle == ['*'] && hay[j..].starts_with(&['*', '*']) {
            // A lone `*` is not closed by half of a `**`: `2*x with **bold**` used to run
            // italic from `x` to the end of the line (review 2026-10-30 A4-L2)
            j += 2;
        } else if hay[j..].starts_with(needle) {
            return true;
        } else {
            j += 1;
        }
    }
    false
}

/// `[label](url)` starting at `i` → label, url, and the index just past it.
fn link_at(chars: &[char], i: usize) -> Option<(String, String, usize)> {
    let mut depth = 0;
    let mut close = None;
    for (k, &c) in chars.iter().enumerate().skip(i) {
        match c {
            '[' => depth += 1,
            ']' => {
                depth -= 1;
                if depth == 0 {
                    close = Some(k);
                    break;
                }
            }
            _ => {}
        }
    }
    let close = close?;
    if chars.get(close + 1) != Some(&'(') {
        return None;
    }
    let end = close + 2 + chars[close + 2..].iter().position(|&c| c == ')')?;
    Some((
        chars[i + 1..close].iter().collect(),
        chars[close + 2..end].iter().collect(),
        end + 1,
    ))
}

// ─── 着色与折行 ─────────────────────────────────────────────────────────

/// The visible text of a span, with the delimiters a plain terminal needs to
/// tell code apart from prose.
fn shown(s: &Span, style: Style) -> String {
    if s.look.math && !s.look.rendered {
        // 希腊字母与上下标在 ASCII 终端上会变成问号,那里宁可保留 TeX 原文
        if style.unicode { latex(&s.text) } else { format!("${}$", s.text) }
    } else if s.look.code && !style.ansi {
        format!("`{}`", s.text)
    } else {
        s.text.clone()
    }
}

fn paint(s: &Span, style: Style) -> String {
    let text = shown(s, style);
    if !style.ansi {
        return text;
    }
    let l = s.look;
    let codes: Vec<&str> = [
        (l.bold, "1"),
        (l.dim, "2"),
        (l.italic, "3"),
        (l.link, "4"),
        (l.code, "36"),
    ]
    .iter()
    .filter(|(on, _)| *on)
    .map(|(_, c)| *c)
    .collect();
    if codes.is_empty() {
        text
    } else {
        format!("\x1b[{}m{text}\x1b[0m", codes.join(";"))
    }
}

/// Math spans converted once, up front: measuring, wrapping and painting each ask for
/// the shown text, which used to run the LaTeX conversion 3-6 times (review R9-10).
fn prerender(spans: &[Span], style: Style) -> Vec<Span> {
    spans.iter().map(|s| {
        if s.look.math && !s.look.rendered {
            Span { text: shown(s, style), look: Look { rendered: true, ..s.look } }
        } else {
            s.clone()
        }
    }).collect()
}

fn visible_len(spans: &[Span], style: Style) -> usize {
    spans.iter().map(|s| screen_len(&shown(s, style))).sum()
}

/// Greedy word wrap of inline spans to `width` visible columns.
///
/// A word is everything between two whitespaces, across span boundaries —
/// ``` `x`, ``` keeps its comma. Code and math stay whole when they fit on a
/// line; one longer than the line breaks at its own spaces, and a single word
/// longer than the line overflows rather than being cut.
fn wrap(spans: &[Span], width: usize, style: Style) -> Vec<String> {
    let spans = &prerender(spans, style);
    let mut words: Vec<Vec<Span>> = Vec::new();
    // Whether the last word can still be glued onto (no whitespace met since)
    let mut open = false;
    let glue = |words: &mut Vec<Vec<Span>>, open: bool, s: Span| {
        if !open {
            words.push(Vec::new());
        }
        words.last_mut().expect("a word is open or was just started").push(s);
    };
    for s in spans {
        let opaque = s.look.code || s.look.math;
        if opaque && screen_len(&shown(s, style)) <= width {
            glue(&mut words, open, s.clone());
            open = true;
            continue;
        }
        // 比整行还长的代码要在内部空格处断开。朴素样式下定界符先并进文本,
        // 否则每个碎片各带一对反引号,读起来像一串独立的代码
        let owned;
        let s = if opaque && (s.look.math || !style.ansi) {
            owned = Span { text: shown(s, style), look: Look { code: false, math: false, ..s.look } };
            &owned
        } else {
            s
        };
        let mut buf = String::new();
        for c in s.text.chars() {
            if c.is_whitespace() {
                if !buf.is_empty() {
                    glue(&mut words, open, Span { text: std::mem::take(&mut buf), look: s.look });
                }
                open = false;
            } else {
                buf.push(c);
            }
        }
        if !buf.is_empty() {
            glue(&mut words, open, Span { text: buf, look: s.look });
            open = true;
        }
    }

    let mut lines = Vec::new();
    let mut line = String::new();
    let mut used = 0;
    for w in &words {
        let n = visible_len(w, style);
        if used > 0 && used + 1 + n > width {
            lines.push(std::mem::take(&mut line));
            used = 0;
        }
        if used > 0 {
            line.push(' ');
            used += 1;
        }
        for s in w {
            line.push_str(&paint(s, style));
        }
        used += n;
    }
    if used > 0 || lines.is_empty() {
        lines.push(line);
    }
    lines
}

// ─── 各类块 ─────────────────────────────────────────────────────────────

fn rule(c: char, width: usize) -> String {
    std::iter::repeat_n(c, width).collect()
}

fn render_heading(level: usize, text: &str, width: usize, style: Style) -> String {
    let bold: Vec<Span> = inline(text)
        .into_iter()
        .map(|s| Span { text: s.text, look: s.look.or(Look { bold: true, ..Look::default() }) })
        .collect();
    // Without bold, headings below level 2 keep their `#` marks to stand out from the text
    let marked = level > 2 && !style.ansi;
    let pad = if marked { level + 1 } else { 0 };
    let lines = wrap(&bold, width.saturating_sub(pad).max(20), style);
    // The underline spans the longest wrapped line, not the unwrapped text.
    let n = lines.iter().map(|l| screen_len(l)).max().unwrap_or(0);
    let mut out = lines
        .iter()
        .enumerate()
        .map(|(k, l)| match (marked, k) {
            (false, _) => l.clone(),
            (true, 0) => format!("{} {l}", "#".repeat(level)),
            (true, _) => format!("{}{l}", " ".repeat(pad)),
        })
        .collect::<Vec<_>>()
        .join("\n");
    match level {
        1 => write!(out, "\n{}", rule(if style.unicode { '═' } else { '=' }, n)).expect("writing to a String cannot fail"),
        2 => write!(out, "\n{}", rule(if style.unicode { '─' } else { '-' }, n)).expect("writing to a String cannot fail"),
        _ => {}
    }
    out
}

fn render_para(indent: usize, text: &str, width: usize, style: Style) -> String {
    let pad = " ".repeat(indent);
    wrap(&inline(text), width.saturating_sub(indent).max(20), style)
        .iter()
        .map(|l| format!("{pad}{l}"))
        .collect::<Vec<_>>()
        .join("\n")
}

fn render_code(indent: usize, lines: &[&str]) -> String {
    let pad = " ".repeat(indent + 4);
    lines
        .iter()
        .map(|l| if l.is_empty() { String::new() } else { format!("{pad}{l}") })
        .collect::<Vec<_>>()
        .join("\n")
}

/// A `$$` block as one converted line, indented like code and broken at its
/// spaces when wider than the page. Environments (`pmatrix`, `cases`) have no
/// one-line form and stay as written, as does everything on an ASCII terminal.
fn render_math(lines: &[&str], width: usize, style: Style) -> String {
    let joined = lines.iter().map(|l| l.trim()).collect::<Vec<_>>().join(" ");
    let body = joined.trim_prefix("$$").trim_suffix("$$").trim();
    if !style.unicode || body.contains("\\begin") {
        return lines.join("\n");
    }
    let indent = lines[0].len() - lines[0].trim_start().len() + 4;
    let pad = " ".repeat(indent);
    let span = Span { text: body.to_string(), look: Look { math: true, ..Look::default() } };
    wrap(&[span], width.saturating_sub(indent).max(20), style)
        .iter()
        .map(|l| format!("{pad}{l}"))
        .collect::<Vec<_>>()
        .join("\n")
}

fn render_quote(lines: &[&str], width: usize, style: Style) -> String {
    let bar = if style.unicode { "│" } else { "|" };
    let mut out: Vec<String> = Vec::new();
    for (k, para) in lines.split(|l| l.trim().is_empty()).enumerate() {
        if k > 0 {
            out.push(bar.to_string());
        }
        let text = para.iter().map(|l| l.trim()).collect::<Vec<_>>().join(" ");
        for l in wrap(&inline(&text), width - 2, style) {
            out.push(format!("{bar} {l}"));
        }
    }
    out.join("\n")
}

fn render_list(items: &[Item], width: usize, style: Style) -> String {
    let mut out: Vec<String> = Vec::new();
    for item in items {
        let bullet = if item.marker.ends_with('.') || !style.unicode {
            item.marker.as_str()
        } else {
            "•"
        };
        let head = format!("{}{bullet} ", " ".repeat(item.indent));
        let hang = " ".repeat(head.chars().count());
        let body = wrap(&inline(&item.text), width.saturating_sub(hang.len()).max(20), style);
        for (k, l) in body.iter().enumerate() {
            out.push(format!("{}{l}", if k == 0 { &head } else { &hang }));
        }
    }
    out.join("\n")
}

/// How a column's cells sit inside it, from the `|:-:|` row.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Align {
    Left,
    Center,
    Right,
}

/// Splits one table row at the `|` that are not escaped as `\|`.
fn cells(row: &str) -> Vec<&str> {
    let row = row.trim();
    let row = row.trim_prefix('|');
    let row = row.strip_suffix('|').filter(|r| !r.ends_with('\\')).unwrap_or(row);
    let mut out = Vec::new();
    let mut start = 0;
    let bytes = row.as_bytes();
    for (k, &b) in bytes.iter().enumerate() {
        if b == b'|' && (k == 0 || bytes[k - 1] != b'\\') {
            out.push(row[start..k].trim());
            start = k + 1;
        }
    }
    out.push(row[start..].trim());
    out
}

fn align_row(row: &str) -> Option<Vec<Align>> {
    let cs = cells(row);
    cs.iter()
        .all(|c| !c.is_empty() && c.chars().all(|ch| matches!(ch, '-' | ':')) && c.contains('-'))
        .then(|| {
            cs.iter()
                .map(|c| match (c.starts_with(':'), c.ends_with(':')) {
                    (true, true) => Align::Center,
                    (false, true) => Align::Right,
                    _ => Align::Left,
                })
                .collect()
        })
}

/// Columns a painted string takes on screen: escape codes take none, and
/// neither do the combining accents of `\hat` / `\bar` / `\overrightarrow`.
fn screen_len(s: &str) -> usize {
    let mut n = 0;
    let mut chars = s.chars();
    while let Some(c) = chars.next() {
        if c == '\x1b' {
            chars.by_ref().find(|&d| d == 'm');
        } else if !matches!(c, '\u{300}'..='\u{36f}' | '\u{20d0}'..='\u{20ff}') {
            n += 1;
        }
    }
    n
}

/// A table drawn with full borders, cells word-wrapped to fit `width`.
///
/// Columns start at their natural width; while the table is too wide the
/// widest column gives up a column at a time, never below its longest word.
/// A table that still does not fit overflows — cutting a flag name in two
/// would be worse than a scroll.
fn render_table(lines: &[&str], width: usize, style: Style) -> String {
    // 第二行是对齐行才算表格;不是的话(手册里没有这种写法)原样输出而不是猜
    let Some(aligns) = lines.get(1).and_then(|r| align_row(r)) else {
        return lines.join("\n");
    };
    let bold = Look { bold: true, ..Look::default() };
    let rows: Vec<Vec<Vec<Span>>> = lines
        .iter()
        .enumerate()
        .filter(|(k, _)| *k != 1)
        .map(|(k, row)| {
            cells(row)
                .iter()
                .map(|c| {
                    // converted once here: the column widths measure each cell twice
                    // and the final wrap a third time. `\|` is a bar even inside a code
                    // span, as in GFM: `cells` has split at the real ones, so none is left
                    // to mistake (review 2026-10-30 A4-M-1)
                    let spans = prerender(&inline(&c.replace("\\|", "|")), style);
                    if k > 0 {
                        return spans;
                    }
                    spans.into_iter().map(|s| Span { look: s.look.or(bold), ..s }).collect()
                })
                .collect()
        })
        .collect();
    let ncols = rows.iter().map(Vec::len).max().unwrap_or(0).max(aligns.len());

    let longest_word = |spans: &[Span]| {
        wrap(spans, 1, style).iter().map(|l| screen_len(l)).max().unwrap_or(0)
    };
    let mut natural = vec![1; ncols];
    let mut floor = vec![1; ncols];
    for row in &rows {
        for (j, cell) in row.iter().enumerate() {
            natural[j] = natural[j].max(visible_len(cell, style));
            floor[j] = floor[j].max(longest_word(cell));
        }
    }
    let avail = width.saturating_sub(3 * ncols + 1);
    // The floor splits code at its spaces, but a span that fits whole is glued to the
    // punctuation after it (`` `a b`, ``): a wrapped line can come out wider than its column.
    // Such a column's floor rises to that line and the shrinking starts over, so the other
    // columns give up the room and the borders meet the rows (review 2026-12-10 F1-G3).
    // Floors only rise, never past the natural width, so this ends
    let (widths, wrapped) = loop {
        let mut widths = natural.clone();
        while widths.iter().sum::<usize>() > avail {
            // 最宽且还能让的那一列让出一格
            let Some(j) = (0..ncols).filter(|&j| widths[j] > floor[j]).max_by_key(|&j| widths[j]) else {
                break;
            };
            widths[j] -= 1;
        }
        let wrapped: Vec<Vec<Vec<String>>> = rows
            .iter()
            .map(|row| (0..ncols).map(|j| row.get(j).map_or_default(|c| wrap(c, widths[j], style))).collect())
            .collect();
        let mut overflowed = false;
        for row in &wrapped {
            for (j, cell) in row.iter().enumerate() {
                let widest = cell.iter().map(|l| screen_len(l)).max().unwrap_or(0);
                if widest > widths[j] {
                    floor[j] = widest;
                    overflowed = true;
                }
            }
        }
        if !overflowed {
            break (widths, wrapped);
        }
    };

    let (h, v, corners) = if style.unicode {
        ('─', '│', [['┌', '┬', '┐'], ['├', '┼', '┤'], ['└', '┴', '┘']])
    } else {
        ('-', '|', [['+'; 3]; 3])
    };
    let border = |[l, m, r]: [char; 3]| {
        let mut s = String::from(l);
        for (j, w) in widths.iter().enumerate() {
            s.extend(std::iter::repeat_n(h, w + 2));
            s.push(if j + 1 == ncols { r } else { m });
        }
        s
    };
    // 有单元格折了行,行与行之间就要画线,否则分不清哪几行属于同一条记录
    let ruled = wrapped.iter().any(|row| row.iter().any(|c| c.len() > 1));

    let mut out = vec![border(corners[0])];
    for (k, row) in wrapped.iter().enumerate() {
        if k == 1 || (k > 1 && ruled) {
            out.push(border(corners[1]));
        }
        let height = row.iter().map(Vec::len).max().unwrap_or(1).max(1);
        for i in 0..height {
            let mut line = String::from(v);
            for (j, cell) in row.iter().enumerate() {
                let text = cell.get(i).map_or("", String::as_str);
                let gap = widths[j].saturating_sub(screen_len(text));
                let (l, r) = match aligns.get(j).copied().unwrap_or(Align::Left) {
                    Align::Left => (0, gap),
                    Align::Right => (gap, 0),
                    Align::Center => (gap / 2, gap - gap / 2),
                };
                write!(line, " {}{text}{} {v}", " ".repeat(l), " ".repeat(r)).expect("writing to a String cannot fail");
            }
            out.push(line);
        }
    }
    out.push(border(corners[2]));
    out.join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    const PLAIN: Style = Style { ansi: false, unicode: false };
    const RICH: Style = Style { ansi: true, unicode: true };

    fn look(f: impl FnOnce(&mut Look)) -> Look {
        let mut l = Look::default();
        f(&mut l);
        l
    }

    #[test]
    fn inline_marks_and_their_boundaries() {
        let s = inline("a **b** `c` *d*");
        let texts: Vec<&str> = s.iter().map(|s| s.text.as_str()).collect();
        assert_eq!(texts, ["a ", "b", " ", "c", " ", "d"]);
        assert!(s[1].look.bold);
        assert!(s[3].look.code);
        assert!(s[5].look.italic);
    }

    #[test]
    fn code_is_opaque() {
        // 代码里的 ** 与 $ 不是标记
        let s = inline("`**x** $y$`");
        assert_eq!(s, [Span { text: "**x** $y$".into(), look: look(|l| l.code = true) }]);
    }

    #[test]
    fn double_backtick_code_may_contain_a_backtick() {
        let s = inline("``a`b``");
        assert_eq!(s[0].text, "a`b");
        assert!(s[0].look.code);
    }

    #[test]
    fn bold_can_contain_code() {
        let s = inline("**see `x`**");
        assert!(s[0].look.bold && !s[0].look.code);
        assert!(s[1].look.bold && s[1].look.code, "粗体里的代码应同时带两种标记");
    }

    #[test]
    fn link_text_is_parsed_and_an_absolute_url_kept() {
        let s = inline("[a **b**](https://x.org)");
        assert_eq!(s[0].text, "a ");
        assert!(s[0].look.link);
        assert!(s[1].look.link && s[1].look.bold);
        assert_eq!(s[2].text, " (https://x.org)");
        assert!(s[2].look.dim);
    }

    /// A relative link prints its text only (review 2026-11-13 C5-10)
    #[test]
    fn a_relative_link_prints_no_url() {
        for url in ["x.md", "../cli-reference.md#ferro-bader", "#anchor"] {
            let s = inline(&format!("[a]({url}) b"));
            let text: String = s.iter().map(|s| s.text.as_str()).collect();
            assert_eq!(text, "a b", "{url}");
        }
        // Other targets keep their url, mailto included
        let s = inline("[a](mailto:x@y.org) b");
        let text: String = s.iter().map(|s| s.text.as_str()).collect();
        assert_eq!(text, "a (mailto:x@y.org) b");
    }

    #[test]
    fn colour_follows_no_color_and_term() {
        let s = |v: &str| Some(std::ffi::OsString::from(v));
        assert!(ansi_allowed(None, s("xterm-256color")));
        assert!(ansi_allowed(s(""), s("xterm")), "an empty NO_COLOR does not count");
        assert!(!ansi_allowed(s("1"), s("xterm")));
        assert!(!ansi_allowed(None, s("dumb")));
        assert!(ansi_allowed(None, None));
    }

    #[test]
    fn unmatched_marks_stay_literal() {
        let text: String = inline("a ** b * c ` d [e] f").iter().map(|s| s.text.as_str()).collect();
        assert_eq!(text, "a ** b * c ` d [e] f");
        // review R9-7: the only closing mark sits in code, so these open nothing
        let s = inline("a ** b `x**y` c");
        assert!(s.iter().all(|s| !s.look.bold), "{s:?}");
        assert!(s.iter().any(|s| s.look.code && s.text == "x**y"), "{s:?}");
        let s = inline("a * b `*p` c");
        assert!(s.iter().all(|s| !s.look.italic), "{s:?}");
        // review 2026-10-30 A4-L2: a lone star does not pair with half of a later `**`
        let s = inline("2*x with **bold** here.");
        assert!(s.iter().all(|s| !s.look.italic), "{s:?}");
        assert!(s.iter().any(|s| s.look.bold && s.text == "bold"), "{s:?}");
    }

    #[test]
    fn math_is_opaque_and_needs_a_closing_dollar() {
        let s = inline("$a_b * c$ and $ 5");
        assert_eq!(s[0].text, "a_b * c");
        assert!(s[0].look.math);
        assert_eq!(s[1].text, " and $ 5");
        // review R9-4: Pandoc's closing rule, so prices stay text
        let s = inline("costs $5 and $6 each");
        assert!(s.len() == 1 && !s[0].look.math && s[0].text == "costs $5 and $6 each", "{s:?}");
        let s = inline("$x$1 then $y$");
        assert!(s[0].look.math && s[0].text == "x$1 then $y", "a `$` before a digit does not close: {s:?}");
    }

    #[test]
    fn escapes_drop_the_backslash() {
        let s = inline(r"a \| b \* c");
        assert_eq!(s[0].text, "a | b * c");
    }

    #[test]
    fn wrap_respects_width_and_keeps_punctuation_on_its_word() {
        let lines = wrap(&inline("aaa `bb`, cc dd"), 8, PLAIN);
        assert_eq!(lines, ["aaa", "`bb`, cc", "dd"]);
    }

    #[test]
    fn code_that_fits_stays_whole() {
        let lines = wrap(&inline("x `a b` y"), 5, PLAIN);
        assert_eq!(lines, ["x", "`a b`", "y"]);
    }

    #[test]
    fn code_longer_than_the_line_breaks_at_its_spaces() {
        // 朴素样式:反引号只在首尾各一个
        let lines = wrap(&inline("x `a very long code span` y"), 10, PLAIN);
        assert_eq!(lines, ["x `a very", "long code", "span` y"]);
        // 着色样式:每个碎片都仍是代码
        let rich = wrap(&inline("`aaaa bbbb cccc`"), 9, RICH);
        assert_eq!(rich.len(), 2);
        assert!(rich.iter().all(|l| l.starts_with("\x1b[36m")), "{rich:?}");
    }

    #[test]
    fn wrap_counts_visible_columns_not_escape_codes() {
        // ANSI 下粗体多出的转义码不占列宽,不该提前折行
        let lines = wrap(&inline("**aaaa** bbbb"), 9, RICH);
        assert_eq!(lines.len(), 1);
    }

    #[test]
    fn blocks_are_told_apart_by_how_lines_start() {
        let md = "# T\n\npara\nline\n\n- a\n  cont\n- b\n\n> q\n\n| x |\n|---|\n\n---\n\n```rust\nfn\n```\n";
        let b = split_blocks(md);
        assert_eq!(b[0], Block::Heading { level: 1, text: "T" });
        assert_eq!(b[1], Block::Para { indent: 0, text: "para line".into() });
        let Block::List(items) = &b[2] else { panic!("应为列表: {:?}", b[2]) };
        assert_eq!(items[0].text, "a cont");
        assert_eq!(items[1].marker, "-");
        assert_eq!(b[3], Block::Quote(vec!["q"]));
        assert_eq!(b[4], Block::Table(vec!["| x |", "|---|"]));
        assert_eq!(b[5], Block::Rule);
        assert_eq!(b[6], Block::Code { indent: 0, lines: vec!["fn"] });
    }

    #[test]
    fn a_fence_inside_a_list_item_keeps_its_indent() {
        let md = "- item\n\n  ```\n  x\n    y\n  ```\n\n  after\n";
        let b = split_blocks(md);
        assert_eq!(b[1], Block::Code { indent: 2, lines: vec!["x", "  y"] });
        assert_eq!(b[2], Block::Para { indent: 2, text: "after".into() });
    }

    /// A code line opening with a multi-byte blank keeps it, instead of panicking on a
    /// cut inside the character (review 2026-11-13 C5-9)
    #[test]
    fn a_multibyte_blank_in_an_indented_fence_is_content() {
        let md = "- item\n\n  ```\n\u{3000}x\n  ```\n";
        let b = split_blocks(md);
        assert_eq!(b[1], Block::Code { indent: 2, lines: vec!["\u{3000}x"] });
    }

    #[test]
    fn block_math_keeps_its_lines() {
        let md = "$$a$$\n\n$$\nb \\\\\n$$\n";
        let b = split_blocks(md);
        assert_eq!(b[0], Block::Math(vec!["$$a$$"]));
        assert_eq!(b[1], Block::Math(vec!["$$", "b \\\\", "$$"]));
        // review R9-3: an opening `$$` with trailing blanks used to be a one-line block
        let b = split_blocks("$$  \nc\n$$\n\nafter\n");
        assert_eq!(b[0], Block::Math(vec!["$$  ", "c", "$$"]));
        assert_eq!(b[1], Block::Para { indent: 0, text: "after".into() });
    }

    #[test]
    fn block_math_is_converted_and_indented() {
        let out = render("$$D = \\lim_{t \\to \\infty} \\frac{\\text{MSD}(t)}{6t}$$\n", 80, RICH);
        assert_eq!(out, "    D = lim_{t → ∞} (MSD(t))/(6t)\n");
        // 跨行的块合成一行
        let out = render("$$\nx = \\alpha\n+ 1\n$$\n", 80, RICH);
        assert_eq!(out, "    x = α + 1\n");
    }

    #[test]
    fn block_math_wider_than_the_page_breaks_at_spaces() {
        let out = render("$$a + b + c + d + e + f + g + h + i + j + k + l$$\n", 24, RICH);
        assert!(out.lines().count() > 1, "{out}");
        for l in out.lines() {
            assert!(l.starts_with("    ") && screen_len(l) <= 24, "折行后应保持缩进且不超宽: {l:?}");
        }
    }

    #[test]
    fn environments_and_ascii_terminals_keep_block_math_as_written() {
        let md = "$$\\mathbf{M} = \\begin{pmatrix} a \\\\ b \\end{pmatrix}$$\n";
        assert_eq!(render(md, 80, RICH), md);
        assert_eq!(render("$$\\alpha$$\n", 80, PLAIN), "$$\\alpha$$\n");
    }

    #[test]
    fn numbered_items_keep_their_numbers() {
        let out = render("1. one\n2. two\n", 80, RICH);
        assert!(out.starts_with("1. one\n2. two"));
    }

    #[test]
    fn table_cells_split_at_unescaped_bars_only() {
        assert_eq!(cells(r"| a \| b | `c` |"), [r"a \| b", "`c`"]);
        assert_eq!(cells("|  | x |"), ["", "x"]);
    }

    #[test]
    fn table_is_boxed_and_aligned() {
        let out = render("| k | v |\n|---|:-:|\n| `a` | 1 |\n| bb | 22 |\n", 80, PLAIN);
        let want = "\
+-----+----+
| k   | v  |
+-----+----+
| `a` | 1  |
| bb  | 22 |
+-----+----+
";
        assert_eq!(out, want);
    }

    #[test]
    fn escaped_bar_renders_as_a_bar() {
        let out = render("| x |\n|---|\n| ENERGY\\| Total |\n", 80, PLAIN);
        assert!(out.contains("| ENERGY| Total |"), "{out}");
        // Inside a code span too: `int \| None` is `int | None`
        let out = render("| x |\n|---|\n| `int \\| None` |\n", 80, PLAIN);
        assert!(out.contains("| `int | None` |"), "{out}");
    }

    #[test]
    fn a_narrow_terminal_wraps_the_widest_column() {
        let md = "| flag | meaning |\n|---|---|\n| `-o` | one two three four five six |\n| `-s` | x |\n";
        let out = render(md, 24, PLAIN);
        for l in out.lines() {
            assert!(l.len() <= 24, "超出终端宽度: {l:?}\n{out}");
        }
        // 折了行就要有行间分隔线
        assert_eq!(out.lines().filter(|l| l.starts_with('+')).count(), 4, "{out}");
    }

    /// Review 2026-12-10 F1-G3: punctuation glued to a code span that fits whole is part
    /// of one word; the column floor measured the span split at its spaces, so the row
    /// came out wider than the border
    #[test]
    fn a_code_span_with_glued_punctuation_keeps_the_borders_aligned() {
        let md = "| a | b |\n|---|---|\n| `a b c`, x | one two three four five six seven |\n";
        for style in [PLAIN, RICH] {
            for width in 20..40 {
                let out = render(md, width, style);
                let lens: Vec<usize> = out.lines().map(screen_len).collect();
                assert!(lens.iter().all(|&n| n == lens[0]), "width {width}: {lens:?}\n{out}");
                // The glued word is 9 wide (`a b c`, in PLAIN): from 21 columns up (9, "three"
                // 5, 7 of borders) the table fits, the other column giving up the room
                assert!(width < 21 || lens[0] <= width, "width {width}: {lens:?}\n{out}");
            }
        }
    }

    #[test]
    fn a_word_longer_than_the_room_overflows_instead_of_being_cut() {
        let out = render("| a |\n|---|\n| `--a-very-long-flag` |\n", 10, PLAIN);
        assert!(out.contains("`--a-very-long-flag`"), "{out}");
    }

    #[test]
    fn rich_table_aligns_on_screen_columns_not_bytes() {
        // 粗体表头的转义码与 Å 的多字节都不该挤歪边框
        let out = render("| Å | b |\n|---|---|\n| xx | y |\n", 80, RICH);
        let widths: Vec<usize> = out.lines().map(screen_len).collect();
        assert!(widths.array_windows().all(|[a, b]| a == b), "{out}");
    }

    #[test]
    fn combining_accents_take_no_column() {
        assert_eq!(screen_len(&latex(r"\hat{u} \bar\theta")), 3);
    }

    #[test]
    fn math_is_converted_only_where_unicode_is_trusted() {
        assert_eq!(render("a $\\alpha_1$ b\n", 80, RICH), "a α₁ b\n");
        assert_eq!(render("a $\\alpha_1$ b\n", 80, PLAIN), "a $\\alpha_1$ b\n");
    }

    #[test]
    fn plain_style_is_pure_ascii() {
        let out = render("# T\n\n- **a** `b` $\\alpha$\n\n> q\n\n| a |\n|---|\n| b |\n\n---\n", 80, PLAIN);
        assert!(out.is_ascii(), "Windows 路径不能出现非 ASCII 字符:\n{out}");
        assert!(!out.contains('\x1b'));
    }

    #[test]
    fn a_long_heading_wraps_and_its_underline_follows() {
        let long = "word ".repeat(10);
        assert_eq!(
            render(&format!("## {long}\n"), 20, PLAIN),
            "word word word word\nword word word word\nword word\n-------------------\n"
        );
        assert_eq!(
            render(&format!("### {long}\n"), 24, PLAIN),
            "### word word word word\n    word word word word\n    word word\n"
        );
    }
}
