//! A one-line progress bar on stdout, redrawn in place.
//!
//! The caller says whether to draw it, and should say so only when stdout is a
//! terminal: in a redirected file or a batch-job log the `\r` redraws pile up as one
//! long line of noise. A failed write is ignored, since the bar is a view of the run,
//! never its result.

use std::io::Write as _;

/// Cells of the bar itself, between the brackets.
const WIDTH: usize = 30;

pub struct Progress {
    label: String,
    unit: String,
    total: usize,
    done: usize,
    shown: bool,
}

impl Progress {
    /// Draws `label [------] 0/total unit` at once if `shown`; otherwise draws nothing ever.
    pub fn new(label: &str, total: usize, unit: &str, shown: bool) -> Self {
        let p = Progress {
            label: label.to_string(),
            unit: unit.to_string(),
            total,
            done: 0,
            shown,
        };
        p.draw();
        p
    }

    /// Counts `n` more items done and redraws.
    pub fn advance(&mut self, n: usize) {
        self.done = (self.done + n).min(self.total);
        self.draw();
    }

    /// Leaves the last state on screen and moves to the next line.
    pub fn finish(self) {
        if self.shown {
            let _ = writeln!(std::io::stdout());
        }
    }

    fn draw(&self) {
        if !self.shown {
            return;
        }
        let mut out = std::io::stdout();
        // Asked on every redraw, so a resized pane is followed
        let cols = crate::terminal_width();
        let _ = write!(out, "\r{}", line(&self.label, self.done, self.total, &self.unit, cols));
        let _ = out.flush();
    }
}

/// `label [#####-----] done/total unit`; an empty total draws a full bar.
///
/// Kept within `cols - 1` columns: `\r` goes back only to the start of the last row, so a
/// wrapped line would pile up instead of being redrawn in place. The bar shrinks first,
/// down to nothing, then the text is cut.
fn line(label: &str, done: usize, total: usize, unit: &str, cols: usize) -> String {
    let text = format!("{done}/{total} {unit}");
    // " [" and "] " around the bar, and the last column left free
    let width = cols.saturating_sub(label.len() + text.len() + 5).min(WIDTH);
    let filled = (width * done).checked_div(total).unwrap_or(width);
    let full = format!("{label} [{}{}] {text}", "#".repeat(filled), "-".repeat(width - filled));
    full.chars().take(cols.saturating_sub(1)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_bar_fills_in_proportion_and_keeps_its_width() {
        let empty = line("collect", 0, 4, "files", 80);
        assert_eq!(empty, format!("collect [{}] 0/4 files", "-".repeat(WIDTH)));
        let half = line("collect", 2, 4, "files", 80);
        assert_eq!(half, format!("collect [{}{}] 2/4 files", "#".repeat(15), "-".repeat(15)));
        assert_eq!(line("x", 4, 4, "files", 80), format!("x [{}] 4/4 files", "#".repeat(WIDTH)));
        assert_eq!(line("x", 0, 0, "files", 80), format!("x [{}] 0/0 files", "#".repeat(WIDTH)));
    }

    /// A narrow pane: the bar shrinks so the line never reaches the last column, and below
    /// room for an empty bar the text is cut.
    #[test]
    fn the_line_never_wraps() {
        let narrow = line("collect", 1234, 1234, "files", 40);
        assert_eq!(narrow, format!("collect [{}] 1234/1234 files", "#".repeat(13)));
        assert_eq!(narrow.len(), 39);
        assert_eq!(line("collect", 1, 2, "files", 30), "collect [####-----] 1/2 files");
        assert_eq!(line("collect", 1, 2, "files", 21), "collect [] 1/2 files");
        assert_eq!(line("collect", 1, 2, "files", 10), "collect [");
    }
}
