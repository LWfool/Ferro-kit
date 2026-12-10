"""ferro-py 命令行：帮助页与 argparse 一致（同 ferro-cli 的 help_sync），以及各命令的行为。"""

import re
import shutil
from pathlib import Path

import pytest

import ferro
from ferro import cli, jobs
from ferro.jobs.base import Generator, InputSet


def help_options(text):
    """帮助页 Parameters 段里列出的全部选项名。"""
    section = text.split("Parameters:\n", 1)[1].split("\n\n", 1)[0]
    options = set()
    for line in section.splitlines():
        first_column = re.split(r"\s{2,}", line.strip())[0]   # "-o, --output PATH"
        options.update(re.findall(r"(?<![\w-])--?\w[\w-]*", first_column))
    return options


def parser_options(parser):
    return {s for action in parser._actions for s in action.option_strings}


# 每个子命令：(argparse 构造函数, 帮助页)
PAGES = [(cli.config_parser, cli.CONFIG_INIT_HELP), (cli.job_parser, cli.JOB_HELP),
         (cli.job_template_parser, cli.JOB_TEMPLATE_HELP), (cli.conv_parser, cli.CONV_HELP),
         (cli.conv_analyze_parser, cli.CONV_ANALYZE_HELP), (cli.doc_parser, cli.DOC_HELP)] + \
        [(lambda figure=figure: cli.plot_parser(figure), text) for figure, text in cli.PLOT_HELPS.items()]


@pytest.mark.parametrize("make_parser, text", PAGES)
def test_help_pages_match_parsers(make_parser, text):
    sections = [line for line in text.splitlines() if line and not line.startswith(" ")]
    assert sections[1:] == ["Parameters:", "Output:", "Examples:",
                            "Full documentation:  " + sections[-1].split("  ", 1)[1]], \
        "帮助页五段，且只有五段"
    assert help_options(text) == parser_options(make_parser()), "帮助页与 argparse 的选项应一致"


def option_blocks(text):
    """The Parameters section as one list of lines per option: its line and the lines continuing it."""
    # The section runs to the next heading (a line not indented), past any blank line; an option
    # starts in the first column (indent 2, or 6 with no short name), so a continuation that
    # starts with "-" in the description column is not taken for one
    section = re.split(r"\n(?=\S)", text.split("Parameters:\n", 1)[1], maxsplit=1)[0]
    blocks = []
    for line in section.splitlines():
        if re.match(r" {2,7}-", line):
            blocks.append([line])
        elif blocks:
            blocks[-1].append(line)
    return blocks


@pytest.mark.parametrize("make_parser, text", PAGES)
def test_every_default_on_a_page_is_argparse_s_default(make_parser, text):
    # As help_sync's every_default_on_a_page_is_clap_s_default (review 2026-11-22 D7-8): an option
    # argparse gives a default shows it as [x]; one without (None) or a switch is not checked, its
    # [x] describes what the code does without it. Except a None whose default is a constant in
    # code, compared with that constant (conv analyze's thresholds). Today that leaves --charge
    # (job, conv) and conv analyze's four thresholds: most options default to None
    from ferro.jobs import conv
    constants = {f"--{k.replace('_', '-')}": v for k, v in conv.THRESHOLDS.items()} \
        if make_parser is cli.conv_analyze_parser else {}
    actions = {s: a for a in make_parser()._actions for s in a.option_strings}
    seen = set()
    for block in option_blocks(text):
        longs = re.findall(r"(?<![\w-])--\w[\w-]*", re.split(r"\s{2,}", block[0].strip())[0])
        action = actions.get(longs[0]) if longs else None
        if action is None or isinstance(action.default, bool) or action.nargs == 0:
            continue
        d = constants.get(longs[0]) if action.default is None else action.default
        if d is None:
            continue
        seen.add(longs[0])
        written = [m.group(1) for line in block if (m := re.search(r"  \[([^]]*)\]$", line.rstrip()))]
        assert written, f"{longs[0]} has the default {d!r} but its line shows none"
        w = written[-1]
        number = r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?"
        same = w == str(d) or (isinstance(d, (int, float)) and re.fullmatch(number, w) and float(w) == d)
        assert same, f"{longs[0]} shows [{w}] but the default is {d!r}"
    assert set(constants) <= seen, "an entry of the constants table matches no option"


def test_overview_and_unknown_command(capsys):
    assert cli.main([]) == 0
    assert "config init" in capsys.readouterr().out
    assert cli.main(["plott"]) == 1
    assert "ferro-py: FerroError: unknown command 'plott'" in capsys.readouterr().err


# ── ferro-py doc ─────────────────────────────────────────────────────────────

MANUAL = Path(__file__).resolve().parents[2] / "docs" / "src"


def test_every_help_page_points_at_a_manual_page():
    # 同 ferro doc 的 PAGES 登记：帮助页末行的 `ferro-py doc X` 必须真有那一页
    topics = {topic for topic, _, _ in ferro._ferro._doc_pages()}
    for text in [cli.OVERVIEW, cli.PLOT_HELP] + [text for _, text in PAGES]:
        asked = text.rsplit("Full documentation:  ferro-py doc", 1)[1].strip()
        assert asked == "" or asked in topics, f"帮助页指向不存在的手册页 `{asked}`"


def test_manual_pages_match_the_book():
    pages = ferro._ferro._doc_pages()
    assert len({t for t, _, _ in pages}) == len(pages), "主题不得重名"
    summary = (MANUAL / "SUMMARY.md").read_text(encoding="utf-8")
    for topic, source, text in pages:
        assert text == (MANUAL / source).read_text(encoding="utf-8"), f"{topic}：编进去的不是当前源文件"
        assert f"]({source})" in summary, f"{source} 不在 SUMMARY.md 里"
    registered = {source for _, source, _ in pages}
    for path in (MANUAL / "python").glob("*.md"):
        assert f"python/{path.name}" in registered, f"{path.name} 没登记进 ferro-python/src/doc.rs 的 PAGES"


def test_doc_list_page_and_unknown(capsys):
    assert cli.main(["doc"]) == 0
    out = capsys.readouterr().out
    assert "job vasp" in out and "python/job-vasp.md" in out
    assert cli.main(["doc", "Job", "VASP"]) == 0, "主题不分大小写"
    assert capsys.readouterr().out == (MANUAL / "python" / "job-vasp.md").read_text(encoding="utf-8"), \
        "非终端输出 markdown 原文"
    assert cli.main(["doc", "jobs"]) == 1
    err = capsys.readouterr().err
    assert "no manual page for `jobs`" in err and "job cp2k" in err, "猜错时把列表给出来"


def test_config_init(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("FERRO_CONFIG", str(tmp_path / "a" / "c.toml"))
    assert cli.main(["config", "init"]) == 0, "默认位置的目录直接建"
    assert (tmp_path / "a" / "c.toml").exists()
    assert cli.main(["config", "init"]) == 1
    assert "--force" in capsys.readouterr().err
    assert cli.main(["config", "init", "--force"]) == 0

    target = tmp_path / "b" / "c.toml"
    monkeypatch.setattr("sys.stdin.isatty", lambda: False)
    assert cli.main(["config", "init", "-o", str(target)]) == 1, "显式 -o 的缺失目录在非交互时要 --mkdir"
    assert "--mkdir" in capsys.readouterr().err
    assert cli.main(["config", "init", "-o", str(target), "--mkdir"]) == 0
    assert target.exists()


# ── ferro-py job ─────────────────────────────────────────────────────────────

from conftest import NVT


class Fake(Generator):
    """POTCAR 只取决于元素顺序，同组成的帧共用一份；in.txt 带上帧的第一个坐标。"""
    program = "fake"
    template_name = "in.txt"

    def build(self, one, options, template_text):
        return InputSet({"in.txt": template_text + f"{one.positions(0)[0]}\n",
                         "POTCAR": " ".join(one.elements()) + "\n"},
                        shared={"POTCAR"}, notes=[f"task {options.task}"])


@pytest.fixture
def job(tmp_path, monkeypatch):
    monkeypatch.setitem(jobs.GENERATORS, "fake", Fake)
    monkeypatch.setenv("FERRO_CONFIG", str(tmp_path / "none.toml"))
    monkeypatch.setattr("sys.stdin.isatty", lambda: False)
    (tmp_path / "t.txt").write_text("template\n")
    return lambda *a: cli.main(["job", "-s", "fake", "-t", "sp", "--template", str(tmp_path / "t.txt"), *a])


def test_job_generates_each_file_before_reading_the_next(tmp_path, job, monkeypatch):
    # review R8-9: every trajectory used to be read, and held, before the first job was built
    events = []
    read, generate = ferro.read, Fake.generate
    monkeypatch.setattr(ferro, "read", lambda f, **kw: events.append(("read", Path(f).stem)) or read(f, **kw))
    monkeypatch.setattr(Fake, "generate", lambda self, traj, i, *a, **kw:
                        events.append(("gen", i)) or generate(self, traj, i, *a, **kw))
    for name in ("a", "b"):
        shutil.copy(NVT, tmp_path / f"{name}.lammpstrj")
    out = tmp_path / "out"
    assert job("-i", str(tmp_path / "a.lammpstrj"), str(tmp_path / "b.lammpstrj"), "--number", "2",
               "-o", str(out), "--mkdir") == 0
    assert events == [("read", "a"), ("gen", 0), ("gen", 4), ("read", "b"), ("gen", 0), ("gen", 4)], events


def test_job_trajectory_shares_potcar(tmp_path, job, capsys):
    out = tmp_path / "out"
    assert job("-i", str(NVT), "--number", "3", "-o", str(out), "--mkdir") == 0
    dirs = sorted(p.name for p in out.iterdir() if p.is_dir())
    assert dirs == ["70Z30P00A_NVT_5_0000", "70Z30P00A_NVT_5_0002", "70Z30P00A_NVT_5_0004"], \
        "每帧一个子目录，帧号 0 起、4 位"
    link = out / dirs[0] / "POTCAR"
    assert link.is_symlink() and str(link.readlink()) == "../POTCAR", "子目录里是相对路径的链接"
    assert (out / "POTCAR").read_text() == link.read_text()
    assert (out / dirs[0] / "in.txt").read_text() != (out / dirs[1] / "in.txt").read_text()
    printed = capsys.readouterr()
    assert "POTCAR->../POTCAR" in printed.out
    # A generator's notes are messages, in the CLI's layout on stderr
    assert f"{out / dirs[0]}: FerroNote: task sp" in printed.err.splitlines()


def test_job_single_structure(tmp_path, job):
    ferro.write(ferro.read(str(NVT)).tail(1), str(tmp_path / "one.vasp"), format="vasp")
    out = tmp_path / "out"
    out.mkdir()
    assert job("-i", str(tmp_path / "*.vasp"), "-o", str(out)) == 0, "加引号的通配符由程序展开"
    assert str((out / "one" / "POTCAR").readlink()) == "../POTCAR" and (out / "POTCAR").is_file(), \
        "a single job has the same layout as several (N=1 is a case of N)"


def test_job_mixed_compositions_write_nothing(tmp_path, job, capsys):
    t = ferro.read(str(NVT)).tail(1)
    ferro.write(t, str(tmp_path / "a.vasp"), format="vasp")
    ferro.write(t, str(tmp_path / "c.vasp"), format="vasp")
    lines = (tmp_path / "c.vasp").read_text().splitlines()
    lines[5] = lines[5].replace(t.elements()[0], "S", 1)   # 第 6 行元素行：换一个元素
    (tmp_path / "c.vasp").write_text("\n".join(lines) + "\n")
    out = tmp_path / "out"
    out.mkdir()
    assert job("-i", str(tmp_path / "a.vasp"), str(tmp_path / "c.vasp"), "-o", str(out)) == 1
    assert "different POTCAR" in capsys.readouterr().err
    assert list(out.iterdir()) == [], "一个失败就什么都不写"


@pytest.mark.parametrize("extra, message", [
    (["--temperature", "300"], "only apply to an aimd task"),
    (["--type-map", "1:Zr"], "is not TYPE=ELEMENT"),
    (["--type-map=-1=Zr"], "type -1 must be a whole number >= 0"),   # review R8-5, 2026-10-30 A6-L10
    (["--type-map=x=Zr"], "type 'x' is not a number"),
    (["-s", "gaussian"], "unknown software 'gaussian'"),
    (["-t", "aimd", "--ensemble", "npt_i"], "NVT only"),
    (["--stride", "2", "--number", "3"], "give stride or number"),
    (["--start", "3", "--end", "1"], "start 3 is past end 1"),
    (["--units", "lj"], "unknown LAMMPS units 'lj'"),
    (["--atom-style", "bond"], "unknown atom style 'bond'"),
    (["--format-in", "vasp/xyz"], "unknown input format 'vasp/xyz'"),
])
def test_job_parameter_errors_come_first(tmp_path, job, capsys, extra, message):
    # 输入文件不存在，也应先报参数错
    assert job("-i", str(tmp_path / "missing.vasp"), "-o", str(tmp_path), *extra) == 1
    assert message in capsys.readouterr().err


@pytest.mark.parametrize("command", ["job", "conv"])
@pytest.mark.parametrize("second, extra, message", [
    ("b.data", [], "is a LAMMPS data file: give its atom style with --atom-style atomic|charge|full"),
    ("b.vasp", ["--type-map", "1=Zr"], "--type-map applies to LAMMPS dump input only"),
])
def test_read_options_are_checked_against_every_file_first(tmp_path, monkeypatch, capsys,
                                                           command, second, extra, message):
    """Review 2026-11-22 D7-5: the second file's misfit option is reported before the first file
    is read (the first does not exist, so reading it would fail first), in the CLI's flag names,
    as the Rust CLI does (review of a38afd8)."""
    monkeypatch.setenv("FERRO_CONFIG", str(tmp_path / "none.toml"))
    head = ["-t", "sp"] if command == "job" else ["--scan", "encut=500,600"]
    first = "a.dump" if extra else "a.vasp"
    code = cli.main([command, "-s", "vasp", *head, "-i", str(tmp_path / first), str(tmp_path / second),
                     "-o", str(tmp_path), *extra])
    err = capsys.readouterr().err
    assert code == 1 and message in err and second in err, err


def test_an_option_typo_is_named_before_an_empty_glob(tmp_path, job, capsys):
    """Review of a38afd8: the option checks run before -i is expanded."""
    assert job("-i", str(tmp_path / "nomatch*.vasp"), "-o", str(tmp_path), "--units", "lj") == 1
    assert "unknown LAMMPS units 'lj'" in capsys.readouterr().err


@pytest.mark.parametrize("command", ["job", "conv"])
@pytest.mark.parametrize("option", ["--start", "--end", "--stride", "--number"])
def test_negative_frame_selection_is_a_usage_error(tmp_path, monkeypatch, capsys, command, option):
    monkeypatch.setenv("FERRO_CONFIG", str(tmp_path / "none.toml"))
    head = ["-t", "sp"] if command == "job" else ["--scan", "encut=500,600"]
    with pytest.raises(SystemExit) as e:
        cli.main([command, "-s", "vasp", *head, "-i", str(NVT), "-o", str(tmp_path), option, "-1"])
    assert e.value.code == 2
    assert f"argument {option}: -1 is negative" in capsys.readouterr().err


def test_job_reads_by_format_in(tmp_path, job):
    """`--format-in` reads a file whatever its name, as the Rust CLI's reading commands do
    (review 2026-10-30 A6-M-3)."""
    odd = tmp_path / "frame.txt"
    ferro.write(ferro.read(str(NVT)).tail(1), str(odd), format="extxyz")
    assert job("-i", str(odd), "--format-in", "extxyz", "-o", str(tmp_path / "out"), "--mkdir") == 0
    assert (tmp_path / "out" / "frame").is_dir()


def test_job_needs_mkdir_without_terminal(tmp_path, job, capsys):
    assert job("-i", str(NVT), "-o", str(tmp_path / "new")) == 1
    assert "--mkdir" in capsys.readouterr().err


def test_failed_job_leaves_no_output_directory(tmp_path, job, capsys):
    out = tmp_path / "new"
    assert job("-i", str(tmp_path / "missing.vasp"), "-o", str(out), "--mkdir") == 1
    assert "missing.vasp" in capsys.readouterr().err
    assert not out.exists(), "-o is made only once every input has been read and generated"


def test_job_errors_name_the_frame(tmp_path, job, capsys):
    ferro.write(ferro.read(str(NVT)).tail(1), str(tmp_path / "mol.xyz"), format="xyz")
    assert job("-i", str(tmp_path / "mol.xyz"), "-o", str(tmp_path)) == 1
    assert "mol.xyz frame 0: only periodic systems" in capsys.readouterr().err


# -- ferro-py plot -----------------------------------------------------------

def test_plot_overview_and_unknown_figure(capsys):
    assert cli.main(["plot"]) == 0
    assert "net" in capsys.readouterr().out
    assert cli.main(["plot", "rdf", "-i", "x.csv"]) == 1
    assert "unknown figure 'rdf'; one of gr, sq, angle, msd, net" in capsys.readouterr().err


def test_plot_net_element_is_for_cn_only(capsys):
    # review 2026-10-30 A6-L8: refused before the (missing) input is looked at
    assert cli.main(["plot", "net", "qn", "-i", "nowhere.csv", "--element", "P"]) == 1
    assert "--element applies to the cn table only, not 'qn'" in capsys.readouterr().err


GR_CSV = """\
# ferro gr
file,r,center,neighbor,gr,cn
a,1.0,P,O,0.0,0.0
a,1.5,P,O,2.0,1.0
b,1.0,P,O,0.0,0.0
b,1.5,P,O,3.0,2.0
"""


def can_plot():
    import importlib.util
    import shutil
    return shutil.which("latex") is not None and all(
        importlib.util.find_spec(m) for m in ("matplotlib", "pandas", "scienceplots"))


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
def test_plot_shared_legend_covers_every_panel(tmp_path):
    # the second csv has a trajectory the first lacks: it still needs a legend entry
    from ferro.plot import common, gr
    (tmp_path / "gr_P-O.csv").write_text(GR_CSV)
    (tmp_path / "gr_Si-O.csv").write_text(GR_CSV.replace("b,", "c,").replace("P,O", "Si,O"))
    with common.style():
        frames = common.read_all([str(tmp_path / "gr_P-O.csv"), str(tmp_path / "gr_Si-O.csv")])
        fig = gr.build_figure(frames, common.context(frames, tmp_path))   # labels.csv goes to tmp_path
    legends = [ax.get_legend() for ax in fig.axes if ax.get_legend() is not None]
    assert len(legends) == 1 and [t.get_text() for t in legends[0].get_texts()] == ["a", "b", "c"]


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
def test_msd_slope_one_guide_follows_the_first_shown_trajectory(tmp_path):
    # review R8-7: with no fit the guide used to anchor on the csv's first trajectory, even hidden
    from ferro.plot import common, msd
    rows = [f"a,{t},{t}" for t in (1, 10, 100, 1000)] + [f"b,{t},{t}" for t in (1e3, 1e4, 1e5)]
    header = "# ferro msd\n# [inputs]\n# file  status\n# a     ok\n# b     ok\n# ---\n"
    (tmp_path / "msd_all.csv").write_text(header + "file,time,msd\n" + "\n".join(rows) + "\n")
    (tmp_path / "labels.csv").write_text("key,label,show\na,a,0\nb,b,1\n")
    with common.style():
        frames = common.read_all([str(tmp_path / "msd_all.csv")])
        fig = msd.build_figure(frames, [common.read_header(p) for p, _ in frames], common.context(frames, tmp_path), False, True)
    scale = msd.TIME_SCALE[msd.CFG["time_unit"]]
    guide = [ln for ln in fig.axes[0].get_lines() if ln.get_linestyle() == "--"]
    assert len(guide) == 1 and min(guide[0].get_xdata()) >= 1e3 * scale, \
        "the guide lies on b's time axis, not on the hidden a's"


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
def test_input_names_that_look_like_numbers_or_na_stay_names(tmp_path):
    # review 2026-11-13 C6-1: `300` was read as an int and `NA` as NaN, so neither matched its
    # [inputs] row or labels.csv key: the fit lines and D vanished and labels.csv grew each run
    import matplotlib.pyplot as plt
    from ferro.plot import common, msd
    names = ("300", "NA", "null")
    rows = [f"{n},{t},{t}" for n in names for t in (1, 10, 100)]
    header = ("# ferro msd\n# [inputs]\n"
              "# file  status  t_lo  t_hi  slope  intercept  d_ang2_per_fs  d_err  r2\n"
              + "".join(f"# {n:<5} ok      1     100   1      0          0.1667         0.01   1\n"
                        for n in names) + "# ---\n")
    (tmp_path / "msd_all.csv").write_text(header + "file,time,msd\n" + "\n".join(rows) + "\n")
    for _ in range(2):
        with common.style():
            frames = common.read_all([str(tmp_path / "msd_all.csv")])
            fig = msd.build_figure(frames, [common.read_header(p) for p, _ in frames], common.context(frames, tmp_path), False, False)
        ax = fig.axes[0]
        labels = [t.get_text() for t in ax.get_legend().get_texts()]
        fits = [ln for ln in ax.get_lines() if ln.get_linestyle() == "--"]
        plt.close(fig)
        assert len(labels) == 3 and all("$D = " in t for t in labels), labels
        assert len(fits) == 3, "one fit line per input"
    assert (tmp_path / "labels.csv").read_text() == \
        "key,label,show\n300,300,1\nNA,NA,1\nnull,null,1\n"


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
def test_plot_gr_writes_figure_data_and_labels(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr("sys.stdin.isatty", lambda: False)
    (tmp_path / "gr_P-O.csv").write_text(GR_CSV)
    out = tmp_path / "figs"
    assert cli.main(["plot", "gr", "-i", str(tmp_path / "gr_*.csv"), "-o", str(out)]) == 1, \
        "a missing -o needs --mkdir without a terminal"
    capsys.readouterr()
    assert cli.main(["plot", "gr", "-i", str(tmp_path / "gr_*.csv"), "-o", str(out), "--mkdir",
                     "-s", "run1"]) == 0
    printed = capsys.readouterr()
    assert sorted(p.name for p in out.iterdir()) == \
        ["gr_run1.pdf", "gr_run1.png", "gr_run1_data.csv", "labels.csv"], "-s is the last segment"
    assert f"Wrote: {out / 'gr_run1_data.csv'}" in printed.out
    assert f"{out / 'labels.csv'}: FerroNote: written" in printed.err, "notes in the CLI's layout"
    assert (out / "labels.csv").read_text() == "key,label,show\na,a,1\nb,b,1\n"
    data = (out / "gr_run1_data.csv").read_text().splitlines()
    assert data[0] == "panel,file,label,quantity,x,y" and len(data) == 1 + 2 * 2 * 2, \
        "two inputs x (gr, cn) x two points"


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
def test_plot_net_names_the_wrong_table(tmp_path, capsys):
    (tmp_path / "gr.csv").write_text(GR_CSV)
    assert cli.main(["plot", "net", "qn", "-i", str(tmp_path / "gr.csv"), "-o", str(tmp_path)]) == 1
    assert "the qn figure needs column(s) count, former, qn; is this the right ferro net table?" \
        in capsys.readouterr().err


QN_CSV = """\
# ferro v0.4.0
# [inputs]
# file  frames  atoms  status
# a     5       2004   ok
# ------------------------------------------------------------
file,label,former,qn,count,fraction,sd
a,P-Q0,P,0,465,0.25,0.0
a,P-Q1,P,1,1035,0.75,0.0
"""


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
def test_plot_net_refuses_two_csv_of_one_name(tmp_path, capsys):
    """Review 2026-11-13 C6-10: a/network_qn.csv and b/network_qn.csv were two groups both
    named network_qn; the error names the files and -s."""
    for d in ("a", "b"):
        (tmp_path / d).mkdir()
        (tmp_path / d / "network_qn.csv").write_text(QN_CSV)
    paths = [str(tmp_path / d / "network_qn.csv") for d in ("a", "b")]
    assert cli.main(["plot", "net", "qn", "-i", *paths, "-o", str(tmp_path / "out"), "--mkdir"]) == 1
    err = capsys.readouterr().err
    assert "would all be group 'network_qn'" in err, err
    assert "run ferro net with -s to give each batch its own name (network_qn_<name>.csv)" in err, err
    # Both already tagged with one -s: the hint is to make them differ
    for d in ("a", "b"):
        (tmp_path / d / "network_qn.csv").rename(tmp_path / d / "network_qn_CMD.csv")
    paths = [str(tmp_path / d / "network_qn_CMD.csv") for d in ("a", "b")]
    assert cli.main(["plot", "net", "qn", "-i", *paths, "-o", str(tmp_path / "out"), "--mkdir"]) == 1
    err = capsys.readouterr().err
    assert "would all be group 'CMD'" in err and "give the batches different -s names" in err, err
    # One file given twice is one input, not a collision
    from ferro.plot import net
    one = str(tmp_path / "a" / "network_qn_CMD.csv")
    assert net.plot([one, one], "qn", outdir=tmp_path / "out")


def test_expand_inputs_takes_an_existing_name_literally_and_drops_duplicates(tmp_path, capsys):
    """Review 2026-11-06 A8-1, as ferro-cli batch.rs expand_with: `a[1].xyz` that exists is
    that file, not the class `a1.xyz`; the same file given twice is read once, with a note."""
    for name in ["a[1].xyz", "a1.xyz"]:
        (tmp_path / name).write_text("")
    literal = str(tmp_path / "a[1].xyz")
    assert cli.expand_inputs([literal]) == [literal]
    other = str(tmp_path / "x" / ".." / "a1.xyz")
    (tmp_path / "x").mkdir()
    assert cli.expand_inputs([str(tmp_path / "a1.xyz"), other, str(tmp_path / "a?.xyz")]) \
        == [str(tmp_path / "a1.xyz")]
    assert "2 duplicate input(s) skipped" in capsys.readouterr().err


# Review 2026-11-13 C6-11: every figure is drawn once through the command, its products
# written and its numbers recorded; until then only gr and parts of msd / net were run

def plot_run(tmp_path, args, capsys):
    """Run ``ferro-py plot ARGS -o OUT --mkdir``; (exit code, OUT, stderr)."""
    out = tmp_path / "figs"
    code = cli.main(["plot", *args, "-o", str(out), "--mkdir"])
    return code, out, capsys.readouterr().err


def data_rows(path):
    """A figure's _data.csv as dicts, read by column name (a quoted label may hold a comma)."""
    import csv
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def quantities(path):
    """The ``quantity`` column of a curve figure's _data.csv, counted."""
    from collections import Counter
    return Counter(r["quantity"] for r in data_rows(path))


SQ_CSV = """\
file,q,total_xrd,total_neutron,P-O_sq,P-O_xrd,P-O_neutron
a,1.0,0.5,0.6,0.9,0.1,0.2
a,2.0,1.1,1.2,1.0,0.3,0.4
"""


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
def test_plot_sq_draws_both_totals_and_names_a_missing_one(tmp_path, capsys):
    (tmp_path / "sq.csv").write_text(SQ_CSV)
    code, out, err = plot_run(tmp_path, ["sq", "-i", str(tmp_path / "sq.csv")], capsys)
    assert code == 0, err
    assert {p.name for p in out.iterdir()} >= {"sq.pdf", "sq.png", "sq_data.csv"}
    assert quantities(out / "sq_data.csv") == {"total_neutron": 2, "total_xrd": 2}, "partials not drawn"
    # --weighting xrd / neutron leave a total and its weighted partials out: the error says how
    # to get them, before labels.csv is written or a figure opened
    import matplotlib.pyplot as plt
    shutil.rmtree(out)
    for gone, cols in [("total_neutron", (3, 6)), ("total_xrd", (2, 5))]:
        lines = [",".join(v for k, v in enumerate(l.split(",")) if k not in cols) for l in SQ_CSV.splitlines()]
        (tmp_path / "sq.csv").write_text("\n".join(lines) + "\n")
        open_before = plt.get_fignums()
        code, _, err = plot_run(tmp_path, ["sq", "-i", str(tmp_path / "sq.csv")], capsys)
        assert code == 1 and f"needs column(s) {gone}; that run's --weighting" in err \
            and "--weighting both" in err, err
        assert not (out / "labels.csv").exists() and plt.get_fignums() == open_before, "a refused run left traces"


ANGLE_CSV = """\
file,angle,end_a,center,end_c,count,p
a,100.0,O,P,O,3,0.01
a,110.0,O,P,O,9,0.03
b,100.0,O,P,O,2,0.02
b,110.0,O,P,O,8,0.04
"""


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
def test_plot_angle_draws_each_input_and_refuses_two_triplets(tmp_path, capsys):
    (tmp_path / "angle_O-P-O.csv").write_text(ANGLE_CSV)
    code, out, err = plot_run(tmp_path, ["angle", "-i", str(tmp_path / "angle_O-P-O.csv")], capsys)
    assert code == 0, err
    assert quantities(out / "angle_data.csv") == {"p": 4}, "two inputs x two angles"
    import matplotlib.pyplot as plt
    shutil.rmtree(out)
    (tmp_path / "angle_O-P-O.csv").write_text(ANGLE_CSV.replace("b,110.0,O,P,O", "b,110.0,O,Al,O"))
    open_before = plt.get_fignums()
    code, _, err = plot_run(tmp_path, ["angle", "-i", str(tmp_path / "angle_O-P-O.csv")], capsys)
    assert code == 1 and "holds 2 triplets" in err, err
    assert not (out / "labels.csv").exists() and plt.get_fignums() == open_before, "a refused run left traces"


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
def test_plot_gr_angle_msd_refuse_before_writing_labels(tmp_path, capsys):
    """Review 2026-11-22 D7-2 / D7-3: a gr product of two pairs, and a table that is not the
    figure's, are refused before labels.csv is written or a figure opened; the wrong table
    names the missing columns instead of a KeyError."""
    import matplotlib.pyplot as plt
    (tmp_path / "gr_all.csv").write_text(GR_CSV.replace("b,1.5,P,O", "b,1.5,Si,O"))
    (tmp_path / "sq.csv").write_text(SQ_CSV)
    # msd: no components to draw with --components; no # block, whose [inputs] holds the fits
    (tmp_path / "msd_bare.csv").write_text("file,time,msd\na,1,1\na,2,2\n")
    msd = str(tmp_path / "msd_bare.csv")
    cases = [(["gr", "-i", str(tmp_path / "gr_all.csv")], "holds 2 pairs")] + [
        ([fig, "-i", str(tmp_path / "sq.csv")], f"the {fig} figure needs column(s)")
        for fig in ("gr", "angle", "msd")] + [
        (["msd", "-i", msd, "--components"], "needs column(s) msd_x, msd_y, msd_z"),
        (["msd", "-i", msd], "[inputs]"),
        # A g(r) table is not put down to --weighting (review 2026-12-09 E7-1)
        (["sq", "-i", str(tmp_path / "gr_all.csv")],
         "the sq figure needs column(s) q; is this a `ferro traj sq` product?")]
    for args, want in cases:
        open_before = plt.get_fignums()
        code, out, err = plot_run(tmp_path, args, capsys)
        assert code == 1 and want in err and "Traceback" not in err, err
        assert not (out / "labels.csv").exists() and plt.get_fignums() == open_before, args


def test_labels_saved_by_excel_are_read_or_refused_by_name(tmp_path):
    """Review 2026-11-22 D7-6: Excel's "CSV UTF-8" starts with a BOM, and the first column
    read as '\\ufeffkey' (KeyError: 'key'). Review of f8f9cc4: the BOM survives an appended
    key; a ';'-separated or ANSI file is refused by name; a short row means shown, label = key.
    Needs no LaTeX: labels.csv is plain text."""
    for m in ("matplotlib", "pandas", "scienceplots"):
        pytest.importorskip(m)
    from ferro.plot import common
    path = tmp_path / "labels.csv"
    path.write_bytes(b"\xef\xbb\xbfkey,label,show\na,\xc3\x85 glass,0\nc\n")
    assert common.load_labels(path, ["a"]) == [("a", "\u00c5 glass", False), ("c", "c", True)]
    common.load_labels(path, ["b"])
    assert path.read_bytes().startswith(b"\xef\xbb\xbfkey,label,show"), "the BOM was dropped"
    for raw, want in [(b"key;label;show\na;A;1\n", "must be key,label,show"),
                      (b"key,label,show\na,\xc5 glass,1\n", "is not UTF-8 text")]:
        path.write_bytes(raw)
        with pytest.raises(ferro.FerroError, match=want):
            common.load_labels(path, ["a"])


def test_labels_empty_fields_and_empty_file(tmp_path):
    """Review of 6b593cc: an emptied label is the user's (a curve without a legend name) and goes
    back to disk as written; an emptied show is refused as before; a 0-byte file is refilled."""
    for m in ("matplotlib", "pandas", "scienceplots"):
        pytest.importorskip(m)
    from ferro.plot import common
    path = tmp_path / "labels.csv"
    path.write_text("key,label,show\nref,,1\n")
    assert common.load_labels(path, ["ref", "b"]) == [("ref", "", True), ("b", "b", True)]
    assert path.read_text() == "key,label,show\nref,,1\nb,b,1\n", "the existing row changed"
    path.write_text("key,label,show\na,A,\n")
    with pytest.raises(ferro.FerroError, match="key 'a' has show ''"):
        common.load_labels(path, ["a"])
    path.write_bytes(b"")
    assert common.load_labels(path, ["a"]) == [("a", "a", True)]
    assert path.read_text() == "key,label,show\na,a,1\n"


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
def test_plot_msd_draws_the_fit_over_its_window(tmp_path, capsys):
    header = ("# ferro msd\n# [inputs]\n"
              "# file  status  t_lo  t_hi  slope  intercept  d_ang2_per_fs  d_err  r2\n"
              "# a     ok      10    100   0.6    0.1        0.1            0.01   0.99\n# ---\n")
    rows = "".join(f"a,{t},{0.6 * t + 0.1}\n" for t in (1, 10, 50, 100, 200))
    (tmp_path / "msd_all.csv").write_text(header + "file,time,msd\n" + rows)
    code, out, err = plot_run(tmp_path, ["msd", "-i", str(tmp_path / "msd_all.csv")], capsys)
    assert code == 0, err
    from ferro.plot import msd
    assert quantities(out / "msd_data.csv") == {"msd": 5, "fit": 50}
    fit = [float(r["x"]) for r in data_rows(out / "msd_data.csv") if r["quantity"] == "fit"]
    scale = msd.TIME_SCALE[msd.CFG["time_unit"]]
    assert fit[0] == pytest.approx(10 * scale) and fit[-1] == pytest.approx(100 * scale), \
        "the fit line spans t_lo..t_hi only, in the figure's time unit"


PRODUCTS = Path(__file__).resolve().parents[2] / "tests" / "plot_products"


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
@pytest.mark.parametrize("args", [
    ["gr", "gr_P-O.csv"], ["sq", "sq.csv"], ["angle", "angle_O-P-O.csv"], ["msd", "msd_all.csv"],
    ["net", "qn", "network_qn.csv"], ["net", "cn", "network_coordination.csv"],
    ["net", "bridge", "network_linkage.csv"], ["net", "linkmap", "network_linkage.csv"],
])
def test_every_figure_draws_a_real_product(tmp_path, capsys, args):
    # The tests above write their csv by hand, so a column renamed in Rust left them green
    # (review 2026-11-22 D7-7). These products are ferro's own; ferro-cli/tests/plot_products.rs
    # keeps their column lines current
    *figure, name = args
    code, out, err = plot_run(tmp_path, [*figure, "-i", str(PRODUCTS / name)], capsys)
    assert code == 0, err
    stem = "_".join(figure)
    assert {p.name for p in out.iterdir()} >= {f"{stem}.pdf", f"{stem}.png", f"{stem}_data.csv"}
    assert len(data_rows(out / f"{stem}_data.csv")) > 0, "nothing was drawn"


NET_TABLES_CSV = {
    "qn": ("network_qn.csv", "file,label,former,qn,count,fraction,sd\n"
                             "a,P-Q1,P,1,30,0.3,0\na,P-Q2,P,2,70,0.7,0\n"),
    "cn": ("network_coordination.csv", "file,element,cn,count,fraction,sd\n"
                                       "a,Al,4,20,0.4,0\na,Al,5,30,0.6,0\n"),
    # Two formers: with one, every linkage is 100 % and bridge has nothing to draw
    "bridge": ("network_linkage.csv",
               "# ferro net\n# [inputs]\n# file  status\n# a     ok\n# ---\n"
               "file,linkage,ligand,elem_a,qn_a,cn_a,elem_b,qn_b,cn_b,n_formers,count,fraction,sd\n"
               "a,Al_1-O-P_2,O,Al,1,4,P,2,4,2,40,0.4,0\na,P_2-O-P_2,O,P,2,4,P,2,4,2,60,0.6,0\n"),
}
NET_TABLES_CSV["linkmap"] = NET_TABLES_CSV["bridge"]
# (panel or category, percent, count) each figure records
NET_DRAWN = {
    "qn": {("Q1", 30.0, 30), ("Q2", 70.0, 70)},
    "cn": {("CN = 4", 40.0, 20), ("CN = 5", 60.0, 30)},
    "bridge": {("Al-O-P", 40.0, 40), ("P-O-P", 60.0, 60)},
    "linkmap": {("Al-O-P", 100.0, 40), ("P-O-P", 100.0, 60)},
}


@pytest.mark.skipif(not can_plot(), reason="needs matplotlib, pandas, scienceplots and LaTeX")
@pytest.mark.parametrize("table", ["qn", "cn", "bridge", "linkmap"])
def test_plot_net_draws_every_figure(tmp_path, capsys, table):
    name, text = NET_TABLES_CSV[table]
    (tmp_path / name).write_text(text)
    code, out, err = plot_run(tmp_path, ["net", table, "-i", str(tmp_path / name)], capsys)
    assert code == 0, err
    assert {p.name for p in out.iterdir()} >= {f"net_{table}.pdf", f"net_{table}.png", f"net_{table}_data.csv"}
    rows = data_rows(out / f"net_{table}_data.csv")
    key = "panel" if table == "linkmap" else "category"
    assert {(r[key], float(r["percent"]), int(r["count"])) for r in rows} == NET_DRAWN[table], rows
