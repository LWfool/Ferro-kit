"""收敛测试：扫描参数的解析、生成的目录与清单、读回输出后的偏差计算。"""

import json
import math
import shutil

import pytest

import ferro
from ferro import cli, config, jobs
from ferro.jobs import conv
from ferro.jobs.base import JobError, JobOptions
from ferro.jobs.cp2k import Cp2kGenerator, Section
from ferro.jobs.qe import QeInput
from ferro.jobs.vasp import Incar, VaspGenerator

from conftest import FIXTURES, NVT
SP = [FIXTURES / "vasp651_sp" / f"frame_{n}" / "OUTCAR" for n in ("0011", "0161", "0194")]


@pytest.mark.parametrize("software, text, expected", [
    ("vasp", "encut=400:600:100", ("encut", [400.0, 500.0, 600.0])),
    ("vasp", "encut=700,500", ("encut", [500.0, 700.0])),
    ("vasp", "fine-grid=2,3", ("fine-grid", [2.0, 3.0])),
    ("cp2k", "finer-grid", ("finer-grid", ["off", "on"])),
    ("cp2k", "rel-cutoff=40:80:20", ("rel-cutoff", [40.0, 60.0, 80.0])),
    ("qe", "ecutwfc=40:60:10", ("ecutwfc", [40.0, 50.0, 60.0])),
    # 未取整时是 1.2000000000000002、1.4000000000000001（--ref 1.2 对不上）
    ("vasp", "fine-grid=1.1:1.4:0.1", ("fine-grid", [1.1, 1.2, 1.3, 1.4])),
])
def test_parse_scan(software, text, expected):
    assert conv.parse_scan(software, text) == expected


@pytest.mark.parametrize("software, text, message", [
    ("gaussian", "x=1,2", "offered for vasp, cp2k, qe"),
    ("qe", "ecutrho=300,400", "qe scans ecutwfc"),
    ("vasp", "cutoff=300,400", "vasp scans encut, fine-grid"),
    ("vasp", "encut=400", "at least two distinct"),
    ("vasp", "encut=a:b:c", "START:STOP:STEP"),
    ("cp2k", "finer-grid=on", "is a switch"),
    ("vasp", "encut=-100,400", "must be positive"),
    ("vasp", "encut=0:500:100", "must be positive"),
    ("vasp", "encut=400,nan", "must be positive"),
])
def test_parse_scan_errors(software, text, message):
    with pytest.raises(JobError, match=message):
        conv.parse_scan(software, text)


@pytest.fixture
def vasp_cfg(tmp_path, monkeypatch):
    pp = tmp_path / "pp"
    for name, z in [("O", 6), ("P", 5), ("Zn", 12)]:
        (pp / name).mkdir(parents=True)
        (pp / name / "POTCAR").write_text(f" PAW_PBE {name}\n ZVAL = {z}.0\n ENMAX = 400.0\n")
    (tmp_path / "c.toml").write_text(f'[vasp]\npotcar_dir = "{pp}"\n')
    monkeypatch.setenv("FERRO_CONFIG", str(tmp_path / "c.toml"))
    monkeypatch.setattr("sys.stdin.isatty", lambda: False)
    return config.load(tmp_path / "c.toml")


def test_vasp_encut_scan_layout(vasp_cfg, tmp_path):
    out = tmp_path / "encut"
    assert cli.main(["conv", "-s", "vasp", "--scan", "encut=500:700:100", "-i", str(NVT), "--number", "2",
                     "-o", str(out), "--mkdir"]) == 0
    manifest = json.loads((out / conv.MANIFEST).read_text())
    assert manifest["values"] == [500.0, 600.0, 700.0] and len(manifest["jobs"]) == 6
    job = out / "encut_600" / "70Z30P00A_NVT_5_0004"
    assert Incar.from_str((job / "INCAR").read_text())["ENCUT"] == "600"
    assert Incar.from_str((job / "INCAR").read_text())["IBRION"] == "-1", "收敛测试用 sp 模板"
    assert (job / "POTCAR").is_symlink() and str((job / "POTCAR").readlink()) == "../../POTCAR", \
        "嵌套两层时链接仍是相对路径"
    assert (job / "POTCAR").read_text() == (out / "POTCAR").read_text()


@pytest.mark.parametrize("kind, dual", [("NC", 4), ("PAW", 8), (None, 8)])
def test_qe_ecutwfc_scan_moves_ecutrho_at_a_fixed_dual(tmp_path, monkeypatch, capsys, kind, dual):
    # The UPF suggestion (rho 400) no longer floors the low steps: every step is dual x ecutwfc,
    # 4 for norm-conserving, 8 with US / PAW or an unlabelled potential (review 2026-11-10 B7-2)
    pp = tmp_path / "upf"
    pp.mkdir()
    kind_attr = f' pseudo_type="{kind}"' if kind else ""
    for name, z in [("O", 6), ("P", 5), ("Zn", 12)]:
        (pp / f"{name}.UPF").write_text(f'<UPF version="2.0.1">\n<PP_HEADER element="{name}" z_valence="{z}"'
                                        f'{kind_attr} wfc_cutoff="50" rho_cutoff="400"/>\n</UPF>\n')
    (tmp_path / "c.toml").write_text(f'[qe]\npseudo_dir = "{pp}"\n')
    monkeypatch.setenv("FERRO_CONFIG", str(tmp_path / "c.toml"))
    out = tmp_path / "ecut"
    assert cli.main(["conv", "-s", "qe", "--scan", "ecutwfc=80,120", "-i", str(NVT), "--number", "1",
                     "-o", str(out), "--mkdir"]) == 0
    cut = {}
    for value in ("80", "120"):
        qe = QeInput.from_str((out / f"ecutwfc_{value}" / "70Z30P00A_NVT_5_0000" / "pw.in").read_text())
        cut[value] = (float(qe.get("system", "ecutwfc")), float(qe.get("system", "ecutrho")))
        assert qe.get("control", "calculation") == "'scf'", "the scan uses the sp template"
    assert cut == {"80": (80, 80 * dual), "120": (120, 120 * dual)}
    assert f"FerroNote: ecutrho = {80 * dual} Ry ({dual} x ecutwfc, fixed for the scan)" in capsys.readouterr().err
    assert json.loads((out / conv.MANIFEST).read_text())["unit"] == "Ry"


def test_conv_checks_before_reading_and_makes_output_last(vasp_cfg, tmp_path, capsys):
    out = tmp_path / "encut"
    scan = ["conv", "-s", "vasp", "--scan", "encut=500,600", "-o", str(out), "--mkdir"]
    assert cli.main([*scan, "-i", str(tmp_path / "missing.vasp"), "--stride", "2", "--number", "2"]) == 1
    assert "give stride or number" in capsys.readouterr().err, "parameters are checked before reading"
    assert cli.main([*scan, "-i", str(tmp_path / "missing.vasp")]) == 1
    assert "missing.vasp" in capsys.readouterr().err
    assert not out.exists(), "-o is made only once every input has been read and generated"


def test_conv_refuses_a_directory_where_its_manifest_goes(vasp_cfg, tmp_path, capsys):
    out = tmp_path / "encut"
    (out / conv.MANIFEST).mkdir(parents=True)
    assert cli.main(["conv", "-s", "vasp", "--scan", "encut=500,600", "-i", str(NVT), "--number", "1",
                     "-o", str(out)]) == 1
    assert "ferro-conv.json is a directory, where a file goes" in capsys.readouterr().err
    assert sorted(p.name for p in out.iterdir()) == [conv.MANIFEST], "nothing is written when refused"


@pytest.mark.parametrize("software, scan", [("vasp", "fine-grid=2,3"), ("cp2k", "finer-grid")])
def test_fine_grid_option_clashes_with_grid_scans(tmp_path, capsys, software, scan):
    # cp2k 的 --fine-grid 会把 off 档也打开 USE_FINER_GRID，两档成了同一份输入
    assert cli.main(["conv", "-s", software, "--scan", scan, "--fine-grid", "2",
                     "-i", str(NVT), "-o", str(tmp_path)]) == 1
    assert "both set the fine grid" in capsys.readouterr().err


def test_cp2k_switch_scans(tmp_path):
    text = Cp2kGenerator.builtin_template("sp")
    apply = conv.SCANS["cp2k"]["finer-grid"][0]
    on, _ = apply(text, "on", JobOptions("sp"))
    off, _ = apply(on, "off", JobOptions("sp"))
    assert Section.from_str(on).section("FORCE_EVAL/DFT/XC/XC_GRID").get("USE_FINER_GRID") == "T"
    assert Section.from_str(off).section("FORCE_EVAL/DFT/XC/XC_GRID").get("USE_FINER_GRID") is None
    cut, _ = conv.SCANS["cp2k"]["cutoff"][0](text, 600.0, JobOptions("sp"))
    assert Section.from_str(cut).section("FORCE_EVAL/DFT/MGRID").get("CUTOFF") == "600"
    with pytest.raises(JobError, match="only acts with &QS METHOD GAPW"):
        conv.SCANS["cp2k"]["accurate-xcint"][0](text, "on", JobOptions("sp"))
    with pytest.raises(JobError, match="only acts with &QS METHOD GAPW"):   # GAPW_XC 不是全电子
        conv.SCANS["cp2k"]["accurate-xcint"][0](text.replace("METHOD GPW", "METHOD GAPW_XC"), "on",
                                                JobOptions("sp"))


def fake_test(tmp_path, values=(400.0, 500.0, 600.0)):
    """三份真实 OUTCAR 当作同一结构的三档（原子数相同，数值上可比）。"""
    manifest = {"software": "vasp", "parameter": "encut", "unit": "eV", "values": list(values), "jobs": []}
    for value, outcar in zip(values, SP):
        d = tmp_path / f"encut_{value:g}" / "s"
        d.mkdir(parents=True)
        shutil.copy(outcar, d / "OUTCAR")
        manifest["jobs"].append({"dir": f"encut_{value:g}/s", "value": value, "structure": "s", "frame": 0})
    (tmp_path / conv.MANIFEST).write_text(json.dumps(manifest))
    return manifest


def test_summary_takes_the_worst_frame():
    # 两帧两档：每档取各帧偏差绝对值的最大，NaN 不参与；within 要求该档全部帧都在阈值内
    nan = math.nan

    def row(value, de, dp, df_max, df_rms, within, status="ok"):
        return {"value": value, "status": status, "dE_meV_atom": de, "dP_kbar": dp,
                "dF_max_meV_A": df_max, "dF_rms_meV_A": df_rms, "within": within}

    rows = [row("400", -3.0, 1.0, 50.0, 20.0, "no"), row("400", 1.0, -4.0, 80.0, 10.0, "no"),
            row("500", 0.5, nan, 5.0, 2.0, "yes"), row("500", nan, nan, nan, nan, "", status="unreadable (x)")]
    s = conv.summary(rows, [400.0, 500.0])
    assert [(r["dE"], r["dP"], r["dF_max"], r["dF_rms"]) for r in s][0] == (3.0, 4.0, 80.0, 20.0), \
        "各帧取绝对值最大，不同量可以来自不同帧"
    assert s[1]["dE"] == 0.5 and math.isnan(s[1]["dP"]), "NaN 跳过；全是 NaN 的量仍是 NaN"
    assert [(r["frames"], r["within"]) for r in s] == [("2/2", False), ("1/2", False)], \
        "有一帧读不出，该档就不算全部在阈值内"


def test_compare_matches_an_independent_calculation(tmp_path):
    manifest = fake_test(tmp_path)
    rows, ref, notes = conv.compare(manifest, tmp_path)
    assert ref == 600.0, "默认参考最高档"
    assert notes == [], "one OUTCAR per job: nothing to note"
    t = [ferro.read_output(str(p))[0] for p in SP]
    n = t[0].n_atoms()
    for row, x in zip(rows, t):
        d = [math.dist(a, b) * 1000 for a, b in zip(x.forces(0), t[2].forces(0))]
        assert row["dE_meV_atom"] == pytest.approx((x.energy(0) - t[2].energy(0)) / n * 1000)
        assert row["dF_max_meV_A"] == pytest.approx(max(d))
        assert row["dF_rms_meV_A"] == pytest.approx(math.sqrt(sum(v * v for v in d) / n))
        p = [sum(s[i][i] for i in range(3)) / 3 * ferro.EV_ANG3_TO_KBAR for s in (x.stress(0), t[2].stress(0))]
        assert row["dP_kbar"] == pytest.approx(p[0] - p[1])
    assert rows[2]["within"] == "yes" and rows[2]["dF_rms_meV_A"] == 0, "参考档与自己比偏差为 0"
    rows, ref, _ = conv.compare(manifest, tmp_path, ref=400.0)
    assert rows[0]["dE_meV_atom"] == 0
    with pytest.raises(JobError, match="not one of the scanned values"):
        conv.compare(manifest, tmp_path, ref=450.0)


def test_output_without_forces_is_not_compared(tmp_path, monkeypatch):
    # 截断测试恒比力：没有力的档不能只凭 dE 判 within
    manifest = fake_test(tmp_path)
    read = ferro.read_output

    class NoForces:
        def __init__(self, traj):
            self.traj = traj

        def __len__(self):
            return len(self.traj)

        def __getattr__(self, name):
            return getattr(self.traj, name)

        def forces(self, frame):
            return None

    def read_output(path):
        traj, stats = read(path)
        return (NoForces(traj) if "encut_500" in path else traj), stats

    monkeypatch.setattr(ferro, "read_output", read_output)
    rows, _, _ = conv.compare(manifest, tmp_path)
    assert rows[1]["status"] == "no forces" and rows[1]["within"] == "" and math.isnan(rows[1]["dE_meV_atom"])
    assert rows[0]["status"] == "ok" and rows[0]["within"] in ("yes", "no"), "其他档照常比"


def test_read_result_finds_outputs(tmp_path):
    shutil.copy(FIXTURES / "cp2k_sp_v61.out", tmp_path / "cp2k.out")
    energy, forces, pressure, status, note = conv.read_result(tmp_path, "cp2k")
    assert status == "ok" and isinstance(energy, float) and forces and pressure is not None and note is None
    # A scheduler log beside it is no CP2K output: no note
    (tmp_path / "slurm-1.out").write_text("job started\n")
    assert conv.read_result(tmp_path, "cp2k")[4] is None
    # A second readable output: the first is used, and the note says so
    shutil.copy(FIXTURES / "cp2k_sp_v61.out", tmp_path / "old.out")
    assert conv.read_result(tmp_path, "cp2k")[4] == "read cp2k.out; old.out also readable, not used"
    # The fresh output fails and a stale one reads: the note says which was skipped
    (tmp_path / "cp2k.out").write_text("not an output\n")
    status, note = conv.read_result(tmp_path, "cp2k")[3:]
    assert status == "ok" and note.startswith("cp2k.out unreadable (") and note.endswith("; read old.out"), note
    assert conv.read_result(tmp_path / "missing", "vasp")[3] == "no output"
    (tmp_path / "OUTCAR").write_text("not an outcar\n")
    assert conv.read_result(tmp_path, "vasp")[3].startswith("unreadable"), "读不了的输出说明原因"


def test_qe_outputs_are_read_back(tmp_path):
    # 真实 pw.out 当作三档：没收敛的那份读不出帧，状态里说出原因
    manifest = {"software": "qe", "parameter": "ecutwfc", "unit": "Ry", "values": [40.0, 50.0, 60.0], "jobs": []}
    for value, name in zip(manifest["values"], ["qe75_sp_noconv.out", "qe75_sp_spin.out", "qe75_sp.out"]):
        d = tmp_path / f"ecutwfc_{value:g}" / "s"
        d.mkdir(parents=True)
        shutil.copy(FIXTURES / name, d / "pw.out")
        manifest["jobs"].append({"dir": f"ecutwfc_{value:g}/s", "value": value, "structure": "s", "frame": 0})
    rows, ref, _ = conv.compare(manifest, tmp_path)
    assert ref == 60.0 and rows[2]["dE_meV_atom"] == 0
    assert rows[0]["status"].startswith("unreadable") and "SCF not converged" in rows[0]["status"]
    sp, spin = (ferro.read_output(str(FIXTURES / n))[0] for n in ("qe75_sp.out", "qe75_sp_spin.out"))
    assert rows[1]["dE_meV_atom"] == pytest.approx((spin.energy(0) - sp.energy(0)) / 6 * 1000)
    p = sum(sp.stress(0)[i][i] for i in range(3)) / 3 * ferro.EV_ANG3_TO_KBAR
    assert rows[2]["pressure_kbar"] == pytest.approx(-15.51, abs=0.01), "与 pw.out 打印的 P 一致：不翻号"
    assert rows[2]["pressure_kbar"] == pytest.approx(p)


def test_analyze_cli(tmp_path, capsys):
    fake_test(tmp_path)
    shutil.rmtree(tmp_path / "encut_500" / "s")
    (tmp_path / "encut_500" / "s").mkdir()
    # OUTCAR beside vasprun.xml is one run's two files: no note
    shutil.copy(SP[2].parent / "vasprun.xml", tmp_path / "encut_600" / "s")
    # An OUTCAR that fails, vasprun.xml read instead: noted
    shutil.copy(SP[0].parent / "vasprun.xml", tmp_path / "encut_400" / "s")
    (tmp_path / "encut_400" / "s" / "OUTCAR").write_text("not an outcar\n")
    assert cli.main(["conv", "analyze", str(tmp_path), "--df-rms", "1e9", "--df-max", "1e9",
                     "--de", "1e9", "--dp", "1e9"]) == 1, "有任务缺输出时退出码 1"
    out = capsys.readouterr()
    lines = out.err.splitlines()
    assert len(lines) == 1 and lines[0].startswith(f"{tmp_path / 'encut_400' / 's'}: FerroNote: OUTCAR unreadable (")
    assert lines[0].endswith("; read vasprun.xml"), lines
    printed = out.out
    assert "500 s: no output" in printed
    assert "First value within every threshold: 400" in printed
    csv = (tmp_path / "conv_encut.csv").read_text().splitlines()
    assert csv[0].startswith("# ferro-py conv analyze: vasp encut [eV]")
    header = csv[3].split(",")
    assert header[:4] == ["value", "structure", "frame", "status"] and "dF_rms_meV_A" in header
    assert len(csv) == 4 + 3
