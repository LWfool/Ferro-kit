"""VASP 生成器：模板 + 结构 → INCAR / POSCAR / POTCAR；模板导出再读回。"""

import pytest

import ferro
from ferro import cli, config
from ferro.jobs.base import JobError, JobOptions
from ferro.jobs.vasp import Incar, VaspGenerator, fine_grid

from conftest import NVT
# 假 POTCAR：头部只有生成器要读的两项（价电子数取真实 PBE 值：O 6、P 5、Zn 12）
ZVAL = {"O": 6, "P": 5, "Zn": 12}


@pytest.fixture
def cfg(tmp_path, monkeypatch):
    pp = tmp_path / "pp"
    for name, z in [("O", 6), ("P", 5), ("Zn", 12), ("O_h", 6)]:
        (pp / name).mkdir(parents=True)
        (pp / name / "POTCAR").write_text(f"  PAW_PBE {name}\n   ZVAL   =    {z}.000\n   ENMAX  =  {400 + z}.0\nEnd of Dataset\n")
    (tmp_path / "c.toml").write_text(f'[vasp]\npotcar_dir = "{pp}"\n')
    monkeypatch.setenv("FERRO_CONFIG", str(tmp_path / "c.toml"))
    return config.load(tmp_path / "c.toml")


def electrons(nvt):
    symbols = ferro.sort_atoms(nvt.subset([0])).symbols(0)
    return sum(ZVAL[s] for s in symbols)


@pytest.mark.parametrize("task", ["sp", "opt", "aimd"])
def test_builtin_templates_generate(cfg, nvt, task):
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions(task))
    assert set(s.files) == {"INCAR", "POSCAR", "POTCAR"}, "不生成 KPOINTS（k 点在 INCAR 的 KSPACING）"
    incar = Incar.from_str(s.files["INCAR"])
    assert incar["KSPACING"] == "0.5" and incar["GGA"] == "PE" and incar["IVDW"] == "12"
    assert "NELECT" not in incar and "NUPDOWN" not in incar, "中性、偶数电子时不写"
    one = ferro.sort_atoms(nvt.subset([0]))
    assert s.files["POSCAR"] == ferro.poscar_string(one, 0, " ".join(one.elements()))
    order = [line.split()[1] for line in s.files["POTCAR"].splitlines() if "PAW_PBE" in line]
    assert order == one.elements(), "POTCAR 顺序与 POSCAR 元素行一致"
    assert any("parallel settings" in n for n in s.notes), "告诉用户并行参数要自己加"
    assert any(n.startswith("PREC Accurate, KSPACING 0.5 -> mesh") for n in s.notes), \
        "每个任务都报精度等级与 k 点密度"


def test_charge_spin_and_md_options(cfg, nvt):
    n = electrons(nvt)
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions(
        "aimd", charge=1, temperature=1500, steps=10, timestep=2.0, kspacing=0.3))
    incar = Incar.from_str(s.files["INCAR"])
    assert incar["NELECT"] == str(n - 1)
    assert incar["ISPIN"] == "2" and incar["NUPDOWN"] == "1", "奇数电子默认多重度 2"
    assert (incar["TEBEG"], incar["NSW"], incar["POTIM"], incar["KSPACING"]) == ("1500", "10", "2", "0.3")
    with pytest.raises(JobError, match="multiplicity 1 is impossible"):
        VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp", charge=1, multiplicity=1))
    with pytest.raises(JobError, match="NVT only"):
        VaspGenerator(cfg).generate(nvt, 0, JobOptions("aimd", ensemble="npt_i"))


def test_vary_cell(cfg, nvt, tmp_path):
    with pytest.raises(JobError, match="--vary-cell needs ENCUT"):
        VaspGenerator(cfg).generate(nvt, 0, JobOptions("opt", vary_cell=True))
    tpl = tmp_path / "INCAR"
    tpl.write_text(VaspGenerator.builtin_template("opt") + "ENCUT = 700\nMETAGGA = R2SCAN\n")
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("opt", vary_cell=True), tpl)
    incar = Incar.from_str(s.files["INCAR"])
    assert (incar["ISIF"], incar["ENCUT"]) == ("3", "700")
    note = next(n for n in s.notes if n.startswith("fine grid"))
    coarse, fine = fine_grid(nvt.cell(0), 700, 2)
    assert str(fine) in note and incar["NGXF"] == str(fine[0]), "细网格按模板写的 ENCUT 算"


def test_prec_in_full(cfg, nvt, tmp_path):
    tpl = tmp_path / "INCAR"
    for short in ("Acc", "A", "High", "Low", "Medium", "Single", "SingleN"):
        tpl.write_text(f"PREC = {short}\nMETAGGA = R2SCAN\n")
        with pytest.raises(JobError, match="write PREC in full as Normal or Accurate"):
            VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl)
    tpl.write_text("PREC = accurate  ! case does not matter\nMETAGGA = R2SCAN\n")
    incar = Incar.from_str(VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl).files["INCAR"])
    accurate, normal = (fine_grid(nvt.cell(0), 412, 2, p)[1][0] for p in ("Accurate", "Normal"))
    assert accurate != normal and incar["NGXF"] == str(accurate), \
        "全称不分大小写，按 Accurate 取 2·G_cut 的粗网格（未写 ENCUT 取最大 ENMAX，Zn 412）"


@pytest.mark.parametrize("line", ["ENCUT = 0\nMETAGGA = R2SCAN", "ENCUT = -400\nMETAGGA = R2SCAN",
                                  "KSPACING = 0", "KSPACING = -0.2", "KSPACING = inf", "KSPACING = nan",
                                  "KSPACING = abc"])
def test_template_encut_and_kspacing_are_positive_numbers(cfg, nvt, tmp_path, line):
    """Review 2026-12-10 F7-G1 / F7-G2: ENCUT = 0 hung the generator, KSPACING = 0 escaped
    as ZeroDivisionError, a negative or infinite KSPACING gave a silent Gamma-only mesh."""
    tpl = tmp_path / "INCAR"
    tpl.write_text(line + "\n")
    key = line.split()[0]
    with pytest.raises(JobError, match=f"{key} = .* (must be a positive number|is not a number)"):
        VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl)


def test_template_values_are_kept(cfg, nvt, tmp_path):
    tpl = tmp_path / "INCAR"
    tpl.write_text("KSPACING = 0.25  ! mine\nNCORE = 8\nTEBEG = 900\nIBRION = 0\nNSW = 5\n")
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("aimd"), tpl)
    assert s.files["INCAR"].startswith("KSPACING = 0.25  ! mine\nNCORE = 8\nTEBEG = 900"), "未给的量沿用模板"
    assert not any("parallel settings" in n for n in s.notes)


def test_template_electron_count_and_spin_are_commented_out(cfg, nvt, tmp_path):
    # A tested INCAR from another system: its NELECT / NUPDOWN would override the
    # electron count and multiplicity the note reports (review R8-1)
    tpl = tmp_path / "INCAR"
    tpl.write_text("NELECT = 96\nISPIN = 2; NUPDOWN = 2  ! tested\nKSPACING = 0.5\n")
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl)
    incar = Incar.from_str(s.files["INCAR"])
    assert "NELECT" not in incar and "NUPDOWN" not in incar, "neutral, multiplicity not given"
    assert incar["ISPIN"] == "2", "the rest of the line stays"
    lines = s.files["INCAR"].splitlines()
    assert "# NELECT = 96" in lines and "# NUPDOWN = 2" in lines, "commented out, not deleted"
    assert any("NELECT = 96" in n and "commented out" in n for n in s.notes)
    assert any("NUPDOWN = 2" in n and "commented out" in n for n in s.notes)
    # Given charge / multiplicity still overwrite the template's values in place
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp", charge=1), tpl)
    incar = Incar.from_str(s.files["INCAR"])
    assert incar["NELECT"] == str(electrons(nvt) - 1) and incar["NUPDOWN"] == "1"
    # --multiplicity 1 on a spin-polarised template fixes the moment at 0, with a note as QE gives
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp", multiplicity=1), tpl)
    assert Incar.from_str(s.files["INCAR"])["NUPDOWN"] == "0"
    assert any("NUPDOWN = 0 for --multiplicity 1" in n for n in s.notes)


def test_species_and_atom_arrays_are_commented_out(cfg, nvt, tmp_path):
    # The atoms are written sorted by element (O P Zn); an INCAR does not say which order its
    # arrays were written for, so they are commented out, as pymatgen drops them when it takes
    # an old INCAR (review 2026-11-22 D7-1)
    tpl = tmp_path / "INCAR"
    tpl.write_text("ISPIN = 2\nMAGMOM = 3*5 \\\n  100*0\nLDAU = .TRUE.\nLDAUTYPE = 2\nLDAUU = 4 0 0\n"
                   "LDAUL = 2 -1 -1\nLDAUJ = 0 0 0\nPOMASS = 65.38 30.97 16.00\nKSPACING = 0.5\n")
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl)
    incar = Incar.from_str(s.files["INCAR"])
    for key in ("MAGMOM", "LDAUU", "LDAUL", "LDAUJ", "POMASS"):
        assert key not in incar, key
    lines = s.files["INCAR"].splitlines()
    assert "# LDAUU = 4 0 0" in lines and "# MAGMOM = 3*5    100*0" in lines, "commented out, not deleted"
    # Left on without its U values, LDAU would run plain DFT labelled +U
    assert "LDAU" not in incar and "LDAUTYPE" not in incar and incar["ISPIN"] == "2"
    assert any("MAGMOM, LDAUU, LDAUL, LDAUJ, POMASS, LDAU, LDAUTYPE" in n and "O P Zn" in n
               and "no +U" in n for n in s.notes)
    # LDAU alone, with no arrays to lose, stays
    tpl.write_text("LDAU = .TRUE.\nKSPACING = 0.5\n")
    assert Incar.from_str(VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl).files["INCAR"])["LDAU"] == ".TRUE."


def test_switches_go_with_the_arrays_they_read(cfg, nvt, tmp_path):
    # Left on without its array, a switch runs with VASP's zero defaults under its own label:
    # MDALGO = 3 as NVE, I_CONSTRAINED_M with every moment pulled to zero (review of 2134a6f)
    tpl = tmp_path / "INCAR"
    tpl.write_text("IBRION = 0\nMDALGO = 3\nLANGEVIN_GAMMA = 10 10 10\nISPIN = 2\nI_CONSTRAINED_M = 1\n"
                   "LAMBDA = 10\nM_CONSTR = 300*0\nKSPACING = 0.5\n")
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl)
    incar = Incar.from_str(s.files["INCAR"])
    for key in ("MDALGO", "LANGEVIN_GAMMA", "I_CONSTRAINED_M", "LAMBDA", "M_CONSTR"):
        assert key not in incar, key
    assert "# MDALGO = 3" in s.files["INCAR"].splitlines()
    assert any("no Langevin thermostat, no constrained moments until then" in n for n in s.notes)
    # Another thermostat does not read LANGEVIN_GAMMA and stays
    tpl.write_text("IBRION = 0\nMDALGO = 2\nLANGEVIN_GAMMA = 10 10 10\nKSPACING = 0.5\n")
    assert Incar.from_str(VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl).files["INCAR"])["MDALGO"] == "2"


def test_d2_and_core_hole_species_are_commented_out(cfg, nvt, tmp_path):
    # VDW_C6 / VDW_R0 are per species, CLNT names one: kept, they land on another element after
    # the sort (review of 2134a6f). ICORELEVEL = 2 goes with CLNT, or the hole goes elsewhere
    tpl = tmp_path / "INCAR"
    tpl.write_text("IVDW = 1\nVDW_C6 = 10.8 7.84 0.7\nVDW_R0 = 1.56 1.70 1.34\nICORELEVEL = 2\nCLNT = 1\n"
                   "CLN = 2\nCLL = 1\nCLZ = 1\nKSPACING = 0.5\n")
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl)
    incar = Incar.from_str(s.files["INCAR"])
    for key in ("VDW_C6", "VDW_R0", "CLNT", "ICORELEVEL"):
        assert key not in incar, key
    assert incar["IVDW"] == "1", "D2 itself stays, with VASP's per-element defaults"
    assert any("VDW_C6, VDW_R0, CLNT, ICORELEVEL commented out" in n and "no core hole until then" in n
               for n in s.notes)
    # ICORELEVEL = 1 (initial state) reads no CLNT and stays
    tpl.write_text("ICORELEVEL = 1\nCLNT = 1\nKSPACING = 0.5\n")
    assert Incar.from_str(VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl).files["INCAR"])["ICORELEVEL"] == "1"


def test_incar_comment_out():
    incar = Incar.from_str("NELECT = 96  ! old system\nISPIN = 2; NUPDOWN = 2\n")
    incar.comment_out("nelect")
    incar.comment_out("NUPDOWN")
    assert incar.to_str() == "# NELECT = 96  ! old system\nISPIN = 2\n# NUPDOWN = 2\n"
    assert incar.keys() == ["ISPIN"]


def test_incar_line_continuation_and_quoted_semicolon():
    # review 2026-11-13 C6-4: a `\` continuation and a `;` inside quotes are INCAR syntax
    # (VASP wiki, INCAR page); the first was a parse error, the second split the value
    text = 'MAGMOM = 2*1.0 \\\n  2*-1.0\nSYSTEM = "a; b"; ENCUT = 500\n'
    incar = Incar.from_str(text)
    assert incar.keys() == ["MAGMOM", "SYSTEM", "ENCUT"]
    assert incar["MAGMOM"].split() == ["2*1.0", "2*-1.0"]
    assert incar["SYSTEM"] == '"a; b"' and incar["ENCUT"] == "500"
    assert incar.to_str() == text, "an untouched INCAR round-trips verbatim"
    del incar["ENCUT"]
    assert incar.to_str() == 'MAGMOM = 2*1.0 \\\n  2*-1.0\nSYSTEM = "a; b"\n'
    incar["MAGMOM"] = "4*0"
    assert incar.to_str().startswith("MAGMOM = 4*0\n"), incar.to_str()
    with pytest.raises(ferro.jobs.vasp.IncarError, match="ends inside"):
        Incar.from_str("MAGMOM = 1 \\\n")


def test_incar_continuation_edges():
    # review of C6-4: a blank line ends a continuation, `\ # comment` is no continuation,
    # and deleting the assignment a `\` led into leaves no dangling `\`
    assert Incar.from_str("A = 1 \\\n\nB = 2\n").keys() == ["A", "B"]
    incar = Incar.from_str("A = 1 \\ # up\nB = 2\nC = 3\n")
    assert incar.keys() == ["A", "B", "C"]
    # a `\` the line did not continue past is not part of the value
    for text in ["A = 1 \\\n\nB = 2\n", "A = 1 \\\n# c\nB = 2\n", "A = 1 \\ # up\n",
                 "A = 1 \\\n; B = 2\n"]:
        assert Incar.from_str(text)["A"] == "1", text
    # the blank before a trailing comment stays when one assignment of the line goes
    for comment_out in [False, True]:
        incar = Incar.from_str("A = 1 ; B = 2   # c\n")
        if comment_out:
            incar.comment_out("B")
        else:
            del incar["B"]
        assert incar.to_str().startswith("A = 1   # c\n"), (comment_out, incar.to_str())
    for text, key, left in [("A = 1 ; \\\nB = 2\n", "B", "A = 1\n"),
                            ("A = 1 ; \\\nB = 2\n", "A", "B = 2\n"),
                            ("A = 1 \\\n; B = 2\n", "B", "A = 1\n")]:
        incar = Incar.from_str(text)
        del incar[key]
        assert incar.to_str() == left, (text, key, incar.to_str())
        assert Incar.from_str(incar.to_str()).keys() == incar.keys()


def test_metagga_switches_algo(cfg, nvt, tmp_path):
    tpl = tmp_path / "INCAR"
    tpl.write_text(VaspGenerator.builtin_template("sp").replace("GGA = PE", "METAGGA = R2SCAN"))
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl)
    incar = Incar.from_str(s.files["INCAR"])
    assert (incar["ALGO"], incar["ISEARCH"]) == ("All", "1"), "meta-GGA 用 ALGO = All + ISEARCH = 1"
    assert any("METAGGA = R2SCAN" in n for n in s.notes)
    plain = Incar.from_str(VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp")).files["INCAR"])
    assert plain["ALGO"] == "Normal" and "ISEARCH" not in plain, "GGA 不动 ALGO"
    assert "NGXF" not in plain, "GGA 不写细网格"


def test_fine_grid_rule():
    # 与 make_vasp_label.py 同一规则：ENCUT 800、10 Å 立方 → 4·G_cut·L/2π = 92.25 → 96，2 倍 192
    assert fine_grid([[10, 0, 0], [0, 10, 0], [0, 0, 10]], 800, 2) == ([96, 96, 96], [192, 192, 192])
    assert fine_grid([[10, 0, 0], [0, 10, 0], [0, 0, 10]], 800, 3)[1] == [288, 288, 288]
    assert fine_grid([[10, 0, 0], [0, 10, 0], [0, 0, 10]], 800, 2.5)[1] == [240, 240, 240], "非整数倍向上取到 good size"
    # PREC = Normal：3·G_cut·L/2π = 69.2 → 70
    assert fine_grid([[10, 0, 0], [0, 10, 0], [0, 0, 10]], 800, 2, "Normal") == ([70, 70, 70], [140, 140, 140])
    # A grid that rounds to 0 is the smallest good size, 2; _good_size(0) used to loop for ever
    # (review 2026-12-10 F7-G1)
    assert fine_grid([[10, 0, 0], [0, 10, 0], [0, 0, 10]], 0.01, 2) == ([2, 2, 2], [4, 4, 4])


def test_a_tiny_template_encut_still_generates(cfg, nvt, tmp_path):
    """Review 2026-12-10 F7-G1: a positive ENCUT so small the coarse grid rounds to 0 hung."""
    tpl = tmp_path / "INCAR"
    tpl.write_text("ENCUT = 0.0001\nMETAGGA = R2SCAN\n")
    incar = Incar.from_str(VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl).files["INCAR"])
    assert incar["NGXF"] == "4"


def test_metagga_writes_fine_grid(cfg, nvt, tmp_path):
    tpl = tmp_path / "INCAR"
    r2scan = VaspGenerator.builtin_template("sp").replace("GGA = PE", "METAGGA = R2SCAN")
    tpl.write_text(r2scan + "ENCUT = 800\n")
    cell = ferro.sort_atoms(nvt.subset([0])).cell(0)
    for factor, expected in [(None, 2), (3, 3)]:
        s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp", fine_grid=factor), tpl)
        incar = Incar.from_str(s.files["INCAR"])
        assert [int(incar[k]) for k in ("NGXF", "NGYF", "NGZF")] == fine_grid(cell, 800, expected)[1]
    assert any("Zn present" in n for n in VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl).notes)
    tpl.write_text(r2scan + "NGXF = 100\nNGYF = 100\nNGZF = 100\n")
    kept = Incar.from_str(VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl).files["INCAR"])
    assert kept["NGXF"] == "100", "模板写了且未给 --fine-grid 就沿用"
    tpl.write_text(r2scan.replace("PREC = Accurate", "PREC = Normal") + "ENCUT = 800\n")
    normal = Incar.from_str(VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"), tpl).files["INCAR"])
    assert [int(normal[k]) for k in ("NGXF", "NGYF", "NGZF")] == fine_grid(cell, 800, 2, "Normal")[1], \
        "PREC 不是 Accurate 也照算，粗网格换 3/2·G_cut"
    s = VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp", fine_grid=2))
    assert "NGXF" in Incar.from_str(s.files["INCAR"]), "GGA 显式给了 --fine-grid 也照写"
    assert any("rarely needs" in n for n in s.notes), "并提示多半用不着"


def test_potcar_choice(cfg, nvt, tmp_path):
    (tmp_path / "c.toml").write_text(f'[vasp]\npotcar_dir = "{tmp_path / "pp"}"\n[vasp.potcar]\nO = "O_h"\n')
    s = VaspGenerator(config.load(tmp_path / "c.toml")).generate(nvt, 0, JobOptions("sp"))
    assert "PAW_PBE O_h" in s.files["POTCAR"], "配置里逐元素指定的变体"
    (tmp_path / "pp" / "Zn" / "POTCAR").unlink()
    with pytest.raises(JobError, match="no POTCAR for Zn"):
        VaspGenerator(cfg).generate(nvt, 0, JobOptions("sp"))
    with pytest.raises(config.ConfigError, match="potcar_dir is not set"):
        VaspGenerator(config.load(tmp_path / "none.toml")).generate(nvt, 0, JobOptions("sp"))


def test_export_then_read_back(cfg, tmp_path, monkeypatch):
    monkeypatch.setattr("sys.stdin.isatty", lambda: False)
    out = tmp_path / "tpl"
    assert cli.main(["job", "template", "-s", "vasp", "-t", "aimd", "-o", str(out), "--mkdir"]) == 0
    assert (out / "INCAR").read_text() == VaspGenerator.builtin_template("aimd"), "导出的就是内置模板"
    assert cli.main(["job", "template", "-s", "vasp", "-t", "aimd", "-o", str(out)]) == 1, "不覆盖"
    (out / "INCAR").write_text((out / "INCAR").read_text().replace("POTIM = 1.0", "POTIM = 0.5"))
    jobs_dir = tmp_path / "jobs"
    assert cli.main(["job", "-s", "vasp", "-t", "aimd", "-i", str(NVT), "--number", "2",
                     "--template", str(out / "INCAR"), "-o", str(jobs_dir), "--mkdir"]) == 0
    first = jobs_dir / "70Z30P00A_NVT_5_0000"
    assert "POTIM = 0.5" in (first / "INCAR").read_text(), "改过的模板读回"
    assert (first / "POTCAR").is_symlink() and (jobs_dir / "POTCAR").is_file()
