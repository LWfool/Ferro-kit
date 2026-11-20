"""ferro.jobs 依赖的 Rust 侧接口：读入映射、选帧、排序、结构块字符串、namelist。

只用仓库 tests/ 下的 fixture（examples/ 不进 git，CI 上没有）。
"""

import pytest

import ferro

from conftest import FIXTURES, NVT


def dump_without_element_column(tmp_path):
    """把 NVT fixture 的 element 列删掉，记下原文的 类型号 → 元素。"""
    out, mapping = [], {}
    for line in NVT.read_text().splitlines():
        parts = line.split()
        if line.startswith("ITEM: ATOMS"):
            out.append("ITEM: ATOMS id type x y z")
        elif not line.startswith("ITEM") and len(parts) == 6:
            mapping[int(parts[1])] = parts[2]
            out.append(" ".join(parts[:2] + parts[3:]))
        else:
            out.append(line)
    path = tmp_path / "noelem.lammpstrj"
    path.write_text("\n".join(out) + "\n")
    return path, mapping


def test_type_map_matches_element_column(tmp_path, nvt):
    path, mapping = dump_without_element_column(tmp_path)
    assert set(ferro.read(str(path)).symbols(0)) == {f"X{t}" for t in mapping}, "无映射时是占位符"
    mapped = ferro.read(str(path), type_map=mapping)
    for i in range(len(nvt)):
        assert mapped.symbols(i) == nvt.symbols(i), f"第 {i} 帧映射结果应与 element 列相同"
    with pytest.raises(RuntimeError, match="missing from the type map"):
        ferro.read(str(path), type_map={1: "P"})
    with pytest.raises(RuntimeError, match="LAMMPS dump input only"):
        ferro.read(str(FIXTURES / "cp2k_sp_v61.out"), type_map={1: "P"})


def test_frame_indices_follow_convert(nvt):
    assert nvt.frame_indices() == [0, 1, 2, 3, 4], "默认全部帧"
    assert nvt.frame_indices(number=3) == [0, 2, 4], "number 均匀取、两端都取"
    assert nvt.frame_indices(start=1, stride=2) == [1, 3]
    assert nvt.frame_indices(start=1, end=3) == [1, 2, 3], "end 是闭区间"
    for bad in [dict(stride=2, number=2), dict(stride=0), dict(number=0), dict(start=3, end=1),
                dict(start=9)]:
        with pytest.raises(RuntimeError):
            nvt.frame_indices(**bad)


def test_subset_pbc_and_sort(nvt):
    sub = nvt.subset([4, 0])
    assert len(sub) == 2 and sub.positions(0) == nvt.positions(4), "按给定顺序取帧"
    with pytest.raises(IndexError):
        nvt.subset([5])
    assert nvt.pbc(0) == (True, True, True)
    s = ferro.sort_atoms(nvt.subset([0])).symbols(0)
    blocks = [e for i, e in enumerate(s) if i == 0 or s[i - 1] != e]
    assert blocks == ["O", "P", "Zn"], f"应按原子序数成块：{blocks}"


def test_poscar_string_equals_write_poscar(tmp_path, nvt):
    one = nvt.subset([0])
    ferro.write(one, str(tmp_path / "POSCAR"), format="vasp")
    written = (tmp_path / "POSCAR").read_text().splitlines()
    text = ferro.poscar_string(one, comment="test").splitlines()
    assert text[0] == "test"
    assert text[1:] == written[1:], "除首行注释外应与 write_poscar 逐行相同"


def test_a_negative_frame_is_an_index_error(nvt):
    """A negative frame number is an IndexError like one past the end; it was pyo3's
    OverflowError, and it does not count from the end (review 2026-11-13 C6-9)."""
    for call in (
        lambda: nvt.positions(-1),
        lambda: nvt.energy(-1),
        lambda: nvt.subset([0, -1]),
        lambda: ferro.poscar_string(nvt, frame=-1),
        lambda: nvt.positions(nvt.n_frames()),
    ):
        with pytest.raises(IndexError, match="numbered from 0"):
            call()


def test_structure_text_takes_the_frame_keyword(nvt):
    """The frame number is `frame=`, as on Trajectory's accessors (review 2026-11-13 C7-8)."""
    one = nvt.subset([1])
    assert ferro.poscar_string(nvt, frame=1) != ferro.poscar_string(nvt), "frame= must pick a frame"
    assert ferro.poscar_string(nvt, frame=1) == ferro.poscar_string(one)
    assert ferro.cp2k_structure_sections(nvt, frame=1) == ferro.cp2k_structure_sections(one)
    pseudos = {e: f"{e}.UPF" for e in nvt.elements()}
    assert ferro.qe_structure_cards(nvt, pseudos, frame=1) == ferro.qe_structure_cards(one, pseudos)
    for call in (
        lambda: ferro.poscar_string(nvt, frame_index=1),
        lambda: ferro.qe_structure_cards(nvt, pseudos, frame_index=1),
        lambda: ferro.cp2k_structure_sections(nvt, frame_index=1),
    ):
        with pytest.raises(TypeError):
            call()


def test_qe_cards_and_namelists_round_trip(tmp_path, nvt):
    one = ferro.sort_atoms(nvt.subset([0]))
    with pytest.raises(RuntimeError, match="no pseudopotential given"):
        ferro.qe_structure_cards(one, {"O": "O.UPF"})
    named = ferro.qe_structure_cards(one, {e: f"{e}.pbe.UPF" for e in one.elements()})
    assert [n for n, _ in named] == ["ATOMIC_SPECIES", "CELL_PARAMETERS", "ATOMIC_POSITIONS"]
    cards = "\n".join(text for _, text in named)
    namelists = [("control", [("calculation", "'scf'")]),
                 ("system", [("ibrav", "0"), ("nat", str(one.n_atoms())), ("ntyp", "3")])]
    path = tmp_path / "pw.in"
    path.write_text(ferro.write_namelists(namelists) + cards)
    back = ferro.read(str(path))
    assert back.symbols(0) == one.symbols(0)
    # Positions are written relative to the cell origin (the fixture's LAMMPS lo), so they read
    # back shifted by one vector, the same for every atom
    shift = [[a - b for a, b in zip(p, q)] for p, q in zip(back.positions(0), one.positions(0))]
    assert max(abs(s[k] - shift[0][k]) for s in shift for k in range(3)) < 1e-9
    assert max(abs(x) for x in shift[0]) > 1, "the fixture's origin is not 0, so the shift shows"
    parsed, rest = ferro.parse_qe_input_parts(path.read_text())
    assert parsed == namelists, "writing back and splitting again gives the same namelists"
    assert rest.strip() == cards.strip()


def test_one_line_namelist_keeps_quoted_slash():
    parsed, rest = ferro.parse_qe_input_parts(
        "&CONTROL calculation='md', pseudo_dir='./pp/' /\nK_POINTS gamma\n")
    assert parsed == [("control", [("calculation", "'md'"), ("pseudo_dir", "'./pp/'")])]
    assert rest == "K_POINTS gamma"


def test_cp2k_sections_round_trip(tmp_path, nvt):
    one = nvt.subset([0])
    path = tmp_path / "cp2k.inp"
    path.write_text("&FORCE_EVAL\n&SUBSYS\n" + ferro.cp2k_structure_sections(one)
                    + "&END SUBSYS\n&END FORCE_EVAL\n")
    back = ferro.read(str(path))
    assert back.symbols(0) == one.symbols(0)
    cell = [abs(a - b) for r, s in zip(back.cell(0), one.cell(0)) for a, b in zip(r, s)]
    assert max(cell) < 1e-9
