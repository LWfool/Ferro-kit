"""VASP：INCAR 的解析、编辑与写回，以及 VASP 任务的生成器。

模板就是用户跑通过的 INCAR，所以写回要尽量保持原文：没被改的行原样输出（含注释、
对齐、空行），改过的键只换值、行尾注释留着，新加的键追加在末尾。
"""

import math
import re

import ferro
from ferro import config as _config
from ferro.jobs.base import DEFAULT_KSPACING, Generator, InputSet, JobError, kmesh, spin

# VASP 官方推荐的 PBE POTCAR（vasp.at wiki「Available pseudopotentials」，potpaw.64，
# 2026-10-16 查）。表里没有的元素用元素名本身；配置 [vasp.potcar] 逐元素覆盖
RECOMMENDED_POTCAR = {
    "Li": "Li_sv", "Na": "Na_pv", "K": "K_sv", "Ca": "Ca_sv", "Sc": "Sc_sv", "Ti": "Ti_sv",
    "V": "V_sv", "Cr": "Cr_pv", "Mn": "Mn_pv", "Fe": "Fe_pv", "Co": "Co_pv", "Ni": "Ni_pv",
    "Cu": "Cu_pv", "Ga": "Ga_d", "Ge": "Ge_d", "Rb": "Rb_sv", "Sr": "Sr_sv", "Y": "Y_sv",
    "Zr": "Zr_sv", "Nb": "Nb_sv", "Mo": "Mo_sv", "Tc": "Tc_pv", "Ru": "Ru_pv", "Rh": "Rh_pv",
    "In": "In_d", "Sn": "Sn_d", "Cs": "Cs_sv", "Ba": "Ba_sv", "Pr": "Pr_3", "Nd": "Nd_3",
    "Pm": "Pm_3", "Sm": "Sm_3", "Eu": "Eu_2", "Gd": "Gd_3", "Tb": "Tb_3", "Dy": "Dy_3",
    "Ho": "Ho_3", "Er": "Er_2", "Tm": "Tm_3", "Yb": "Yb_2", "Lu": "Lu_3", "Hf": "Hf_pv",
    "Ta": "Ta_pv", "W": "W_sv", "Tl": "Tl_d", "Pb": "Pb_d", "Bi": "Bi_d", "Po": "Po_d",
    "Fr": "Fr_sv", "Ra": "Ra_sv",
}

PARALLEL_KEYS = ("NCORE", "NPAR", "KPAR")
# Low / Medium / High are VASP 4.4 legacy settings (High also raises the default ENCUT to
# 1.3 x ENMAX, which the ENMAX-based fine grid would not see); Single / SingleN are special-purpose
PREC_VALUES = ("Normal", "Accurate")


class IncarError(ValueError):
    pass


def _split_comment(line):
    """引号外第一个 ``#`` 或 ``!`` 起是注释；返回 (代码, 注释)，注释含起始符。"""
    quoted = False
    for i, c in enumerate(line):
        if c == '"':
            quoted = not quoted
        elif c in "#!" and not quoted:
            return line[:i], line[i:]
    return line, ""


def _statements(code):
    """Code → [(start, statement)], split at each ``;`` outside double quotes (VASP allows
    several assignments on a line; a quoted value may hold a ``;``, review 2026-11-13 C6-4)."""
    out, start, quoted = [], 0, False
    for i, c in enumerate(code):
        if c == '"':
            quoted = not quoted
        elif c == ";" and not quoted:
            out.append((start, code[start:i]))
            start = i + 1
    out.append((start, code[start:]))
    return out


def _key(text):
    """The key of a statement's left side: a `\\` continuation in it is a blank."""
    return re.sub(r"\\[ \t]*\n", " ", text).strip().upper()


def _assignments(code):
    """Code → [(KEY in upper case, start and end index of the value)]."""
    out = []
    for start, part in _statements(code):
        if part.strip():
            if "=" not in part:
                raise IncarError(f"not a KEY = value assignment: '{part.strip()}'")
            key, _, value = part.partition("=")
            if not _key(key):
                raise IncarError(f"assignment without a key: '{part.strip()}'")
            v0 = start + len(key) + 1
            v0 += len(value) - len(value.lstrip())
            out.append((_key(key), v0, start + len(part.rstrip())))
    return out


# 与 cp2k.py 的 format_value 逐字相同，按 R6 两处不合：INCAR 与 CP2K 输入的值语法各自演化
def format_value(value):
    if isinstance(value, bool):
        return ".TRUE." if value else ".FALSE."
    if isinstance(value, (list, tuple)):
        return " ".join(format_value(v) for v in value)
    return str(value)


class Incar:
    """INCAR。键不分大小写；``incar["ENCUT"]`` 取原文值（字符串），赋值时按类型格式化。"""

    def __init__(self, lines):
        # Logical lines: a quoted value over several lines, or lines joined by a trailing `\`,
        # are one line here, the line breaks kept
        self._lines = lines
        self._index()

    @classmethod
    def from_str(cls, text):
        lines, pending = [], None
        for line in text.splitlines():
            pending = line if pending is None else pending + "\n" + line
            code, comment = _split_comment(pending)
            # VASP wiki (INCAR): a `\` at the line end continues it (review 2026-11-13 C6-4).
            # Only this physical line counts: a blank line ends the continuation, and a `\`
            # followed by a comment is not at the line end
            if code.count('"') % 2 or (not comment and code.rstrip(" \t").endswith("\\")):
                continue
            lines.append(pending)
            pending = None
        if pending is not None:
            raise IncarError("INCAR ends inside a quoted value or after a `\\` continuation")
        return cls(lines)

    def _index(self):
        self._where = {}
        for i, line in enumerate(self._lines):
            try:
                found = _assignments(_split_comment(line)[0])
            except IncarError as e:
                raise IncarError(f"INCAR line {i + 1}: {e}") from None
            for key, _, _ in found:
                if key in self._where:
                    raise IncarError(f"INCAR sets {key} twice")
                self._where[key] = i

    def keys(self):
        return list(self._where)

    def __contains__(self, key):
        return key.upper() in self._where

    def __getitem__(self, key):
        i = self._where[key.upper()]
        code = _split_comment(self._lines[i])[0]
        for k, a, b in _assignments(code):
            if k == key.upper():
                # the value as VASP reads it: a `\` continuation is a blank, and so is one
                # the line did not continue past (a blank line or comment after it)
                return re.sub(r"\\[ \t]*(\n|$)", " ", code[a:b]).strip()

    def get(self, key, default=None):
        return self[key] if key in self else default

    def __setitem__(self, key, value):
        key, text = key.upper(), format_value(value)
        if key not in self._where:
            self._lines.append(f"{key} = {text}")
        else:
            i = self._where[key]
            code, comment = _split_comment(self._lines[i])
            for k, a, b in _assignments(code):
                if k == key:
                    code = code[:a] + text + code[b:]
            self._lines[i] = code + comment
        self._index()

    def __delitem__(self, key):
        key = key.upper()
        i = self._where[key]
        code, comment = _split_comment(self._lines[i])
        parts = [p for _, p in _statements(code) if p.strip() and _key(p.split("=")[0]) != key]
        if parts:
            # a `\` that continued the line into the deleted assignment would dangle
            # the blank between code and a trailing comment stays as written
            gap = code[len(code.rstrip()):] if comment else ""
            code = re.sub(r"^[ \t]*\\[ \t]*\n", "", ";".join(parts))
            self._lines[i] = re.sub(r"[\s;\\]+$", "", code) + gap + comment
        else:
            del self._lines[i]   # the trailing comment is about this key, it goes too
        self._index()

    def comment_out(self, key):
        """``KEY = value`` becomes ``# KEY = value`` where it stood; returns the value.

        Alone on its line, the line is commented as a whole (its trailing comment kept);
        sharing a line, the assignment leaves it and the commented copy follows the line.
        """
        key = key.upper()
        i, value = self._where[key], self[key]
        n, comment = len(self._lines), _split_comment(self._lines[i])[1]
        del self[key]
        if len(self._lines) < n:
            self._lines.insert(i, f"# {key} = {value}" + (f"  {comment}" if comment else ""))
        else:
            self._lines.insert(i + 1, f"# {key} = {value}")
        self._index()
        return value

    def to_str(self):
        return "\n".join(self._lines) + "\n"


# ħ²/2mₑ [eV·Å²] as VASP itself has it: HSQDTM = RYTOEV·AUTOA² in constant.inc, with
# RYTOEV = 13.605826 and AUTOA = 0.529177249 (older than CODATA, kept by VASP on purpose).
# CODATA gives 3.80998, which puts a grid that sits right on a size boundary one step off
# VASP's own NGX. Only that prediction below uses it, so it stays here, not in units.rs
HBAR2_2M = 13.605826 * 0.529177249 ** 2


def _positive(incar, key):
    """The template's ``key`` as a positive finite number; a JobError otherwise.

    ENCUT = 0 sent _good_size(0) round forever and KSPACING = 0 raised ZeroDivisionError in
    kmesh; a negative or infinite KSPACING gave a silent 1 x 1 x 1 mesh (review 2026-12-10
    F7-G1, F7-G2).
    """
    try:
        value = float(incar[key])
    except ValueError:
        raise JobError(f"{key} = {incar[key]} is not a number") from None
    if not (math.isfinite(value) and value > 0):
        raise JobError(f"{key} = {incar[key]} must be a positive number")
    return value


def _good_size(m):
    """不小于 m 的最小偶数、且只含 2/3/5/7 因子（VASP 自己取的 FFT 尺寸）。"""
    # 0 divides by 2 for ever: a grid that rounds to 0 (a tiny ENCUT, a very short cell
    # vector) hung here. 2 is the smallest good size (review 2026-12-10 F7-G1)
    m = max(m, 2)
    while True:
        if m % 2 == 0:
            r = m
            for p in (2, 3, 5, 7):
                while r % p == 0:
                    r //= p
            if r == 1:
                return m
        m += 1


def fine_grid(cell, encut, factor, prec="Accurate"):
    """Coarse grid NGi (a good size) and fine grid NGiF = factor·NGi.

    The coarse grid covers a sphere of radius 2·G_cut (PREC = Accurate) or 3/2·G_cut (Normal),
    i.e. NGi = 4 (or 3)·G_cut·|a_i|/2π. Accurate follows the same rule as the user's
    ``make_vasp_label.py`` (which also caps the fine-grid spacing; here only the factor is used).
    """
    gcut = math.sqrt(encut / HBAR2_2M)
    k = 4 if prec.strip().upper() == "ACCURATE" else 3
    coarse = [_good_size(round(k * gcut * math.sqrt(sum(x * x for x in a)) / (2 * math.pi))) for a in cell]
    return coarse, [_good_size(math.ceil(factor * n)) for n in coarse]


def _potcar_field(text, name):
    """POTCAR 头部的 ``ZVAL = 4.000`` / ``ENMAX = 400.000``：取第一处。"""
    m = re.search(rf"\b{name}\s*=\s*([-\d.]+)", text)
    if m is None:
        raise JobError(f"no {name} in the POTCAR header")
    return float(m.group(1))


class VaspGenerator(Generator):
    program = "vasp"
    template_name = "INCAR"

    def potcar(self, element):
        """元素 → (POTCAR 文本, 所在路径)。变体：配置 > VASP 推荐 > 元素名本身。"""
        root = _config.require(self.config, "vasp", "potcar_dir")
        name = self.config["vasp"]["potcar"].get(element) or RECOMMENDED_POTCAR.get(element, element)
        path = root / name / "POTCAR"
        if not path.is_file():
            near = sorted(p.name for p in root.glob(f"{element}*") if (p / "POTCAR").is_file()
                          and re.fullmatch(rf"{element}(_.*)?", p.name))
            raise JobError(
                f"no POTCAR for {element}: {path} does not exist"
                + (f"; available: {', '.join(near)} (choose one in [vasp.potcar])" if near else "")
            )
        return path.read_text(encoding="utf-8", errors="replace"), path

    def build(self, one, options, template_text):
        incar = Incar.from_str(template_text)
        # A fixed basis under a varying cell gives Pulay stress: ENCUT must come from a
        # convergence test, no multiple is guessed for the user (user decision: the former
        # 1.3 x ENMAX was not enough)
        if options.vary_cell and "ENCUT" not in incar:
            raise JobError("--vary-cell needs ENCUT in the template (Pulay stress): find it with "
                           "`ferro-py conv -s vasp --scan encut=...` and write it there")
        # PREC sets the coarse-grid factor of the fine grid; abbreviations (Acc, A) are not
        # guessed and only Normal / Accurate are taken (user decisions)
        prec = incar.get("PREC", "Normal").strip()
        if prec.upper() not in (p.upper() for p in PREC_VALUES):
            raise JobError(f"PREC = {prec}: write PREC in full as {' or '.join(PREC_VALUES)}")
        elements = one.elements()   # after sort_atoms: the POSCAR's element order
        notes = []

        potcars = [self.potcar(e) for e in elements]
        zval = [_potcar_field(text, "ZVAL") for text, _ in potcars]
        enmax = max(_potcar_field(text, "ENMAX") for text, _ in potcars)
        notes.append("POTCAR: " + " ".join(str(p.parent.name) for _, p in potcars))

        self._metagga(incar, one, options, prec, enmax, notes)
        self._spin(incar, one, options, dict(zip(elements, zval)), notes)
        self._species_arrays(incar, elements, notes)
        self._kpoints(incar, one, options, prec, notes)
        self._motion(incar, options)

        if not any(k in incar for k in PARALLEL_KEYS):
            notes.append("no NCORE / NPAR / KPAR in the INCAR: add your machine's parallel settings")
        poscar = ferro.poscar_string(one, 0, " ".join(elements))
        return InputSet({"INCAR": incar.to_str(), "POSCAR": poscar,
                         "POTCAR": "".join(text for text, _ in potcars)},
                        shared={"POTCAR"}, notes=notes)

    def _metagga(self, incar, one, options, prec, enmax, notes):
        # meta-GGA (r2SCAN and the like) takes ALGO = All + ISEARCH = 1: Normal (Davidson)
        # converges poorly for meta-GGA; the user tested this pair in the r2SCAN labelling
        metagga = incar.get("METAGGA", "").strip().upper()
        is_metagga = metagga not in ("", "NONE", "--")
        if is_metagga:
            if incar.get("ALGO", "").strip().upper() != "ALL" or incar.get("ISEARCH", "").strip() != "1":
                incar["ALGO"] = "All"
                incar["ISEARCH"] = 1
                notes.append(f"METAGGA = {metagga}: ALGO = All, ISEARCH = 1")
        # meta-GGA's egg-box noise is sensitive to the fine grid: NGXF/NGYF/NGZF are written
        # (a template that sets them, with no --fine-grid, keeps its own). A GGA with --fine-grid
        # gets them too, with a note that it rarely needs them
        if options.fine_grid is not None or (is_metagga and "NGXF" not in incar):
            factor = options.fine_grid if options.fine_grid is not None else 2
            encut = _positive(incar, "ENCUT") if "ENCUT" in incar else enmax
            coarse, fine = fine_grid(one.cell(0), encut, factor, prec)
            for key, n in zip(("NGXF", "NGYF", "NGZF"), fine):
                incar[key] = n
            notes.append(f"fine grid {factor:g} x NG {coarse} (PREC {prec}) -> NGXF/NGYF/NGZF {fine}"
                         + (" (Zn present: a factor of 3 may be needed)" if "Zn" in one.elements() and factor < 3 else ""))
            if not is_metagga:
                notes.append("no METAGGA: a GGA rarely needs an explicit fine grid")

    def _spin(self, incar, one, options, zval, notes):
        n_valence, mult, spin_note = spin(one.symbols(0), zval, options)
        # A template's NELECT / NUPDOWN belong to the system it was tested on: left in,
        # they override the count and multiplicity reported below (review R8-1).
        # Commented out rather than deleted (user's choice), so the INCAR still shows them
        if options.charge:
            incar["NELECT"] = f"{n_valence - options.charge:g}"
        elif "NELECT" in incar:
            old = incar.comment_out("NELECT")
            notes.append(f"template NELECT = {old} commented out: neutral structure, VASP counts the electrons")
        if mult > 1:
            incar["ISPIN"] = 2
            incar["NUPDOWN"] = mult - 1
        elif options.multiplicity is not None and incar.get("ISPIN", "1").strip() == "2":
            incar["NUPDOWN"] = 0
            notes.append("ISPIN = 2 kept from the template, NUPDOWN = 0 for --multiplicity 1")
        elif "NUPDOWN" in incar:
            old = incar.comment_out("NUPDOWN")
            notes.append(f"template NUPDOWN = {old} commented out: multiplicity 1, the moment relaxes "
                         "in the SCF (give --multiplicity to fix it)")
        notes.append(spin_note)

    def _species_arrays(self, incar, elements, notes):
        # Arrays over the POSCAR's species (LDAU*, RWIGS, LANGEVIN_GAMMA, POMASS, ROPT, VCA, QUAD_EFG,
        # NGYROMAG, VDW_C6, VDW_R0), a species number (CLNT) or arrays over the atoms (MAGMOM,
        # M_CONSTR) follow an order the INCAR does not record, and the
        # atoms are sorted by element: commented out as _spin does NELECT, as pymatgen drops them from an
        # old INCAR (review 2026-11-22 D7-1)
        arrays = [k for k in ("MAGMOM", "M_CONSTR", "LDAUU", "LDAUL", "LDAUJ", "RWIGS", "LANGEVIN_GAMMA",
                              "POMASS", "ROPT", "VCA", "QUAD_EFG", "NGYROMAG", "VDW_C6", "VDW_R0", "CLNT")
                  if k in incar]
        # A switch left on without the array it reads runs with VASP's defaults under its own label
        # (LDAU as plain DFT; MDALGO = 3 with every LANGEVIN_GAMMA 0, i.e. NVE; I_CONSTRAINED_M
        # with M_CONSTR 0, pulling every moment to zero; ICORELEVEL = 2 with the hole on another
        # species): it goes with them (review of 2134a6f)
        lost = []
        if any(k.startswith("LDAU") for k in arrays):
            arrays += [k for k in ("LDAU", "LDAUTYPE") if k in incar]
            lost.append("+U")
        if "LANGEVIN_GAMMA" in arrays and incar.get("MDALGO", "").strip() == "3":
            arrays.append("MDALGO")
            lost.append("Langevin thermostat")
        if "M_CONSTR" in arrays:
            arrays += [k for k in ("I_CONSTRAINED_M", "LAMBDA") if k in incar]
            lost.append("constrained moments")
        if "CLNT" in arrays and incar.get("ICORELEVEL", "").strip() == "2":
            arrays.append("ICORELEVEL")
            lost.append("core hole")
        for key in arrays:
            incar.comment_out(key)
        if arrays:
            notes.append(f"template {', '.join(arrays)} commented out: written for an element order the "
                         f"INCAR does not record; write them again for this POSCAR's order {' '.join(elements)} "
                         "(MAGMOM and M_CONSTR per atom, in that order)"
                         + (f"; no {', no '.join(lost)} until then" if lost else ""))

    def _kpoints(self, incar, one, options, prec, notes):
        if options.kspacing is not None:
            incar["KSPACING"] = options.kspacing
        elif "KSPACING" not in incar:
            incar["KSPACING"] = DEFAULT_KSPACING
        spacing = _positive(incar, "KSPACING")
        mesh = kmesh(one.cell(0), spacing)
        notes.append(f"PREC {prec}, KSPACING {spacing:g} -> mesh {' x '.join(map(str, mesh))}"
                     + (" (Gamma only: vasp_gam can run it)" if mesh == [1, 1, 1] else ""))

    def _motion(self, incar, options):
        if options.vary_cell:
            incar["ISIF"] = 3
        if options.task == "aimd":
            if options.temperature is not None:
                incar["TEBEG"] = f"{options.temperature:g}"
                if "TEEND" in incar:
                    incar["TEEND"] = f"{options.temperature:g}"
            if options.steps is not None:
                incar["NSW"] = options.steps
            if options.timestep is not None:
                incar["POTIM"] = f"{options.timestep:g}"
