"""Quantum ESPRESSO：pw.x 输入的解析、编辑与写回。

namelist 的解析与写出调 Rust（``ferro.parse_qe_input_parts`` / ``ferro.write_namelists``），
与 ``ferro.read`` 读 QE 结构是同一份代码，语法只实现一次。namelist 内的注释不保留；
卡片部分按行原样保留（含注释），只有被替换的卡片才重写。
"""

import re
from typing import NamedTuple

import ferro
from ferro import config as _config
from ferro.jobs.base import DEFAULT_KSPACING, Generator, InputSet, JobError, kmesh, spin

# The Rydberg atomic time unit [fs], pw.x's unit of dt: 2 · AU_SEC of QE's constants.f90
# (AU_SEC = 2.4188843265857e-17 s). QE's unit, so it lives here, not in ferro's units.rs
RY_TIME_FS = 0.048377686531714

# pw.x 的全部卡片名（INPUT_PW）。卡片在 Rust reader 里另有按名查找（readers/qe.rs
# find_card），那里只为读结构定位三张卡片，这里为编辑切出全部卡片，用途不同，不合并
CARDS = (
    "ATOMIC_SPECIES", "ATOMIC_POSITIONS", "K_POINTS", "ADDITIONAL_K_POINTS",
    "CELL_PARAMETERS", "CONSTRAINTS", "OCCUPATIONS", "ATOMIC_VELOCITIES",
    "ATOMIC_FORCES", "SOLVENTS", "HUBBARD",
)


# Namelist arrays over the species of ATOMIC_SPECIES, as (position of the species among the
# subscripts, number of subscripts) (INPUT_PW of pw.x 7.5; Hubbard_U / J0 / alpha have moved
# to the HUBBARD card, which names species by label and needs no renumbering)
SPECIES_INDEXED = {
    "system": {"starting_charge": (0, 1), "starting_magnetization": (0, 1), "hubbard_occ": (0, 2),
               "hubbard_beta": (0, 1), "starting_ns_eigenvalue": (2, 3), "angle1": (0, 1),
               "angle2": (0, 1), "london_c6": (0, 1), "london_rvdw": (0, 1)},
    "ions": {"nhgrp": (0, 1), "fnhscl": (0, 1)},
    "rism": {"solute_lj": (0, 1), "solute_epsilon": (0, 1), "solute_sigma": (0, 1)},
}


class QeInputError(ValueError):
    pass


def format_value(value):
    """Python 值 → Fortran namelist 值：bool → ``.true.``，str 加单引号。"""
    if isinstance(value, bool):
        return ".true." if value else ".false."
    if isinstance(value, str):
        if "'" in value:
            raise QeInputError(f"a namelist string cannot hold a single quote: {value!r}")
        return f"'{value}'"
    if isinstance(value, (int, float)):
        return repr(value)
    raise QeInputError(f"cannot write {value!r} as a namelist value")


def unquote(raw):
    """原文值去掉引号（``'scf'`` → ``scf``）；不带引号的原样返回。"""
    raw = raw.strip()
    if len(raw) >= 2 and raw[0] == raw[-1] and raw[0] in "'\"":
        return raw[1:-1]
    return raw


def _split_cards(text):
    """卡片部分 → (卡片之前的行, [[卡片名, 卡片行...]])。"""
    head, cards = [], []
    for line in text.splitlines():
        word = line.split()[0].upper() if line.split() else ""
        if word in CARDS:
            cards.append([word, line])
        elif cards:
            cards[-1].append(line)
        else:
            head.append(line)
    return head, cards


class QeInput:
    """pw.x 输入。namelist 名与键都不分大小写，取值是原文（``'scf'``、``.true.``）。"""

    def __init__(self, namelists, head, cards):
        self.namelists = namelists  # {名小写: {键小写: 原文值}}，保持顺序
        self.head = head            # 第一张卡片之前、namelist 之外的行（多为注释）
        self._cards = cards

    @classmethod
    def from_str(cls, text):
        # The parser's refusal stays a FerroError, as every Rust call's does (review 2026-11-06 A7-10)
        parsed, rest = ferro.parse_qe_input_parts(text)
        namelists = {}
        for name, entries in parsed:
            if name in namelists:
                raise QeInputError(f"namelist &{name.upper()} appears twice")
            namelists[name] = dict(entries)
        head, cards = _split_cards(rest)
        return cls(namelists, head, cards)

    def get(self, namelist, key, default=None):
        return self.namelists.get(namelist.lower(), {}).get(key.lower(), default)

    def set(self, namelist, key, value):
        """设一项；namelist 不存在就在末尾新建。``value`` 按 Python 类型写成 Fortran。"""
        self.namelists.setdefault(namelist.lower(), {})[key.lower()] = format_value(value)

    def delete(self, namelist, key):
        self.namelists.get(namelist.lower(), {}).pop(key.lower(), None)

    def card(self, name):
        """一张卡片的原文（首行起，含尾随空行与注释）；没有返回 None。"""
        for c in self._cards:
            if c[0] == name.upper():
                return "\n".join(c[1:])
        return None

    def set_card(self, name, text):
        """替换一张卡片（``text`` 从卡片首行起）；没有就追加到末尾。"""
        name = name.upper()
        lines = text.rstrip("\n").splitlines() + [""]
        if lines[0].split()[0].upper() != name:
            raise QeInputError(f"card text must start with {name}")
        for c in self._cards:
            if c[0] == name:
                c[1:] = lines
                return
        self._cards.append([name] + lines)

    def to_str(self):
        out = ferro.write_namelists([(n, list(e.items())) for n, e in self.namelists.items()])
        body = self.head + [line for c in self._cards for line in c[1:]]
        while body and not body[0].strip():
            body.pop(0)
        return out + "\n" + "\n".join(body).rstrip("\n") + "\n"


# ── 生成器 ───────────────────────────────────────────────────────────────────

def _fortran_float(text):
    """``6.000000000000000E+000`` / ``1.0d-8`` → float；空串为 0。"""
    return float(text.strip().lower().replace("d", "e")) if text.strip() else 0.0


class UpfHeader(NamedTuple):
    """What ferro-py reads of a UPF header: cutoffs in Ry, 0 when not given; kind ``NC`` /
    ``US`` / ``PAW``, ``""`` when not given."""
    element: str
    z_valence: float
    wfc_cutoff: float
    rho_cutoff: float
    kind: str


class Pseudo(NamedTuple):
    """The UPF chosen for an element: its file name and what its header says."""
    file: str
    z_valence: float
    wfc_cutoff: float
    rho_cutoff: float
    kind: str


def upf_header(path):
    """UPF header -> ``UpfHeader``.

    UPF v2 是 ``<PP_HEADER element="O" z_valence="6.0" wfc_cutoff=… rho_cutoff=…/>``；
    v1 是 ``<PP_HEADER>`` 块里按行的「值  说明」。只读文件开头，UPF 可达数 MB。
    """
    with open(path, encoding="utf-8", errors="replace") as f:
        head = f.read(65536)
    m = re.search(r"<PP_HEADER\b([^>]*)>", head, re.S)
    if m and "=" in m.group(1):
        attrs = {k: v.strip() for k, v in re.findall(r'(\w+)\s*=\s*"([^"]*)"', m.group(1))}
        numbers = [_fortran_float(attrs.get(k, "")) for k in ("z_valence", "wfc_cutoff", "rho_cutoff")]
        return UpfHeader(attrs.get("element", ""), *numbers, _upf_kind(attrs.get("pseudo_type", "")))
    block = head.split("<PP_HEADER>", 1)[1].split("</PP_HEADER>", 1)[0] if "<PP_HEADER>" in head else ""
    element, z, wfc, rho, kind = "", 0.0, 0.0, 0.0, ""
    for line in block.splitlines():
        words = line.split()
        text = line.lower()
        if text.rstrip().endswith("element") and words:
            element = words[0]
        elif "z valence" in text and words:
            z = _fortran_float(words[0])
        elif "suggested cutoff" in text and len(words) >= 2:
            wfc, rho = (_fortran_float(w) for w in words[:2])
        elif text.rstrip().endswith("pseudopotential") and words:
            kind = _upf_kind(words[0])
    return UpfHeader(element, z, wfc, rho, kind)


def _upf_kind(pseudo_type):
    """UPF ``pseudo_type`` -> ``NC`` / ``US`` / ``PAW``, or ``""`` when not given or not known."""
    t = pseudo_type.strip().upper()
    return {"NC": "NC", "SL": "NC", "US": "US", "USPP": "US", "PAW": "PAW"}.get(t, "")


def _renumber_species(qe, elements):
    """Renumber the template's species-indexed keys (``SPECIES_INDEXED``) from the order of its
    own ATOMIC_SPECIES card to ``elements``, the order ferro-py writes the species in; returns notes.

    The atoms are sorted by (Z, symbol), so a template's ``starting_magnetization(1)`` would
    otherwise fall on whatever element comes first (review 2026-11-22 D7-1).
    """
    keys = [(nl, key) for nl, names in SPECIES_INDEXED.items()
            for key in qe.namelists.get(nl, {}) if key.split("(")[0] in names]
    if not keys:
        return [], []
    card = qe.card("ATOMIC_SPECIES")
    if card is None:
        raise JobError(f"{keys[0][1]} counts the species of ATOMIC_SPECIES, and the template has "
                       "no ATOMIC_SPECIES card: write the card the key was written for, ferro-py "
                       "renumbers the key to the species order it writes")
    old = [line.split()[0] for line in card.splitlines()[1:]
           if line.split() and not line.lstrip().startswith(("!", "#"))]
    # pw.x reads a chemical-symbol label case-insensitively (`zn`, `FE`)
    old = [w.capitalize() if re.fullmatch(r"[A-Za-z]{1,2}", w) else w for w in old]
    dropped, moved = [], []
    for nl, names in SPECIES_INDEXED.items():
        entries = qe.namelists.get(nl)
        if not entries:
            continue
        renumbered = {}
        for key, value in entries.items():
            name, _, index = key.partition("(")
            if name not in names:
                renumbered[key] = value
                continue
            # A whole array or a list from one index on (`angle1(1) = 0, 90`, `2*0.5`) spans species
            words = re.split(r"[\s,]+", re.sub(r"'[^']*'|\"[^\"]*\"", "s", value).strip())
            if not index or len(words) > 1 or "*" in value:
                raise JobError(f"&{nl.upper()} {key} = {value}: write one value per species index, "
                               f"as {name}(1) = ...; ferro-py renumbers each to the species order it writes")
            at, count = names[name]
            if not re.fullmatch(r"\d+(,\d+)*\)", index) or index.count(",") + 1 != count:
                raise JobError(f"&{nl.upper()} {key}: {name} takes {count} whole-number subscript(s)")
            # Subscripts as numbers, so `(1)` and `(01)` are found to be the same entry below
            index = [str(int(x)) for x in index.rstrip(")").split(",")]
            i = int(index[at])
            if not 1 <= i <= len(old):
                raise JobError(f"&{nl.upper()} {key}: species {i} of a template ATOMIC_SPECIES card "
                               f"with {len(old)} species")
            label = old[i - 1]
            if label not in elements:
                # An element this structure lacks has nothing to apply to (one Fe-O template for
                # an Fe-free glass); a label that is not an element symbol (Fe1 / Fe2 sublattices)
                # cannot be told apart from one ferro-py writes for one species per element
                if re.fullmatch(r"[A-Z][a-z]?", label):
                    dropped.append(key)
                    continue
                raise JobError(f"&{nl.upper()} {key}: species {i} of the template is {label}, "
                               f"not an element of this structure ({' '.join(elements)}); ferro-py "
                               "writes one species per element, named by its symbol")
            index[at] = str(elements.index(label) + 1)
            new = f"{name}({','.join(index)})"
            if new in renumbered:
                raise JobError(f"&{nl.upper()} {key}: a second entry for {new} after renumbering")
            renumbered[new] = value
            if index[at] != str(i):
                moved.append(f"{key} -> {new}")
        qe.namelists[nl] = renumbered
    notes = []
    if moved:
        notes.append(f"{', '.join(moved)}: renumbered from the template's species order "
                     f"({' '.join(old)}) to {' '.join(elements)}")
    if dropped:
        notes.append(f"{', '.join(dropped)}: removed, for an element of the template this structure "
                     "does not have")
    missing = [e for e in elements if e not in old]
    if missing:
        notes.append(f"{', '.join(missing)}: not in the template's ATOMIC_SPECIES, its species-indexed "
                     "keys are left to pw.x's defaults")
    return notes, dropped


class QeGenerator(Generator):
    program = "qe"
    template_name = "pw.in"
    npt_note = " (vc-md has no thermostat)"

    def pseudos(self, elements):
        """Element -> ``Pseudo``, indexing every UPF in pseudo_dir by the element its header names."""
        root = _config.require(self.config, "qe", "pseudo_dir")
        if not root.is_dir():
            raise JobError(f"[qe] pseudo_dir {root} is not a directory")
        index, unknown = {}, []
        for path in sorted(p for p in root.iterdir() if p.suffix.lower() == ".upf"):
            element, *numbers = upf_header(path)
            if not element:
                name = re.match(r"[A-Za-z][a-z]?", path.name)
                if name is None:
                    # Neither the header nor the name gives the element: no element can use the file,
                    # and it must not stop the jobs of the others. Named if an element finds none
                    unknown.append(path.name)
                    continue
                element = name.group(0).capitalize()
            index.setdefault(element, []).append(Pseudo(path.name, *numbers))
        chosen = {}
        for e in elements:
            wanted = self.config["qe"]["pseudos"].get(e)
            found = index.get(e, [])
            if wanted is not None:
                match = [x for x in found if x.file == wanted]
                if not match:
                    raise JobError(f"[qe.pseudos] {e} = {wanted}: no such UPF for {e} in {root}")
                chosen[e] = match[0]
            elif len(found) == 1:
                chosen[e] = found[0]
            else:
                raise JobError(
                    f"{len(found) or 'no'} UPF files for {e} in {root}"
                    + (f" ({', '.join(x.file for x in found)}): choose one in [qe.pseudos]" if found else "")
                    + (f"; skipped, element unknown: {', '.join(unknown)}" if unknown and not found else ""))
            if chosen[e].z_valence <= 0:
                raise JobError(f"{chosen[e].file}: no z_valence in its PP_HEADER")
        return root, chosen

    def build(self, one, options, template_text):
        qe = QeInput.from_str(template_text)
        qe.head = []   # the template's header comments are for whoever edits the template, not for pw.in
        # A fixed basis under a varying cell gives Pulay stress: the cutoff comes from a
        # convergence test, not from the UPF suggestion (user decision, as VASP's ENCUT)
        if options.vary_cell and qe.get("system", "ecutwfc") is None:
            raise JobError("--vary-cell needs ecutwfc in the template (Pulay stress): find it with "
                           "`ferro-py conv -s qe --scan ecutwfc=...` and write it there")
        notes = []
        elements = one.elements()
        species_notes, dropped = _renumber_species(qe, elements)
        notes += species_notes
        root, chosen = self.pseudos(elements)
        notes.append("UPF: " + ", ".join(f"{e} {p.file}" for e, p in chosen.items()))

        qe.set("control", "pseudo_dir", str(root) + "/")
        qe.set("system", "nat", one.n_atoms())
        qe.set("system", "ntyp", len(elements))
        # The cell always comes from CELL_PARAMETERS: with ibrav != 0 pw.x ignores that card, and
        # the template's ibrav / celldm would set another cell without a word; the structure is
        # among the quantities ferro-py writes
        qe.set("system", "ibrav", 0)
        for key in list(qe.namelists.get("system", {})):
            if re.fullmatch(r"celldm(\(.*\))?|a|b|c|cosab|cosac|cosbc", key):
                qe.delete("system", key)
        self._cutoffs(qe, options, chosen, notes)
        self._spin(qe, one, options, chosen, dropped, notes)
        for name, card in ferro.qe_structure_cards(one, {e: p.file for e, p in chosen.items()}):
            qe.set_card(name, card)
        self._kpoints(qe, one, options, notes)
        self._motion(qe, options, notes)
        notes.append("parallel settings are not in pw.in: add your machine's to the run command (-nk, -nd)")
        return InputSet({"pw.in": qe.to_str()}, notes=notes)

    def _cutoffs(self, qe, options, chosen, notes):
        if qe.get("system", "ecutwfc") is None:
            suggested = max(p.wfc_cutoff for p in chosen.values())
            if suggested <= 0:
                raise JobError("the UPF headers suggest no ecutwfc: write ecutwfc in the template")
            qe.set("system", "ecutwfc", suggested)
            notes.append(f"ecutwfc = {suggested:g} Ry (largest UPF suggestion)")
        wfc = _fortran_float(qe.get("system", "ecutwfc"))
        # pw.x set_cutoff (7.3.1): only ecutrho <= ecutwfc is an errore, < 4 x ecutwfc is an infomsg
        # and runs, but the density |psi|^2 needs 4 times the cutoff. A template's value is used as
        # written, with a note; otherwise the largest UPF suggestion, raised to 4 x ecutwfc (pw.x's
        # own default without ecutrho) when it is short or absent. One straight branch per case:
        # the note no longer depends on being the last one (review 2026-11-06 A7-3)
        if qe.get("system", "ecutrho") is not None:
            rho = _fortran_float(qe.get("system", "ecutrho"))
            if rho <= wfc:
                raise JobError(f"ecutrho must exceed ecutwfc (pw.x stops): {rho:g} <= {wfc:g} Ry")
            if rho < 4 * wfc:
                notes.append(f"ecutrho {rho:g} Ry is below 4 x ecutwfc = {4 * wfc:g} Ry (pw.x only warns)")
        elif options.fixed_dual:
            # A cutoff scan moves both cutoffs together at a fixed dual, as SSSP does: 4 for
            # norm-conserving, 8 once any US / PAW (or unlabelled) potential is in. The single-point
            # rule below floors ecutrho at the UPF suggestion, which held the low steps of a scan
            # fixed and moved only the high ones (review 2026-11-10 B7-2)
            dual = 4 if all(p.kind == "NC" for p in chosen.values()) else 8
            qe.set("system", "ecutrho", dual * wfc)
            notes.append(f"ecutrho = {dual * wfc:g} Ry ({dual} x ecutwfc, fixed for the scan)")
        else:
            suggested = max(p.rho_cutoff for p in chosen.values())
            if suggested > 0 and suggested >= 4 * wfc:
                qe.set("system", "ecutrho", suggested)
                notes.append(f"ecutrho = {suggested:g} Ry (largest UPF suggestion)")
            else:
                qe.set("system", "ecutrho", 4 * wfc)
                why = "the UPF headers suggest none" if suggested <= 0 \
                    else f"the largest UPF suggestion is {suggested:g}"
                notes.append(f"ecutrho = {4 * wfc:g} Ry (4 x ecutwfc; {why})")

    def _spin(self, qe, one, options, chosen, dropped, notes):
        _, mult, spin_note = spin(one.symbols(0), {e: p.z_valence for e, p in chosen.items()}, options)
        qe.set("system", "tot_charge", options.charge)
        if mult > 1:
            qe.set("system", "nspin", 2)
            qe.set("system", "tot_magnetization", mult - 1)
        elif options.multiplicity is not None and qe.get("system", "nspin") == "2":
            # The template asks for spin polarisation, the command line for a singlet: the total
            # moment is fixed at 0, keeping both
            qe.set("system", "tot_magnetization", 0)
            notes.append("nspin = 2 kept from the template, tot_magnetization = 0 for --multiplicity 1")
        elif qe.get("system", "tot_magnetization") is not None:
            # A template's value belongs to the system it was tested on and would fix another
            # multiplicity than the one reported below (review 2026-10-30 H7, as VASP's NUPDOWN in
            # R8-1). Removed: the namelists are rewritten, so a comment would not survive
            old = qe.get("system", "tot_magnetization")
            qe.delete("system", "tot_magnetization")
            notes.append(f"template tot_magnetization = {old} removed: multiplicity 1, the moment relaxes "
                         "in the SCF (give --multiplicity to fix it)")
        # pw.x stops on nspin = 2 with neither a fixed nor a starting moment (input.f90 iosys,
        # "some starting_magnetization MUST be set"; fixed occupations are exempt)
        if (qe.get("system", "nspin") == "2" and qe.get("system", "tot_magnetization") is None
                and not any(k.startswith("starting_magnetization") for k in qe.namelists.get("system", {}))
                and unquote(qe.get("system", "occupations", "")).lower() != "from_input"):
            raise JobError("nspin = 2 with no tot_magnetization and no starting_magnetization: pw.x stops "
                           "(\"some starting_magnetization MUST be set\"). Give --multiplicity (1 fixes the "
                           "moment at 0), or set starting_magnetization(i) in the template with the "
                           "ATOMIC_SPECIES card that numbers its species"
                           + "".join(f"; {k} was removed, for an element this structure does not have"
                                     for k in dropped if k.startswith("starting_magnetization")))
        notes.append(spin_note)

    def _kpoints(self, qe, one, options, notes):
        if options.kspacing is not None or qe.card("K_POINTS") is None:
            spacing = options.kspacing if options.kspacing is not None else DEFAULT_KSPACING
            mesh = kmesh(one.cell(0), spacing)
            qe.set_card("K_POINTS", "K_POINTS automatic\n  " + " ".join(map(str, mesh)) + "  0 0 0")
            notes.append(f"kspacing {spacing:g} -> mesh {' x '.join(map(str, mesh))}")
        else:
            notes.append("K_POINTS: kept as written in the template")
        if options.fine_grid is not None:
            notes.append("--fine-grid ignored: pw.x has no separate fine grid (the dense grid follows ecutrho)")

    def _motion(self, qe, options, notes):
        if options.vary_cell:
            qe.set("control", "calculation", "vc-relax")
            if "cell" not in qe.namelists:
                qe.set("cell", "cell_dynamics", "bfgs")
                qe.set("cell", "press_conv_thr", 0.5)
        if options.task == "aimd":
            if options.temperature is not None:
                qe.set("ions", "tempw", options.temperature)
            if options.steps is not None:
                qe.set("control", "nstep", options.steps)
            if options.timestep is not None:
                qe.set("control", "dt", round(options.timestep / RY_TIME_FS, 4))
                # SVR's time constant nraise counts steps: a new dt makes the thermostat faster or slower
                if unquote(qe.get("ions", "ion_temperature", "")).lower() == "svr":
                    raw = qe.get("ions", "nraise", "1")
                    try:
                        nraise = int(raw)
                    except ValueError:
                        raise JobError(f"&IONS nraise = {raw} in the template is not a whole number of steps") from None
                    notes.append(f"SVR time constant nraise = {nraise} steps = {nraise * options.timestep:g} fs "
                                 "at this timestep (nraise counts steps, not time)")
