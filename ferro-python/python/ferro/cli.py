"""``ferro-py``：ferro 的 Python 命令行。子命令 ``job``、``conv``、``config``、``plot``、``doc``。

帮助页与 Rust 的 ``ferro`` 同为五段（用途 / Parameters / Output / Examples /
Full documentation），手写在各子命令旁；``tests/test_cli.py`` 核对帮助页与
argparse 的参数一致（同 ``ferro-cli`` 的 ``help_sync``）。
"""

import argparse
import glob
import math
import os
import sys
import warnings
from pathlib import Path

import ferro
from ferro import config

OVERVIEW = """\
ferro-py — the Python side of ferro

Usage:
  ferro-py <COMMAND> [OPTIONS]

Commands:
  job           Generate VASP / QE / CP2K inputs (sp, opt, aimd) from structures
  job template  Write a built-in template to edit and pass back with --template
  conv          Generate a convergence test (VASP / CP2K / QE cutoffs and grids)
  conv analyze  Compare its single points: energy, pressure, forces
  config init   Write a commented configuration template
  plot          Publication figures from ferro's csv products (gr, sq, msd, net...)
  doc           Read the manual (`ferro-py doc job vasp`)

Run `ferro-py <COMMAND> -h` for the parameters of one command.

Full documentation:  ferro-py doc"""

CONFIG_INIT_HELP = """\
ferro-py config init — Write a commented configuration template

  Writes the global configuration that ferro-py reads: where the POTCARs, the QE
  pseudopotentials, CP2K's data files and your own templates are. Every entry is
  commented out; uncomment the ones you use. An existing file is never overwritten
  without --force.

Parameters:
  -o, --output PATH   File to write   [$FERRO_CONFIG, else ~/.config/ferro/config.toml]
      --force         Overwrite an existing file
      --mkdir         Create -o's directory without asking
  -h, --help          This page

Output:
  The configuration file. The default location's directory is created if missing;
  a missing directory of an explicit -o is asked about (--mkdir when not interactive).

Examples:
  ferro-py config init
  ferro-py config init -o ~/hpc.toml --mkdir     # then: export FERRO_CONFIG=~/hpc.toml

Full documentation:  ferro-py doc config"""


JOB_HELP = """\
ferro-py job — Generate calculation inputs from structures

  Fills a template (a native input file of the program) with each structure and a
  few quantities: charge, multiplicity, k-point mesh, the element list of the
  pseudopotentials / basis sets, and for aimd the temperature, steps, time step and
  ensemble. Everything else stays as the template has it. Periodic systems only.

Parameters:
  -s, --software S      vasp | qe | cp2k  (required)
  -t, --task T          sp | opt | aimd  (required)
  -i, --input FILE      Structure file(s), any format ferro reads; quoted globs allowed
  -o, --output DIR      Directory receiving one sub-directory per job  (required)
      --template FILE   Template instead of the configured / built-in one
      --charge N        Total charge  [0]
      --multiplicity M  2S+1, checked against the electron count  [1 if even, 2 if odd]
      --kspacing K      k-point spacing in 1/Å, 2π included (as VASP KSPACING); a
                        mesh written in the template is kept  [per program, see manual]
      --temperature T   aimd: temperature in K  [the template's]
      --steps N         aimd: number of MD steps  [the template's]
      --timestep FS     aimd: time step in fs  [the template's]
      --ensemble E      aimd: nvt | npt_i | npt_f (npt_* CP2K only, with your own
                        template setting CUTOFF)  [the template's]
      --vary-cell       opt: relax the cell too; the template must set the cutoff
                        (vasp ENCUT, qe ecutwfc, cp2k CUTOFF in your own template)
                        [cell fixed]
      --fine-grid F     vasp: NGXF/NGYF/NGZF = F x NGX/NGY/NGZ  [2 with METAGGA, else
                        unset]; cp2k: USE_FINER_GRID on; qe: ignored (no separate grid)
      --start N         First frame to take  (0-based, inclusive)  [0]
      --end N           Last frame to take  (0-based, INCLUSIVE)  [last]
      --stride N        Take every Nth frame within [start, end]  [1]
      --number N        Take this many frames, spread evenly, both ends kept
      --format-in FMT   Read every -i as FMT, whatever its name: qe/in, vasp/poscar, ...
      --atom-style S    LAMMPS data input: atomic | charge | full  (required)
      --units U         Dump vx/fx units: real|metal, if no ITEM: UNITS
      --type-map M      Dump without element column: 1=Zr,2=O,...
      --mkdir           Create -o without asking
  -h, --help            This page

Output:
  DIR/<input name>/ for a single-structure file, DIR/<input name>_<frame>/ (frame
  0-based, 4 digits) for each frame taken from a trajectory. File names are fixed:
  INCAR POSCAR POTCAR (vasp: no KPOINTS, the mesh is INCAR's KSPACING, 0.5 1/Å
  unless --kspacing or the template sets it; PREC is the template's, Accurate in
  the built-in ones), pw.in (qe), cp2k.inp (cp2k). The lines printed under each
  job give its k-point mesh (and PREC for vasp). With several jobs the POTCAR is
  written once in DIR and linked as ../POTCAR; jobs that need different POTCARs
  are an error. All frames by default.

Examples:
  ferro-py job -s vasp -t sp -i POSCAR -o sp/
  ferro-py job -s cp2k -t aimd -i traj.lammpstrj --number 20 --temperature 1500 -o md/
  ferro-py job -s qe -t opt -i 'cifs/*.cif' --vary-cell --template my_relax.in -o relax/

Full documentation:  ferro-py doc job"""


JOB_TEMPLATE_HELP = """\
ferro-py job template — Write the built-in template of one job type, to edit

  The template is a native input file of the program. Its header lists what
  ferro-py rewrites in it and what it deliberately leaves out (parallel settings).
  Edit it, then pass it back with `ferro-py job --template FILE`.

Parameters:
  -s, --software S      vasp | qe | cp2k  (required)
  -t, --task T          sp | opt | aimd  (required)
  -o, --output DIR      Directory to write the template into  (required)
      --mkdir           Create -o without asking
  -h, --help            This page

Output:
  DIR/INCAR (vasp), DIR/pw.in (qe) or DIR/cp2k.inp (cp2k). An existing file is
  never overwritten.

Examples:
  ferro-py job template -s vasp -t aimd -o my_aimd/
  ferro-py job -s vasp -t aimd -i POSCAR --template my_aimd/INCAR -o md/

Full documentation:  ferro-py doc job"""


class UsageError(Exception):
    pass


def parse(parser, help_text, argv):
    """``-h`` 打印手写的五段帮助页；argparse 自带的帮助页关掉，免得两份并存。"""
    if "-h" in argv or "--help" in argv:
        print(help_text)
        raise SystemExit(0)
    return parser.parse_args(argv)


def new_parser(prog):
    parser = argparse.ArgumentParser(prog=prog, add_help=False)
    # `parse` answers -h before argparse runs; registered so that the help-sync test
    # (tests/test_cli.py) finds -h among the parser's options as on the help page
    parser.add_argument("-h", "--help", action="store_true")
    return parser


def ensure_dir(directory, mkdir):
    """同 ``ferro-cli/src/outpath.rs`` 的 ``ensure_dir``：缺目录先问，非交互须 ``--mkdir``。

    敲错的路径若被静默建出来，看上去就像一次成功的运行，所以要问；默认答「否」。
    """
    directory = Path(directory)
    if directory.exists():
        if not directory.is_dir():
            raise UsageError(f"-o '{directory}' exists and is not a directory")
        return
    if not mkdir:
        if not sys.stdin.isatty():
            raise UsageError(
                f"output directory '{directory}' does not exist, and there is no terminal "
                "to ask. Pass --mkdir to create it."
            )
        print(f"Directory '{directory}' does not exist. Create it? [y/N] ", end="", file=sys.stderr)
        sys.stderr.flush()
        if sys.stdin.readline().strip() not in ("y", "Y", "yes", "Yes"):
            raise UsageError(f"no output directory: '{directory}' was not created")
    directory.mkdir(parents=True)
    print(f"Created: {directory}")


def config_parser():
    p = new_parser("ferro-py config init")
    p.add_argument("-o", "--output")
    p.add_argument("--force", action="store_true")
    p.add_argument("--mkdir", action="store_true")
    return p


def run_config(argv):
    if not argv or argv[0] != "init":
        if argv and argv[0] not in ("-h", "--help"):
            raise UsageError(f"unknown config action '{argv[0]}'; the only one is `init`")
        print(CONFIG_INIT_HELP)
        return 0
    args = parse(config_parser(), CONFIG_INIT_HELP, argv[1:])
    if args.output is None:
        # 默认位置由程序定、不是用户敲的，没有敲错的可能，目录直接建
        path = config.init(force=args.force)
    else:
        ensure_dir(Path(args.output).parent, args.mkdir)
        path = config.init(args.output, force=args.force)
    print(f"Wrote: {path}")
    return 0


def nonneg_int(text):
    """argparse type for the frame selection: the binding takes unsigned numbers, so a
    negative one would otherwise surface as an OverflowError traceback."""
    value = int(text)
    if value < 0:
        raise argparse.ArgumentTypeError(f"{text} is negative; give a whole number >= 0")
    return value


def job_parser():
    # The input options (-i ... --mkdir) repeat in conv_parser. Two places, not merged (R6);
    # `plot` reads csv products, not structures, and takes none of the reading options
    p = new_parser("ferro-py job")
    p.add_argument("-s", "--software", required=True)
    p.add_argument("-t", "--task", required=True)
    p.add_argument("-i", "--input", nargs="+", required=True)
    p.add_argument("-o", "--output", required=True)
    p.add_argument("--template")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--multiplicity", type=int)
    p.add_argument("--kspacing", type=float)
    p.add_argument("--temperature", type=float)
    p.add_argument("--steps", type=int)
    p.add_argument("--timestep", type=float)
    p.add_argument("--ensemble")
    p.add_argument("--vary-cell", action="store_true")
    p.add_argument("--fine-grid", type=float)
    p.add_argument("--start", type=nonneg_int)
    p.add_argument("--end", type=nonneg_int)
    p.add_argument("--stride", type=nonneg_int)
    p.add_argument("--number", type=nonneg_int)
    p.add_argument("--format-in")
    p.add_argument("--atom-style")
    p.add_argument("--units")
    p.add_argument("--type-map")
    p.add_argument("--mkdir", action="store_true")
    return p


def parse_type_map(text):
    """``1=Zr,2=P`` → ``{1: "Zr", 2: "P"}``, the syntax of ``ferro``'s ``--type-map``.

    A second implementation of ``parse_type_map`` in ferro-cli ``args/common.rs``: the
    binding takes the mapping already parsed, and crossing into Rust for one argument is not
    worth it; kept apart on purpose, change both (R6, review 2026-10-30 A6-L10).
    """
    mapping = {}
    for item in text.split(","):
        t, sep, element = item.partition("=")
        if not sep:
            raise UsageError(f"--type-map: '{item}' is not TYPE=ELEMENT (e.g. 1=Zr,2=O)")
        try:
            t = int(t)
        except ValueError:
            raise UsageError(f"--type-map: type '{t}' is not a number") from None
        # the binding takes a u32, as the Rust CLI does: a negative type is not a type (it used
        # to escape as an OverflowError traceback, review R8-5, then was called "not a number")
        if not 0 <= t <= 0xFFFFFFFF:
            raise UsageError(f"--type-map: type {t} must be a whole number >= 0")
        if t in mapping:
            raise UsageError(f"--type-map: type {t} is given twice")
        mapping[t] = element.strip()
    return mapping


def expand_inputs(patterns):
    """Expand -i globs the shell did not (quoted); a name without wildcards is kept as given and
    a missing one is left for the reader to report.

    As ferro-cli ``batch.rs`` ``expand_with`` (review 2026-11-06 A8-1; change both): an existing
    path is taken literally before any globbing (``a[1].xyz`` is not the class ``a1.xyz``), and
    a file given twice (by pattern and by name, or ``x/../a``) is read once, with a note.
    """
    files, seen, duplicates = [], set(), 0
    for pattern in patterns:
        if any(c in pattern for c in "*?[") and not os.path.exists(pattern):
            found = sorted(glob.glob(pattern))
            if not found:
                raise UsageError(f"-i '{pattern}' matches no file")
        else:
            found = [pattern]
        for f in found:
            key = os.path.realpath(f)
            if key in seen:
                duplicates += 1
            else:
                seen.add(key)
                files.append(f)
    if duplicates:
        print(f"{PROGRAM}: FerroNote: {duplicates} duplicate input(s) skipped", file=sys.stderr)
    return files


def job_template_parser():
    p = new_parser("ferro-py job template")
    p.add_argument("-s", "--software", required=True)
    p.add_argument("-t", "--task", required=True)
    p.add_argument("-o", "--output", required=True)
    p.add_argument("--mkdir", action="store_true")
    return p


def find_generator(software):
    from ferro import jobs

    generator = jobs.GENERATORS.get(software)
    if generator is None:
        raise UsageError(f"unknown software '{software}'; one of {', '.join(jobs.GENERATORS)}")
    return generator


def run_job_template(argv):
    from ferro.jobs.base import JobOptions

    args = parse(job_template_parser(), JOB_TEMPLATE_HELP, argv)
    generator = find_generator(args.software)
    JobOptions(task=args.task).check()
    # 导出内置模板，不取用户模板目录里的：导出的是「通用设置」，用户在它上面改
    text = generator.builtin_template(args.task)
    ensure_dir(args.output, args.mkdir)
    path = Path(args.output) / generator.template_name
    if path.exists():
        raise UsageError(f"{path} already exists; it is never overwritten")
    path.write_text(text, encoding="utf-8")
    print(f"Wrote: {path}")
    return 0


def run_job(argv):
    from ferro.jobs.base import JobOptions, write_batch

    if not argv:
        print(JOB_HELP)
        return 0
    if argv[0] == "template":
        return run_job_template(argv[1:])
    args = parse(job_parser(), JOB_HELP, argv)
    # 参数错误在读第一个文件之前报
    generator = find_generator(args.software)
    options = JobOptions(
        task=args.task, charge=args.charge, multiplicity=args.multiplicity,
        kspacing=args.kspacing, temperature=args.temperature, steps=args.steps,
        timestep=args.timestep, ensemble=args.ensemble, vary_cell=args.vary_cell,
        fine_grid=args.fine_grid,
    )
    options.check()
    # The generator checks it too (the library needs it); called here before any trajectory
    # or pseudopotential is read. The same check, not a copy (review 2026-10-30 A6-M-4)
    generator.check_ensemble(args.ensemble)
    type_map = parse_type_map(args.type_map) if args.type_map else None
    check_read_args(args)
    files = expand_inputs(args.input)
    check_read_files(args, files, type_map)
    generator = generator(config.load())
    if args.template is None:
        generator.templates_dir()   # a bad [templates] dir fails before any structure is read

    built = []
    for f, structures in read_structures(files, args, type_map):
        for name, traj, i in structures:
            try:
                built.append((name, generator.generate(traj, i, options, args.template)))
            except (ValueError, ferro.FerroError) as e:
                raise UsageError(f"{f} frame {i}: {e}") from None
    # 先全部生成、再写：一个失败就什么都不写，不留半截的批次
    # -o is made only now: a failed read or generation leaves no empty directory behind
    ensure_dir(args.output, args.mkdir)
    report_batch(built, write_batch(built, args.output))
    return 0


def check_read_args(args):
    """The checks of `--units` / `--atom-style` / `--format-in` and the frame selection, before
    `-i` is expanded: a typo is named even when the glob matches nothing."""
    ferro._check_read_options(args.units, args.atom_style, args.format_in)
    ferro._check_selection(args.start, args.end, args.stride, args.number)


def check_read_files(args, files, type_map):
    """`--type-map` / `--atom-style` against every expanded file, before the first is read
    (review 2026-11-22 D7-5)."""
    ferro._check_read_options(args.units, args.atom_style, args.format_in, files, type_map, cli=True)


def read_structures(files, args, type_map):
    """Yields ``(file, [(job name, Trajectory, frame)])`` one -i file at a time; a
    single-structure file's job name has no frame number.

    A generator, so the caller generates a file's jobs before the next file is read and
    only one trajectory is held at a time (review R8-9: every trajectory, multi-GB
    dumps included, used to stay alive until the last job was built).
    """
    for f in files:
        traj = ferro.read(f, units=args.units, atom_style=args.atom_style, type_map=type_map,
                          format=args.format_in)
        yield f, [(Path(f).stem if len(traj) == 1 else f"{Path(f).stem}_{i:04d}", traj, i)
                  for i in traj.frame_indices(args.start, args.end, args.stride, args.number)]


def report_batch(built, paths):
    for (name, s), path in zip(built, paths):
        listing = " ".join(f"{f}->{os.readlink(path / f)}" if (path / f).is_symlink() else f for f in s.files)
        print(f"Wrote: {path}/  {listing}")
        for note in s.notes:
            print(f"{path}: FerroNote: {note}", file=sys.stderr)


CONV_HELP = """\
ferro-py conv — Generate a convergence test: one parameter, several values

  Writes the same single points for every value of one parameter, the rest taken
  from the sp template; `ferro-py conv analyze DIR` then compares them. For a
  meta-GGA, test VASP's fine grid first and ENCUT after.

Parameters:
  -s, --software S      vasp | cp2k | qe  (required)
      --scan P[=VALUES] The parameter and its values, START:STOP:STEP or a,b,c  (required)
                        vasp: encut [eV], fine-grid [x NG]
                        cp2k: cutoff [Ry], rel-cutoff [Ry], and the switches
                        finer-grid, accurate-xcint (off and on, no values)
                        qe: ecutwfc [Ry]
  -i, --input FILE      Structure file(s), any format ferro reads; quoted globs allowed
  -o, --output DIR      Directory receiving the test  (required)
      --template FILE   sp template instead of the configured / built-in one
      --charge N        Total charge  [0]
      --multiplicity M  2S+1, checked against the electron count  [1 if even, 2 if odd]
      --kspacing K      k-point spacing in 1/Å, 2π included  [per program]
      --fine-grid F     vasp: NGXF = F x NGX at every value  [2 with METAGGA]; cp2k:
                        USE_FINER_GRID on. Not with --scan fine-grid / finer-grid
      --start N         First frame to take  (0-based, inclusive)  [0]
      --end N           Last frame to take  (0-based, INCLUSIVE)  [last]
      --stride N        Take every Nth frame within [start, end]  [1]
      --number N        Take this many frames, spread evenly, both ends kept
      --format-in FMT   Read every -i as FMT, whatever its name: qe/in, vasp/poscar, ...
      --atom-style S    LAMMPS data input: atomic | charge | full  (required)
      --units U         Dump vx/fx units: real|metal, if no ITEM: UNITS
      --type-map M      Dump without element column: 1=Zr,2=O,...
      --mkdir           Create -o without asking
  -h, --help            This page

Output:
  DIR/<parameter>_<value>/<structure>/ per value and structure, laid out as
  `ferro-py job` does (one POTCAR in DIR, linked), and DIR/ferro-conv.json listing
  them for `conv analyze`.

Examples:
  ferro-py conv -s vasp --scan fine-grid=2,2.5,3,4 -i POSCAR --template r2scan/INCAR -o ng/
  ferro-py conv -s vasp --scan encut=500:900:100 -i traj.lammpstrj --number 3 -o encut/
  ferro-py conv -s cp2k --scan finer-grid -i POSCAR -o fg/
  ferro-py conv -s qe --scan ecutwfc=40:100:10 -i POSCAR -o ecut/

Full documentation:  ferro-py doc conv"""

CONV_ANALYZE_HELP = """\
ferro-py conv analyze — Compare the single points of a convergence test

  Reads every job's output (VASP OUTCAR / vasprun.xml; CP2K cp2k.out, *.out or
  *.log; QE pw.out or *.out) and compares each value with the reference, frame by
  frame: energy per atom, pressure, the largest per-atom force difference and the
  RMS over atoms of |F_i - F_i(ref)|. The thresholds only mark rows; they decide
  nothing.

Parameters:
  DIR                   Directory written by `ferro-py conv`  (required)
  -o, --output FILE     CSV to write  [DIR/conv_<parameter>.csv]
      --ref VALUE       Reference value  [the highest; on for a switch]
      --de X            Threshold |dE| in meV/atom  [1]
      --dp X            Threshold |dP| in kbar  [1]
      --df-rms X        Threshold force RMS in meV/Å  [5]
      --df-max X        Threshold largest force difference in meV/Å  [10]
  -h, --help            This page

Output:
  The CSV: one row per value and structure — value, structure, frame, status,
  n_atoms, energy_eV, dE_meV_atom, pressure_kbar, dP_kbar, dF_max_meV_A,
  dF_rms_meV_A, within (yes / no against the thresholds). The terminal shows the
  worst frame of each value and the first value within every threshold.

Examples:
  ferro-py conv analyze encut/
  ferro-py conv analyze ng/ --ref 4 --df-rms 2

Full documentation:  ferro-py doc conv"""


def conv_parser():
    # The input options repeat job_parser's; see there
    p = new_parser("ferro-py conv")
    p.add_argument("-s", "--software", required=True)
    p.add_argument("--scan", required=True)
    p.add_argument("-i", "--input", nargs="+", required=True)
    p.add_argument("-o", "--output", required=True)
    p.add_argument("--template")
    p.add_argument("--charge", type=int, default=0)
    p.add_argument("--multiplicity", type=int)
    p.add_argument("--kspacing", type=float)
    p.add_argument("--fine-grid", type=float)
    for name in ("--start", "--end", "--stride", "--number"):
        p.add_argument(name, type=nonneg_int)
    p.add_argument("--format-in")
    p.add_argument("--atom-style")
    p.add_argument("--units")
    p.add_argument("--type-map")
    p.add_argument("--mkdir", action="store_true")
    return p


def conv_analyze_parser():
    p = new_parser("ferro-py conv analyze")
    p.add_argument("dir")
    p.add_argument("-o", "--output")
    p.add_argument("--ref")
    for name in ("--de", "--dp", "--df-rms", "--df-max"):
        p.add_argument(name, type=float)
    return p


def run_conv(argv):
    import json

    from ferro.jobs import conv
    from ferro.jobs.base import JobError, JobOptions, write_batch

    if not argv:
        print(CONV_HELP)
        return 0
    if argv[0] == "analyze":
        return run_conv_analyze(argv[1:])
    args = parse(conv_parser(), CONV_HELP, argv)
    parameter, values = conv.parse_scan(args.software, args.scan)
    generator = find_generator(args.software)
    options = JobOptions(task="sp", charge=args.charge, multiplicity=args.multiplicity,
                         kspacing=args.kspacing, fine_grid=args.fine_grid)
    options.check()
    # cp2k 的 --fine-grid 无条件打开 USE_FINER_GRID，会把 finer-grid 扫描的 off 档也改成 on
    if parameter in ("fine-grid", "finer-grid") and args.fine_grid is not None:
        raise UsageError(f"--fine-grid and --scan {parameter} both set the fine grid; give one")
    type_map = parse_type_map(args.type_map) if args.type_map else None
    check_read_args(args)
    files = expand_inputs(args.input)
    check_read_files(args, files, type_map)
    generator = generator(config.load())
    if args.template is None:
        generator.templates_dir()   # a bad [templates] dir fails before any structure is read
    # One build per file, so only that file's trajectory is held (see read_structures)
    built, manifest, n_structures = [], None, 0
    for _, structures in read_structures(files, args, type_map):
        # ValueError / FerroError reach main, which prints them as it prints a UsageError
        jobs, part = conv.build(generator, args.software, parameter, values, structures, options,
                                args.template)
        built += jobs
        if manifest is None:
            manifest = part
        else:
            manifest["jobs"] += part["jobs"]
        n_structures += len(structures)
    # build lists value by value; per file that became file by file. A stable sort on the
    # value restores the one-call order (jobs and manifest entries are built in step)
    rank = {v: k for k, v in enumerate(values)}
    order = sorted(range(len(built)), key=lambda k: rank[manifest["jobs"][k]["value"]])
    built = [built[k] for k in order]
    manifest["jobs"] = [manifest["jobs"][k] for k in order]
    # -o is made only now, as in run_job
    ensure_dir(args.output, args.mkdir)
    # Refused before any job is written, as write_batch refuses its own paths
    path = Path(args.output) / conv.MANIFEST
    if path.is_dir():
        raise JobError(f"{path} is a directory, where a file goes; move it or give a new -o")
    report_batch(built, write_batch(built, args.output))
    path.write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")
    print(f"Wrote: {path}  ({len(values)} values x {n_structures} structures)")
    return 0


def _fixed(x, digits):
    return "" if math.isnan(x) else f"{x:.{digits}f}"


def run_conv_analyze(argv):
    import json

    from ferro.jobs import conv

    args = parse(conv_analyze_parser(), CONV_ANALYZE_HELP, argv)
    path = Path(args.dir) / conv.MANIFEST
    if not path.is_file():
        raise UsageError(f"{path} does not exist: DIR must be a directory written by `ferro-py conv`")
    manifest = json.loads(path.read_text(encoding="utf-8"))
    ref = args.ref
    if ref is not None and conv.SCANS[manifest["software"]][manifest["parameter"]].kind is float:
        try:
            ref = float(ref)
        except ValueError:
            raise UsageError(f"--ref {ref} is not a number") from None
    thresholds = {k: v for k, v in (("de", args.de), ("dp", args.dp), ("df_rms", args.df_rms),
                                    ("df_max", args.df_max)) if v is not None}
    rows, ref, notes = conv.compare(manifest, args.dir, ref, thresholds)
    for directory, note in notes:
        print(f"{Path(args.dir) / directory}: FerroNote: {note}", file=sys.stderr)
    limits = {**conv.THRESHOLDS, **thresholds}
    out = Path(args.output) if args.output else Path(args.dir) / f"conv_{manifest['parameter']}.csv"
    columns = list(rows[0])
    meta = [f"ferro-py conv analyze: {manifest['software']} {manifest['parameter']}"
            + (f" [{manifest['unit']}]" if manifest["unit"] else ""),
            f"reference: {conv.label(ref)}",
            f"thresholds (hints): |dE| <= {limits['de']:g} meV/atom, |dP| <= {limits['dp']:g} kbar, "
            f"dF_rms <= {limits['df_rms']:g} meV/A, dF_max <= {limits['df_max']:g} meV/A"]
    # The binding tells a column of numbers from one of strings
    ferro.write_table(str(out), [(c, [r[c] for r in rows]) for c in columns], meta)

    print(f"{manifest['parameter']} (reference {conv.label(ref)}), worst frame of each value:")
    print(f"  {'value':>10} {'frames':>7} {'dE meV/at':>10} {'dP kbar':>9} {'dF_max':>8} {'dF_rms':>8}  within")
    table = conv.summary(rows, manifest["values"])
    for s in table:
        print(f"  {s['value']:>10} {s['frames']:>7} {_fixed(s['dE'], 3):>10} {_fixed(s['dP'], 2):>9} "
              f"{_fixed(s['dF_max'], 1):>8} {_fixed(s['dF_rms'], 1):>8}  {'yes' if s['within'] else 'no'}")
    first = next((s["value"] for s in table if s["within"] and s["value"] != conv.label(ref)), None)
    print(f"First value within every threshold: {first}" if first else
          "No value below the reference is within every threshold")
    failed = [r for r in rows if r["status"] != "ok"]
    for r in failed:
        print(f"  {r['value']} {r['structure']}: {r['status']}")
    print(f"Wrote: {out}")
    return 1 if failed else 0


PLOT_HELP = """\
ferro-py plot — Publication figures from ferro's csv products

Usage:
  ferro-py plot <FIGURE> -i CSV... [OPTIONS]

Figures:
  gr            g(r) and CN(r) of `ferro traj gr`, one panel per csv
  sq            Neutron and X-ray S(Q) of `ferro traj sq`, one row per csv
  angle         P(θ) of `ferro traj angle`, one panel per csv
  msd           MSD(t) of `ferro traj msd` with the fitted D, one panel per csv
  net           Network figures of `ferro net`: qn | cn | bridge | linkmap

Run `ferro-py plot <FIGURE> -h` for the parameters of one figure.

Full documentation:  ferro-py doc plot"""

# The options every figure takes; each page below writes them through {PLOT_OPTS}
PLOT_OPTS = """\
  -i, --input CSV       Product(s) of ferro; quoted globs allowed  (required)
  -o, --output DIR      Directory for the figure and labels.csv  [current dir]
  -s, --suffix TAG      Last segment of the figure's name: <name>_<TAG>.pdf
      --mkdir           Create -o without asking"""

PLOT_OUTPUT = """\
  <name>.pdf (the figure), <name>.png (a preview) and <name>_data.csv (the numbers
  drawn, one row per point, to redraw it elsewhere). labels.csv in DIR, shared by all
  figures: display names, order and visibility of the inputs; written on the first
  run, new inputs appended. Needs matplotlib, pandas, scienceplots and LaTeX."""

PLOT_HELPS = {
    "gr": f"""\
ferro-py plot gr — g(r) and CN(r)

  One panel per csv, one curve per input of the ferro run, one colour per input in
  every panel: g(r) solid on the left axis, CN(r) dashed on the right. A csv holding
  more than one pair (gr_all.csv) is refused; rerun `ferro traj gr -a ... -b ...`.

Parameters:
{PLOT_OPTS}
  -h, --help            This page

Output:
  <name> = gr[_<TAG>].
{PLOT_OUTPUT}

Examples:
  ferro-py plot gr -i gr_P-O.csv gr_Al-O.csv -o figs
  ferro-py plot gr -i 'gr_*.csv' -o figs -s rdf

Full documentation:  ferro-py doc plot""",
    "sq": f"""\
ferro-py plot sq — Neutron and X-ray structure factors

  One row of two panels per csv: S^N(Q) on the left, S^X(Q) on the right, one curve
  per input. Only the two totals are drawn; the weighted partials stay in the csv.

Parameters:
{PLOT_OPTS}
  -h, --help            This page

Output:
  <name> = sq[_<TAG>].
{PLOT_OUTPUT}

Examples:
  ferro-py plot sq -i sq.csv -o figs

Full documentation:  ferro-py doc plot""",
    "angle": f"""\
ferro-py plot angle — Bond-angle distributions

  One panel per csv, one curve per input: P(θ). A csv holding more than one triplet
  is refused; select it with -a / -b / -c.

Parameters:
{PLOT_OPTS}
  -h, --help            This page

Output:
  <name> = angle[_<TAG>].
{PLOT_OUTPUT}

Examples:
  ferro-py plot angle -i angle_O-P-O.csv angle_O-Al-O.csv -o figs

Full documentation:  ferro-py doc plot""",
    "msd": f"""\
ferro-py plot msd — Mean square displacement and the fitted D

  One panel per csv, one curve per input. Inputs fitted with --fit-range get the fit
  line over the fit window and D ± its error in the legend; the fit is ferro's, read
  from the csv, not redone here.

Parameters:
{PLOT_OPTS}
      --components      Add the x / y / z components (they sum to the total)
      --loglog          Log-log axes and a slope-1 guide: the fit window should lie
                        on the diffusive, slope-1 part
  -h, --help            This page

Output:
  <name> = msd[_<TAG>].
{PLOT_OUTPUT}

Examples:
  ferro-py plot msd -i msd_all.csv msd_Zn.csv -o figs
  ferro-py plot msd -i msd_all.csv --loglog -o figs -s loglog

Full documentation:  ferro-py doc plot""",
    "net": f"""\
ferro-py plot net — Network topology of `ferro net`

  TABLE picks the figure: qn (network_qn.csv, Qn of each former), cn
  (network_coordination.csv, coordination of each element), bridge
  (network_linkage.csv, ligand species and former–former linkages), linkmap
  (network_linkage.csv, a map of the two ends' states per former pair). One stacked
  bar per input along the x axis; several csv stand side by side, named by their -s.

Parameters:
  TABLE                 qn | cn | bridge | linkmap  (required)
{PLOT_OPTS}
      --element E,...   cn: only these elements  [those with more than one CN]
  -h, --help            This page

Output:
  <name> = net_<TABLE>[_<TAG>].
{PLOT_OUTPUT}

Examples:
  ferro-py plot net qn -i network_qn.csv -o figs
  ferro-py plot net cn -i network_coordination.csv --element Al,Zn -o figs
  ferro-py plot net qn -i network_qn_CMD.csv network_qn_MLMD.csv -o figs
  ferro-py plot net linkmap -i network_linkage.csv -o figs

Full documentation:  ferro-py doc plot""",
}

# The same names as the keys of plot/net.py's RUN and NEEDS. Not imported from there:
# that module loads matplotlib, which run_plot imports only for the figure asked for
NET_TABLES = ("qn", "cn", "bridge", "linkmap")


def plot_parser(figure):
    p = new_parser(f"ferro-py plot {figure}")
    if figure == "net":
        p.add_argument("table", choices=NET_TABLES)
    p.add_argument("-i", "--input", nargs="+", required=True)
    p.add_argument("-o", "--output")
    p.add_argument("-s", "--suffix")
    p.add_argument("--mkdir", action="store_true")
    if figure == "msd":
        p.add_argument("--components", action="store_true")
        p.add_argument("--loglog", action="store_true")
    if figure == "net":
        p.add_argument("--element")
    return p


def run_plot(argv):
    import importlib

    if not argv or argv[0] in ("-h", "--help"):
        print(PLOT_HELP)
        return 0
    figure = argv[0]
    if figure not in PLOT_HELPS:
        raise UsageError(f"unknown figure '{figure}'; one of {', '.join(PLOT_HELPS)}")
    args = parse(plot_parser(figure), PLOT_HELPS[figure], argv[1:])
    # Only the cn figure is split by element; the other tables used to drop it in silence
    # (review 2026-10-30 A6-L8). Refused before any input is read
    if figure == "net" and args.element and args.table != "cn":
        raise UsageError(f"--element applies to the cn table only, not '{args.table}'")
    files = expand_inputs(args.input)
    extra = {}
    if figure == "msd":
        extra = {"components": args.components, "loglog": args.loglog}
    if figure == "net":
        elements = ([e.strip() for e in args.element.split(",") if e.strip()]
                    if args.element else args.element)
        extra = {"table": args.table, "elements": elements}
    if args.output is not None:
        ensure_dir(args.output, args.mkdir)
    module = importlib.import_module(f"ferro.plot.{figure}")
    print(f"Inputs: {len(files)} file(s)")
    for path in module.plot(files, outdir=args.output, suffix=args.suffix, **extra):
        print(f"Wrote: {path}")
    return 0


DOC_HELP = """\
ferro-py doc — Read the manual of ferro-py

  The manual pages of the ferro-py commands and the Python API, compiled into the
  package, so they are at hand on a cluster without the sources or the ferro
  binary. On a terminal the page is laid out for it and shown through $PAGER.

Parameters:
  TOPIC...              The page to read, named after the command (`job vasp`)
                        [none: list the pages]
  -h, --help            This page

Output:
  The page on stdout, through $PAGER (default `less -R`) on a terminal. Piped or
  redirected, the markdown source as written: `ferro-py doc job > job.md`.
  NO_COLOR=1 turns colours off. An unknown topic prints the list and exits 1.

Examples:
  ferro-py doc
  ferro-py doc job cp2k
  ferro-py doc conv > conv.md

Full documentation:  ferro-py doc"""


def doc_parser():
    p = new_parser("ferro-py doc")
    p.add_argument("topic", nargs="*")
    return p


def run_doc(argv):
    import subprocess

    from ferro._ferro import _doc_pages, _render_markdown

    # 主题解析、列表、分页器与 ferro-cli/src/doc.rs 两处相似，一边 Rust、一边 Python，
    # 按 R6 不合并（理由见 ferro-python/src/doc.rs 文件头）
    args = parse(doc_parser(), DOC_HELP, argv)
    pages = _doc_pages()
    width = max(len(topic) for topic, _, _ in pages)
    listing = "ferro-py doc — the manual of ferro-py\n\nTopics:\n" + "".join(
        f"  {topic:<{width}}  {source}\n" for topic, source, _ in pages) + "\nRead one with:\n  ferro-py doc job vasp\n"
    if not args.topic:
        print(listing, end="")
        return 0
    asked = " ".join(args.topic).lower()
    text = next((text for topic, _, text in pages if topic == asked), None)
    if text is None:
        # 猜错的主题名不该只说「没有」—— 列表就在手边，直接给出来
        print(f"no manual page for `{asked}`\n\n{listing}", end="", file=sys.stderr)
        return 1
    if not sys.stdout.isatty():
        sys.stdout.write(text)
        return 0
    rendered = _render_markdown(text)
    pager = os.environ.get("PAGER", "less -R").split()
    try:
        # 用户在读到末尾前按 q，communicate 自己吞掉 EPIPE
        subprocess.run(pager, input=rendered, text=True, check=False)
    except (OSError, IndexError):   # 分页器不存在，或 PAGER 为空
        sys.stdout.write(rendered)
    return 0


COMMANDS = {"config": run_config, "job": run_job, "conv": run_conv, "plot": run_plot, "doc": run_doc}

PROGRAM = "ferro-py"


def _show_warning(message, category, filename, lineno, file=None, line=None, _default=warnings.showwarning):
    """ferro's notices in the CLI's layout, `source[:line]: FerroWarning: detail`, on stderr.

    The same layout as the Rust CLI's `ferro-cli/src/report.rs`: two implementations of one
    format, too small to share across the language boundary. Any other warning keeps Python's.
    """
    if isinstance(message, (ferro.FerroWarning, ferro.FerroNote)):
        place = message.source if message.line is None else f"{message.source}:{message.line}"
        print(f"{place}: {category.__name__}: {message.detail}", file=sys.stderr if file is None else file)
    else:
        _default(message, category, filename, lineno, file, line)


def main(argv=None):
    warnings.showwarning = _show_warning
    argv = sys.argv[1:] if argv is None else argv
    if not argv or argv[0] in ("-h", "--help"):
        print(OVERVIEW)
        return 0
    command = COMMANDS.get(argv[0])
    try:
        if command is None:
            raise UsageError(f"unknown command '{argv[0]}'; run `ferro-py -h` for the list")
        return command(argv[1:])
    except (UsageError, ValueError, ferro.FerroError, OSError) as e:
        print(f"{PROGRAM}: FerroError: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
