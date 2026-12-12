//! The rich help pages, printed when a command is typed without `-i`.
//!
//! One layout for every page: the option in columns 2–25, its description from column
//! 26, and a default, when there is one, as `[x]` right-aligned to column 78. The
//! options every trajectory command shares are written once, in [`COMMON_OPTS`]; a
//! page names it as `{COMMON_OPTS}` and `main.rs::help_sync` checks the pages against
//! clap — every option named, every `[x]` equal to clap's default.

/// The reader options of every command that reads a trajectory file.
macro_rules! read_opts {
    () => {
        "      --format-in FMT     Read as this format, not by name: qe/in, vasp/outcar,
                          ... (`ferro convert` lists them)
      --atom-style S      LAMMPS data input: atomic | charge | full (required)
      --units U           Dump vx/fx units: real|metal, if no ITEM: UNITS
      --type-map M        Dump without element column: 1=Zr,2=O,..."
    };
}

/// `read_opts!` as a value, for `convert`, `info` and `build supercell` / `vacuum` / `merge`.
pub const READ_OPTS: &str = read_opts!();

/// `-o / -s / --mkdir` of the commands that take `OutArgs` or the same three flags
/// (`build`, `map chg-sdf`): one wording, which the build pages had let drift
/// ("every" / "the product name", review 2026-10-30 A5-L2).
/// A macro, as `read_opts!`, so `COMMON_OPTS` can `concat!` it (review 2026-11-06 D15).
macro_rules! out_opts {
    () => {
        "  -o, --output DIR        Output directory                       [current dir]
  -s, --suffix SUFFIX     Batch tag, the last segment of every product name
      --mkdir             Create -o without asking (needed with no terminal)"
    };
}

pub const OUT_OPTS: &str = out_opts!();

/// The options of `CommonArgs`, shared by `traj`, `map` and `net`.
pub const COMMON_OPTS: &str = concat!(
    "  -i, --input  FILE...    Input trajectory file(s); globs allowed (quote them)
",
    out_opts!(),
    "
      --last-n N          Use only the last N frames
      --ncore  N          Parallel threads                         [all cores]
",
    read_opts!(),
    "\n  -h, --help              Short parameter table"
);

/// One rich help page: the subcommand it belongs to and the function that prints it.
pub struct Page {
    /// The subcommand path, `["traj", "gr"]`
    pub path: &'static [&'static str],
    /// The function's name, for main.rs's help_sync test, which reads the page's text from
    /// this file's source
    #[cfg(test)]
    pub name: &'static str,
    pub print: fn(),
}

/// One `PAGES` entry: the function is written once and is both the name the test reads and
/// the page printed, so the two cannot drift (as doc.rs's `page!`, review 2026-12-09 E6-10).
macro_rules! page {
    ([$($step:literal),+], $print:ident) => {
        Page { path: &[$($step),+], #[cfg(test)] name: stringify!($print), print: $print }
    };
}

/// Every rich help page, by subcommand path. main.rs dispatches through it and its
/// help_sync test checks it: one table where each command's `print_help` and the test used
/// to keep their own, the test checking only its copy (review 2026-12-10 F6-4).
pub const PAGES: &[Page] = &[
    page!(["traj", "gr"], print_gr),
    page!(["traj", "sq"], print_sq),
    page!(["traj", "msd"], print_msd),
    page!(["traj", "angle"], print_angle),
    page!(["traj", "vacf"], print_vacf),
    page!(["traj", "rotcorr"], print_rotcorr),
    page!(["traj", "vanhove"], print_vanhove),
    page!(["traj", "bondlife"], print_bondlife),
    page!(["map", "density"], print_cube_density),
    page!(["map", "velocity"], print_cube_velocity),
    page!(["map", "force"], print_cube_force),
    page!(["map", "radius"], print_cube_radius),
    page!(["map", "sdf"], print_cube_sdf),
    page!(["map", "chg-sdf"], print_cube_chg_sdf),
    page!(["convert"], print_convert),
    page!(["info"], print_info),
    page!(["bader"], print_bader),
    page!(["net"], print_net),
    page!(["dataset", "collect"], print_dataset_collect),
    page!(["dataset", "filter"], print_dataset_filter),
    page!(["dataset", "merge"], print_dataset_merge),
    page!(["build", "supercell"], print_build_supercell),
    page!(["build", "vacuum"], print_build_vacuum),
    page!(["build", "merge"], print_build_merge),
    page!(["build", "box"], print_build_box),
];

/// Prints the page of the subcommand at `path`.
pub fn show_page(path: &[&str]) {
    let page = PAGES.iter().find(|p| p.path == path)
        .unwrap_or_else(|| panic!("no help page for `ferro {}`", path.join(" ")));
    (page.print)();
}

/// `ferro convert` with no `-i`: the read/write format matrix.
pub fn print_convert() {
    outln!(
        r#"ferro convert — Structure / trajectory format conversion

  Reads one file and writes it into a directory in the format --format-out
  names. The input format comes from the file name, or from --format-in.

Parameters:
  -i, --input  FILE       Input file
  -o, --output DIR        Output directory, created if missing
      --format-out EXT    Format to write (required): see the table below
  -s, --suffix SUFFIX     Batch tag, the last segment of the product name
      --start  N          First frame to take (0-based, inclusive)         [0]
      --end    N          Last frame to take (0-based, INCLUSIVE)       [last]
      --stride N          Take every Nth frame within [start, end]         [1]
  -N, --number N          Take this many frames, spread evenly, both ends kept
      --drop-partial      Leave out a charge / magnetic-moment column only some
                          atoms carry (an error otherwise; never written as 0)
{READ_OPTS}
  -h, --help              Short parameter table (this page adds the formats)

{}

Output:
  DIR/<input>[_<SUFFIX>].<EXT>, overwritten if present (noted). A format that
  holds one structure (cif, vasp, data) gives one file per frame,
  numbered by the ORIGINAL frame index: DIR/traj_0002.cif; the index follows
  -s, DIR/traj_700K_0002.cif. A single frame selected is not numbered.

Examples:
  ferro convert -i input.cif -o . --format-out vasp
  ferro convert -i traj.dump -o sub --format-out extxyz --start 100 --end 199
  ferro convert -i pw.txt -o . --format-in qe/in --format-out cif
  ferro convert -i traj.dump -o cifs --format-out cif --stride 10

Full documentation:  ferro doc convert"#,
        crate::io_dispatch::supported_formats()
    );
}

/// `ferro info` with no `-i`: what the summary reports.
pub fn print_info() {
    outln!(
        r#"ferro info — Structure / trajectory summary

  Frame count, composition, cell parameters, volume and mass density.
  Reads every format `ferro convert` reads (run `ferro convert` for the list).

Parameters:
  -i, --input  FILE       Input file (format: --format-in, name or content)
{READ_OPTS}
  -h, --help              Short parameter table

Output:
  stdout only, for the FIRST and the LAST frame: atoms + composition, cell
  a b c / alpha beta gamma, volume, density (g/cm³), per-axis PBC flags, and
  whether energy / forces / velocities are present

Examples:
  ferro info -i input.xyz
  ferro info -i traj.lammpstrj

Full documentation:  ferro doc info"#
    );
}

/// `ferro bader` with no `-i`: methods and outputs.
pub fn print_bader() {
    outln!(
        r#"ferro bader — Bader charge partitioning from a DFT charge density

  Partitions the charge density into atomic basins along its zero-flux surfaces
  and reports the charge and volume of each.

Parameters:
  -i, --input  FILE       Charge density file; .cube is Gaussian / QE pp.x,
                          anything else is read as a VASP CHGCAR
  -m, --method NAME       ongrid | neargrid | offgrid | weight; read "Known
                          issues" in `ferro doc bader` first        [neargrid]
  -r, --refine INT        Edge refinement: -1 auto, -2 single pass, N passes
                                                                          [-1]
  -v, --vacval FLOAT      Vacuum density threshold [e/Å³]               [1e-3]
  -o, --output DIR        Where the reports go     [the input's own directory]
  -s, --suffix SUFFIX     Batch tag, the last segment of every report name
      --mkdir             Create -o without asking (needed with no terminal)
  -h, --help              Short parameter table

Output:
  bader_ACF_<stem>.dat  bader_BCF_<stem>.dat  bader_AVF_<stem>.dat (after
  Henkelman's), written NEXT TO THE INPUT, not in the current directory; -o
  collects them elsewhere

Examples:
  ferro bader -i CHGCAR --refine 0
  ferro bader -i CHGCAR --method neargrid --refine 3 --vacval 1e-4
  ferro bader -i run1/CHGCAR -o reports -s weight --mkdir

Full documentation:  ferro doc bader"#
    );
}

/// Top-level `ferro` help: the command families, grouped by what they produce.
pub fn print_overview() {
    outln!(
        r#"ferro — Computational Chemistry Toolkit  v{}

Usage:
  ferro <GROUP> <COMMAND> [OPTIONS]
  ferro <GROUP>                    list that group's commands
  ferro <GROUP> <COMMAND>          show that command's parameters

Trajectory analysis      one stacked csv per run, `file` as a column
  traj gr        Radial distribution g(r) + coordination number CN(r)
  traj sq        Structure factor S(q)
  traj msd       Mean square displacement + self-diffusion D
  traj angle     Bond angle distribution P(theta)
  traj vacf      Velocity autocorrelation + Green-Kubo diffusion
  traj rotcorr   Rotational correlation C2(t) / C1(t)
  traj vanhove   Van Hove self-correlation Gs(r,tau)
  traj bondlife  Bond lifetimes + bond formation / breaking per frame

Spatial maps             one .cube grid file per input — no summary table
  map density | velocity | force | radius | sdf | chg-sdf

Topology & charges
  net            Structural composition, Qn speciation, ligand types,
                 coordination numbers, bridge connectivity;
                 --export-traj also writes the classified trajectory
  bader          Bader charge partitioning (ACF/BCF/AVF reports)

Structure I/O
  convert        Format conversion — run it bare for the read/write matrix
  info           Atoms, cell, volume, density (g/cm³) of a structure/trajectory

Structure building       one structure file per command, in the input's format
  build supercell   Replicate a cell, given or sized by atoms / spacing
  build vacuum      Add a vacuum layer along one lattice vector
  build merge       Stack two structures with a gap between them
  build box         Pack molecules at random into a box of given density

Machine-learning datasets
  dataset collect   AIMD output -> DeePMD system directories (set.*/*.npy)
  dataset filter    Drop low-quality frames (force / stress thresholds)
  dataset merge     Combine same-composition datasets, shuffle, resize sets

Manual
  doc            The user manual, in the binary. `ferro doc` lists the topics;
                 `ferro doc dataset filter` reads one.

Conventions:
  -i takes several files and expands globs itself — quote them. Each input is
  analysed on its own and the results stack into ONE csv carrying a `file`
  column; a failed input is skipped and the exit code is 1. convert, info,
  bader, build supercell and build vacuum read one file, build merge two,
  named literally.
  -o is always a DIRECTORY; a missing one is asked about, or made by --mkdir
  (convert makes it). Analysis products are named
    <-o dir>/<command>[_<table>][_<selection>][_<input>][_<suffix>].<ext>
  where <input> appears on per-input products (map, bader, net --export-traj)
  and -s gives <suffix>. build names its product <op>_<input>[_<suffix>].<ext>,
  merge_<a>_<b>[_<suffix>] for merge and box[_<suffix>] for box, in the
  input's format (box: vasp) unless --format-out names another; convert names
  its product after the input, <input>[_<suffix>].<EXT>. A command typed
  without -i prints its own page; -h gives the short table.

Full documentation:  ferro doc cli-reference"#,
        env!("CARGO_PKG_VERSION")
    );
}

/// `ferro traj` with no subcommand.
pub fn print_traj_overview() {
    outln!(
        r#"ferro traj — Trajectory analysis

Usage:
  ferro traj <COMMAND> -i <FILE> [FILE ...] [OPTIONS]
  ferro traj <COMMAND>             show that command's parameters

Commands:
  gr        Radial distribution function g(r) and coordination number CN(r)
  sq        Structure factor S(q) via Fourier transform of g(r)
  msd       Mean square displacement MSD(t), time-shift averaged
  angle     Bond angle distribution P(theta) for A-B-C triplets
  vacf      Velocity autocorrelation function + Green-Kubo diffusion
  rotcorr   Rotational correlation C2(t) / C1(t) for molecular bond vectors
  vanhove   Van Hove self-correlation Gs(r, tau)
  bondlife  Bond lifetimes + bond formation / breaking per frame

Common options:
{COMMON_OPTS}

Output:
  One stacked csv per run, <command>[_<table>][_<selection>][_<suffix>].csv,
  with a `file` column naming the input of each row.

Selecting types (gr / angle only):
  -a -b -c by element (-a P -b O), -x -y -z by site label (-x P_2 -y O_b); the
  two groups exclude each other. For gr the first is the centre, and the order
  matters for CN. sq takes no selection — every pair is always written."#
    );
}

/// `ferro map` with no subcommand.
pub fn print_map_overview() {
    outln!(
        r#"ferro map — Spatial distribution maps

Usage:
  ferro map <COMMAND> -i <FILE> [FILE ...] [OPTIONS]
  ferro map <COMMAND>              show that command's parameters

Commands:
  density   Time-averaged number density [atoms/A^3] per voxel
  velocity  Time-averaged speed |v| per voxel  (needs frame velocities)
  force     Time-averaged force magnitude |f| per voxel  (needs frame forces)
  radius    Hard-sphere spatial occupancy map
  sdf       Cluster spatial distribution function (Qn-type, Kabsch alignment)
  chg-sdf   Charge-density cluster SDF from QE pp.x cubes (--cubes, not -i)

Common options:
{COMMON_OPTS}

Output:
  One 3-D grid file per input, not a stacked table — nothing here stacks. The
  name always carries the input stem (density_all_<stem>.cube), even for one
  input, so inputs cannot overwrite one another. No summary table."#
    );
}

// ─── ferro traj: gr / sq / msd / angle ──────────────────────────────────────

pub fn print_gr() {
    outln!(
        r#"ferro traj gr — Radial Distribution Function and Coordination Number

  g(r) and CN(r) for every ordered pair of types, into one file. Needs a
  periodic cell. g(r) is symmetric (A-B = B-A) but CN(r) is DIRECTED, so the
  two directions of a pair generally differ.

Parameters:
  -a ELEM  -b ELEM        Pair by element, CENTRE first: -a P -b O gives O
                          around each P; omit both pairs for every pair
  -x LABEL -y LABEL       Select by site label: -x P_2 -y O_b. SINGLE frame
                          only; excludes -a/-b. Use --last-n 1
      --r-min  FLOAT      Min cutoff radius [Å]                        [0.001]
      --r-max  FLOAT      Max cutoff radius [Å], clamped to half the smallest
                          interplanar spacing                         [10.005]
      --dr     FLOAT      Histogram bin width [Å]                      [0.002]
{COMMON_OPTS}

Output:
  gr_<pair>[_<suffix>].csv, long format: file r center neighbor gr cn
  No selection -> gr_all.csv

Examples:
  ferro traj gr -i traj.dump -a P -b O
  ferro traj gr -i 'runs/*/prod.dump' -a P -b O -o scan
  ferro traj gr -i traj.dump -x Al_5 -y O_b --last-n 1

Full documentation:  ferro doc traj gr"#
    );
}

pub fn print_sq() {
    outln!(
        r#"ferro traj sq — Structure Factor S(q)

  S(q) by Fourier transform of g(r) (Faber-Ziman), weighted by XRD
  (Waasmaier-Kirfel) form factors or neutron scattering lengths. No type
  selection: EVERY pair is written, always. Filter columns in pandas.

Parameters:
      --q-min      FLOAT  Min q [Å⁻¹]                                    [0.1]
      --q-max      FLOAT  Max q [Å⁻¹]                                   [25.0]
      --dq         FLOAT  q bin width [Å⁻¹]                             [0.02]
      --weighting  ENUM   none | xrd | neutron | both                   [both]
      --r-max      FLOAT  g(r) cutoff [Å]                             [10.005]
      --dr         FLOAT  g(r) bin width [Å]                           [0.002]
{COMMON_OPTS}

Output:
  sq[_<suffix>].csv, WIDE format, one row per (file, q):
  file q, total_xrd / total_neutron as --weighting gives, then per pair
  _sq (unweighted) and _xrd / _neutron likewise, carrying w_ij(q)*S_ij(q)

Examples:
  ferro traj sq -i traj.dump
  ferro traj sq -i traj.dump --weighting xrd --q-max 20.0 -o xrd
  ferro traj sq -i 'runs/*/prod.dump' -o scan

Full documentation:  ferro doc traj sq"#
    );
}

pub fn print_msd() {
    outln!(
        r#"ferro traj msd — Mean Square Displacement

  MSD(t) = <|r(t₀+t) − r(t₀)|²> over ALL time origins (FFT), with the total
  and the Cartesian x/y/z components. Periodic inputs are unwrapped with the
  TOR scheme (NPT-safe).

Parameters:
      --dt        FLOAT   Time between frames [fs] (required)
      --max-lag   INT     Longest lag [frames], 1..N-1                   [N/2]
      --elements  Fe,O    Track only these elements                      [all]
      --fit-range A,B     Linear-fit window as fractions of the lag axis
                          (0..max-lag); reports D = slope/6, its error
                          d_err and R²
{COMMON_OPTS}

Output:
  msd_<elements>[_<suffix>].csv, elements SORTED so one set has one name
  (--elements P,O and O,P both give msd_O-P.csv); no --elements -> msd_all.csv

Examples:
  ferro traj msd -i traj.xyz --dt 2.0
  ferro traj msd -i traj.dump --elements Li --dt 1.0 --last-n 2000
  ferro traj msd -i traj.dump --dt 1.0 --fit-range 0.3,0.8

Full documentation:  ferro doc traj msd"#
    );
}

pub fn print_angle() {
    outln!(
        r#"ferro traj angle — Bond Angle Distribution

  P(θ) for all A-B-C triplets within cutoff distances. B is the central atom,
  and each geometric angle is counted ONCE: a PO4 tetrahedron gives 6 O-P-O
  angles, not 12.

Parameters:
  -a ELEM -b ELEM -c ELEM Triplet by element, B is the centre (all three are
                          required; excludes -x/-y/-z)
  -x LBL  -y LBL  -z LBL  Triplet by site label, Y is the centre
      --rcut-ab   FLOAT   End-A-to-centre-B cutoff [Å]                   [2.3]
      --rcut-bc   FLOAT   End-C-to-centre-B cutoff [Å]                   [2.3]
                          A is what -a/-x names, C what -c/-z names. Without a
                          named triplet both fall back to canonical (Z, symbol)
                          order; equal end types take min(ab, bc).
      --angle-min FLOAT   Histogram lower edge [°]                       [0.0]
      --angle-max FLOAT   Histogram upper edge [°]                     [180.0]
                          Angles outside the window are DISCARDED, not hidden.
      --d-angle   FLOAT   Histogram bin width [°]                        [0.1]
{COMMON_OPTS}

Output:
  angle_<triplet>[_<suffix>].csv, long format:
    file angle end_a center end_c count p
  The triplet is spelled as you wrote it (-a O -b P -c O -> angle_O-P-O.csv);
  no triplet -> angle_all.csv

Examples:
  ferro traj angle -i traj.dump -a O -b P -c O --rcut-ab 2.0 --rcut-bc 2.0
  ferro traj angle -i traj.dump -x O_b -y P_2 -z O_n --last-n 1
  ferro traj angle -i traj.dump -a O -b P -c O --angle-min 90 --angle-max 130

Full documentation:  ferro doc traj angle"#
    );
}

// ─── ferro traj: vacf / rotcorr / vanhove ───────────────────────────────────

pub fn print_vacf() {
    outln!(
        r#"ferro traj vacf — Velocity Autocorrelation Function

  C_v(t) = <v(t₀)·v(t₀+t)> over ALL time origins (FFT), its normalised form
  C_v(t)/C_v(0), and the running Green-Kubo integral D(t) = ⅓∫C_v
  (trapezoidal). Needs velocities in the input file.

Parameters:
      --dt        FLOAT   Time between frames [fs] (required)
      --max-lag   INT     Longest lag [frames], 1..N-1                   [N/2]
      --elements  Fe,O    Include only these elements                    [all]
{COMMON_OPTS}

Output:
  vacf_<elements>[_<suffix>].csv, elements sorted; vacf_all.csv without
  --elements

Examples:
  ferro traj vacf -i traj.dump --units metal --dt 2.0
  ferro traj vacf -i traj.dump --units metal --dt 10 --elements O --last-n 1000

Full documentation:  ferro doc traj vacf"#
    );
}

pub fn print_rotcorr() {
    outln!(
        r#"ferro traj rotcorr — Rotational Correlation Function

  C₂(t) = <P₂(û(t₀)·û(t₀+t))> for molecular bond vectors, or C₁(t) =
  <û(t₀)·û(t₀+t)> with --legendre 1, over ALL time origins (FFT); frames where
  a centre has no neighbour are left out. --center and --neighbor are
  required: they define the bond direction.

Parameters:
      --center    ELEM    Central atom element, e.g. O (required)
      --neighbor  ELEM    Neighbour atom element, e.g. H (required)
      --rcut      FLOAT   Bond search cutoff [Å]                         [1.2]
      --vector    MODE    sum  = sum of the centre's bonds, found per frame
                          bond = each bond within --rcut in frame 0,
                                 followed by atom identity (gmx rotacf -d);
                                 use it for tetrahedra, whose summed bonds
                                 cancel                                  [sum]
      --legendre  1|2     P_l order of the correlation                     [2]
      --dt        FLOAT   Time between frames [fs] (required)
      --max-lag   INT     Longest lag [frames], 1..N-1                   [N/2]
{COMMON_OPTS}

Output:
  rotcorr_<centre>-<neighbour>[_<suffix>].csv — never falls back to "all",
  since both ends are required (--center O --neighbor H -> rotcorr_O-H.csv)

Examples:
  ferro traj rotcorr -i traj.xyz --center O --neighbor H --dt 2.0
  ferro traj rotcorr -i traj.dump --center O --neighbor H --dt 2.0
  ferro traj rotcorr -i glass.dump --center P --neighbor O --rcut 1.8 \
      --vector bond --dt 1000

Full documentation:  ferro doc traj rotcorr"#
    );
}

pub fn print_bondlife() {
    outln!(
        r#"ferro traj bondlife — Bond Lifetimes and Bond Events

  How long centre–neighbour bonds live, over ALL time origins: intermittent
  C_I(t) (a bond may break and re-form) and continuous S_C(t) (unbroken
  throughout), plus bonds formed and broken in every frame.

Parameters:
      --center    ELEM    Central atom element, e.g. Si (required)
      --neighbor  ELEM    Neighbour element; may equal --center (required)
      --r-bond    FLOAT   A free pair bonds at r <= r-bond [Å] (required)
      --r-break   FLOAT   A bond survives while r <= r-break [Å]    [--r-bond]
      --intermittency INT Fill breaks of <= INT frames (S_C, events)       [0]
      --dt        FLOAT   Time between frames [fs] (required)
      --max-lag   INT     Longest lag [frames], 1..N-1                   [N/2]
{COMMON_OPTS}

Output:
  bondlife_<C>-<N>[_<suffix>].csv
                          time, c_int, c_int_raw, s_cont
  bondlife_events_<C>-<N>[_<suffix>].csv
                          time, n_bonds, formed, broken (every frame)
  [inputs] lists both lifetimes: trapezoidal integral and 1/e crossing,
                          integral_to, the last lag integrated [frames], and
                          c_int_tail, the plateau taken off C_I

Examples:
  ferro traj bondlife -i glass_water.dump --center Si --neighbor O \
      --r-bond 2.2 --dt 1000
  ferro traj bondlife -i run.dump --center O --neighbor H --r-bond 1.25 \
      --r-break 1.4 --intermittency 2 --dt 10

Full documentation:  ferro doc traj bondlife"#
    );
}

pub fn print_vanhove() {
    outln!(
        r#"ferro traj vanhove — Van Hove Self-Correlation Function

  Gs(r, τ), the distribution of atomic displacements over a fixed time lag τ,
  written as the radial density P(r) = 4πr²·Gs [1/Å],
  ∫P dr = 1 − outside_fraction.

Parameters:
      --tau       INT     Lag time in frames                             [N/2]
      --dt        FLOAT   Time between frames [fs] (required)
      --shift     INT     Time-origin stride                               [1]
      --r-max     FLOAT   Max displacement [Å]                          [10.0]
      --dr        FLOAT   Bin width [Å]                                 [0.01]
      --elements  Fe,O    Track only these elements                      [all]
{COMMON_OPTS}

Output:
  vanhove_<elements>[_<suffix>].csv (columns r, p_r), elements sorted;
  vanhove_all.csv without --elements. [inputs] lists outside_fraction, the
  share of displacements beyond --r-max (warned above 1%)

Examples:
  ferro traj vanhove -i traj.xyz --tau 100 --dt 2.0
  ferro traj vanhove -i traj.dump --elements Li --tau 500 --dt 2.0

Full documentation:  ferro doc traj vanhove"#
    );
}

// ─── ferro map ──────────────────────────────────────────────────────────────

pub fn print_cube_density() {
    outln!(
        r#"ferro map density — Spatial Number Density

  Splits the box into nx*ny*nz voxels and averages the atom number density
  [atoms/Å³] over time.

Parameters:
      --nx        INT     Grid points along the a axis                    [50]
      --ny        INT     Grid points along the b axis                    [50]
      --nz        INT     Grid points along the c axis                    [50]
      --elements  Fe,O    Count only these elements                      [all]
{COMMON_OPTS}

Output:
  density_<elements>_<stem>[_<suffix>].cube, one per input (<elements> is
  --elements sorted, O-P, or all) — a Gaussian cube VESTA and VMD read

Examples:
  ferro map density -i traj.dump
  ferro map density -i traj.dump --nx 100 --ny 100 --nz 100 --elements Li

Full documentation:  ferro doc map density"#
    );
}

pub fn print_cube_velocity() {
    outln!(
        r#"ferro map velocity — Spatial Velocity Distribution

  Time-averaged speed |v| per voxel [Å/fs]. Needs velocities in the input.

Parameters:
      --nx        INT     Grid points along the a axis                    [50]
      --ny        INT     Grid points along the b axis                    [50]
      --nz        INT     Grid points along the c axis                    [50]
      --elements  Fe,O    Include only these elements                    [all]
{COMMON_OPTS}

Output:
  velocity_<elements>_<stem>[_<suffix>].cube, one per input
  (<elements>: --elements sorted, O-P, or all)

Examples:
  ferro map velocity -i traj.dump --units metal --nx 80 --ny 80 --nz 80
  ferro map velocity -i 'runs/*/prod.dump' --units metal --elements Li -o vel

Full documentation:  ferro doc map velocity"#
    );
}

pub fn print_cube_force() {
    outln!(
        r#"ferro map force — Spatial Force Distribution

  Time-averaged force magnitude |f| per voxel [eV/Å]. Needs forces in the
  input.

Parameters:
      --nx        INT     Grid points along the a axis                    [50]
      --ny        INT     Grid points along the b axis                    [50]
      --nz        INT     Grid points along the c axis                    [50]
      --elements  Fe,O    Include only these elements                    [all]
{COMMON_OPTS}

Output:
  force_<elements>_<stem>[_<suffix>].cube, one per input
  (<elements>: --elements sorted, O-P, or all)

Examples:
  ferro map force -i traj.dump --units metal --elements O
  ferro map force -i traj.extxyz --nx 80 --ny 80 --nz 80 -s O -o maps

Full documentation:  ferro doc map force"#
    );
}

pub fn print_cube_radius() {
    outln!(
        r#"ferro map radius — Hard-Sphere Spatial Occupancy Map

  Counts, per voxel, the (frame, atom) pairs with an atom within --radius of
  the voxel centre, under the minimum-image convention. Each atom spreads over
  a hard sphere, where `map density` drops it into its single voxel.

Parameters:
      --nx        INT     Grid points along the a axis                    [50]
      --ny        INT     Grid points along the b axis                    [50]
      --nz        INT     Grid points along the c axis                    [50]
      --radius    FLOAT   Hard-sphere cutoff [Å]                         [0.7]
      --elements  Fe,O    Include only these elements                    [all]
{COMMON_OPTS}

Output:
  radius_<elements>_<stem>[_<suffix>].cube, one per input
  (<elements>: --elements sorted, O-P, or all)

Examples:
  ferro map radius -i traj.dump --elements Li --radius 0.7
  ferro map radius -i traj.dump --elements Li --radius 1.0 \
      --nx 100 --ny 100 --nz 100

Full documentation:  ferro doc map radius"#
    );
}

pub fn print_cube_sdf() {
    outln!(
        r#"ferro map sdf — Cluster Spatial Distribution Function

  Finds Qn clusters, aligns each to a reference by Kabsch rotation and
  accumulates a 3D probability density per atom type. Clusters of identical
  composition form one family, referenced to the first one seen.

Parameters:
      --qn        INT     Target Qn cluster level (0/1/2/3)                [3]
      --former    ELEM    Network-former element                           [P]
      --ligand    ELEM    Ligand (bridging) element                        [O]
      --cutoff-fl FLOAT   Former-ligand bond cutoff [Å]                  [2.4]
      --modifier  ELEM    Modifier element (optional, e.g. Zn)
      --cutoff-ml FLOAT   Modifier-ligand cutoff [Å]                     [2.8]
      --grid-res  FLOAT   Voxel size [Å]                                 [0.1]
      --sigma     FLOAT   Gaussian broadening sigma [voxels]             [1.5]
      --padding   FLOAT   Grid boundary padding [Å]                      [3.0]
      --rmsd-warn FLOAT   RMSD warning threshold [Å]                     [0.5]
{COMMON_OPTS}

Output:
  sdf_<type>_Q<n>_<stem>[_<suffix>].cube per atom type, or
  sdf_fam<N>_<type>_Q<n>_<stem>[_<suffix>].cube with more than one family.
  Types are P0..P3 (former Qn), Of/On/Ob (free / non-bridging / bridging
  ligand) and the element symbol for a modifier.

Examples:
  ferro map sdf -i traj.dump --qn 3
  ferro map sdf -i traj.dump --qn 2 --modifier Zn --cutoff-ml 2.8 -s zn
  ferro map sdf -i traj.dump --qn 1 --grid-res 0.05 --sigma 2.0 --last-n 500

Full documentation:  ferro doc map sdf"#
    );
}

pub fn print_cube_chg_sdf() {
    outln!(
        r#"ferro map chg-sdf — Averaged Charge-Density Cluster SDF

  Finds Qn clusters as `map sdf` does, cuts the charge density around each
  cluster anchor, Kabsch-aligns the sub-grids and averages them. All the input
  cubes must share one grid resolution, i.e. one QE cutoff.

Parameters:
      --cubes     FILE... QE pp.x cube files, one per frame (required)
      --qn        INT     Target Qn cluster level (0/1/2/3)                [3]
      --former    ELEM    Network-former element                           [P]
      --ligand    ELEM    Ligand (bridging) element                        [O]
      --cutoff-fl FLOAT   Former-ligand bond cutoff [Å]                  [2.4]
      --modifier  ELEM    Modifier element (optional, e.g. Zn)
      --cutoff-ml FLOAT   Modifier-ligand cutoff [Å]                     [2.8]
      --chg-padding FLOAT Sub-grid boundary margin [Å]                   [6.0]
      --rmsd-warn FLOAT   RMSD warning threshold [Å]                     [0.5]
      --ncore     N       Parallel threads                         [all cores]
{OUT_OPTS}
  -h, --help              Short parameter table

Output:
  chg_sdf_Q<n>[_<suffix>].cube (chg_sdf_fam<N>_Q<n>.cube with more than one
  family) — ONE cube from all the inputs together, unlike the rest of `map`,
  so the name has no input stem. Values follow the ChargeGrid convention
  (rho_phys * V_cell).

Examples:
  ferro map chg-sdf --cubes frame*.cube --qn 2 --former P --ligand O -s avg
  ferro map chg-sdf --cubes f1.cube f2.cube --qn 0 --chg-padding 5.0

Full documentation:  ferro doc map chg-sdf"#
    );
}

// ─── ferro net ──────────────────────────────────────────────────────────────

pub fn print_net() {
    outln!(
        r#"ferro net — Glass network topology

  Classifies every atom as former, ligand or modifier from the pair cutoffs you
  give, and reports six tables. At least one pair is required.

Parameters:
  --<Former>-<Ligand>=<cutoff>
                          Pair cutoff [Å], e.g. --P-O=2.4 --Al-F=2.1, or auto:
                          the first minimum of that pair's g(r), taken from
                          each input separately. At least one is required
      --modifier E,E      Elements counted for coordination only: no bridging
                          count, no part in ligand classification. Give each a
                          cutoff too
      --qn E,E            Formers reported as a Qn speciation. REPLACES the
                          default list (B,P,Si); every other former is
                          described by its coordination number
      --export-traj [FMT] Also write the classified trajectory, one file per
                          input; FMT is lammpstrj or extxyz        [lammpstrj]
{COMMON_OPTS}

Output:
  network_<table>[_<suffix>].csv, six stacked tables with a `file` column:
  composition qn qn_partner ligand_type coordination linkage
  (the two qn tables only when some former is a Qn element)
  network_types_<input stem>[_<suffix>].<ext> with --export-traj
  With auto, each input's cutoffs and g(min) are in the [inputs] block

Examples:
  ferro net -i traj.lammpstrj --P-O=2.4
  ferro net -i traj.lammpstrj --P-O=2.4 --Al-O=2.4 --Zn-O=2.6 --modifier Zn
  ferro net -i 'runs/*/prod.lammpstrj' --P-O=2.4 -o scan --export-traj
  ferro net -i 'runs/*/prod.lammpstrj' --P-O=auto --Al-O=auto -o scan

Full documentation:  ferro doc net"#
    );
}

// ─── ferro dataset ──────────────────────────────────────────────────────────

pub fn print_dataset_overview() {
    outln!(
        r#"ferro dataset — Machine-learning training sets

  Three steps kept as separate commands, because the first one is expensive and
  its output is the copy you back up:

  collect    AIMD output -> DeePMD system directories
  filter     quality selection on an existing dataset
  merge      combine same-composition datasets, resize sets

Run a subcommand with no -i for its full page:
  ferro dataset collect"#
    );
}

pub fn print_dataset_collect() {
    outln!(
        r#"ferro dataset collect — AIMD output -> DeePMD system directories

  Reads CP2K, VASP or Quantum ESPRESSO (pw.x) output and writes one DeePMD
  system per input DIRECTORY — the files of one directory are the restart
  segments of one run. The format comes from each file's own banner;
  --format-in overrides that.

Parameters:
  -i, --input  FILE...    AIMD output files; glob patterns allowed. PJM job
                          logs (x0-<job>.<id>.out) are skipped
  -o, --output DIR        Output root; default is beside each input
      --format-in FMT     Read the inputs as this format instead of trusting
                          the banner. cp2k/md | cp2k/sp | vasp/outcar |
                          vasp/xml | qe/pw                       [from banner]
      --type   WHAT       deepmd (DeePMD system) | inspect (diagnostics only)
                                                                      [deepmd]
      --mkdir             Create -o without asking (needed with no terminal)
      --overwrite         Allow writing into an existing non-empty directory
  -h, --help              Short parameter table

Output:
  <dir>.db/       one system per input directory: type.raw type_map.raw
                  set.NNN/coord|box|energy|force|virial .npy
  --type inspect  three diagnostic files in <dir>/ferro_inspect/ and NO
                  dataset, so -o is refused on that path

Examples:
  ferro dataset collect -i 'run*/*.out'
  ferro dataset collect -i 'run*/*.out' -o data
  ferro dataset collect -i 'md/*.out' --type inspect

Full documentation:  ferro doc dataset collect"#
    );
}

pub fn print_dataset_filter() {
    outln!(
        r#"ferro dataset filter — Drop low-quality frames from a dataset

  Reads DeePMD system directories, keeps the good frames, writes them as a new
  dataset. The input is never modified.

Parameters:
  -i, --input  DIR...     System directories, or a directory holding them
                          (searched recursively)
  -o, --output DIR        Output root; each system is rebuilt under its path
                          relative to -i (several -i: their common parent).
                          OMIT for a read-only run
      --mkdir             Create -o without asking (needed with no terminal)
  -f, --f-max  EV_PER_A   Largest force magnitude allowed               [20.0]
      --s-max  GPA        Largest |stress component| allowed            [10.0]
      --start  N          First SURVIVING frame to take (0-based)          [0]
      --end    N          Last SURVIVING frame (0-based, INCLUSIVE)     [last]
      --stride N          Take every Nth surviving frame                   [1]
  -N, --number N          Take this many surviving frames, spread evenly
      --oo-min [DMIN]     Drop frames whose smallest O-O distance is below
                          this; bare --oo-min uses 2.0 A
      --al6 [RCUT]        Keep only frames holding a 6-coordinated Al; bare
                          --al6 takes the cutoff from the Al-O RDF
      --shuffle           Shuffle the kept frames, after every other step
      --seed   N          Seed for --shuffle and for --ratio             [666]
      --set-size N        Frames per output set; 0 = one set             [400]
      --type   WHAT       deepmd | nep | extxyz                       [deepmd]
                          nep / extxyz write ONE .xyz / .extxyz per system,
                          not a system directory; nep carries virial=
      --ratio  A:B:C      Split train:valid:test, e.g. 8:1:1; two fields
                          mean train:test (9:1). Weights, not fractions
      --overwrite         Allow writing into an existing non-empty directory
  -h, --help              Short parameter table

Output:
  <-o>/<path below -i>.train/  filtered systems (.xyz / .extxyz: nep / extxyz)
  <-o>/filter_*.csv            funnel, criteria, overlap + 4 diagnostic tables
  Without -o nothing is written; every table is printed instead.

Examples:
  ferro dataset filter -i raw                       # look, write nothing
  ferro dataset filter -i raw -o clean -f 15 --s-max 8
  ferro dataset filter -i raw -o nep --type nep --ratio 8:1:1

Full documentation:  ferro doc dataset filter"#
    );
}

pub fn print_dataset_merge() {
    outln!(
        r#"ferro dataset merge — Combine datasets of the same composition

  Reads DeePMD system directories, groups them by what they actually contain,
  and writes one merged system per composition.

Parameters:
  -i, --input  DIR...     System directories to combine (globs allowed)
  -o, --output DIR        Output root; one directory per composition (required)
      --mkdir             Create -o without asking (needed with no terminal)
      --mode   MODE       shuffle | by-source                        [shuffle]
      --seed   N          Shuffle seed; by-source: within each system    [666]
      --set-size N        Frames per output set; 0 = one set             [400]
      --type   WHAT       deepmd | nep | extxyz                       [deepmd]
                          nep / extxyz write ONE .xyz / .extxyz per group,
                          not a system directory; nep carries virial=
      --ratio  A:B:C      Split train:valid:test, e.g. 8:1:1; two fields
                          mean train:test (9:1). Weights, not fractions
      --dir-suffix EXT    Force this suffix. Default: the one every input
                          shares, else .train; inputs from different parts of
                          a split are refused rather than silently relabelled
      --overwrite         Allow writing into an existing non-empty directory
  -h, --help              Short parameter table

Output:
  <-o>/<natoms>_<formula>/     one directory per composition, e.g. 7_Al2O4Zn
                               (.xyz / .extxyz: nep / extxyz), suffixed with
                               the inputs' shared suffix (else .train), or
                               with --dir-suffix as given
  --mode by-source also writes sets_source.txt; --ratio splits into
  .train / .valid / .test.

Examples:
  ferro dataset merge -i 'data/*.train' -o merged
  ferro dataset merge -i 'data/*.train' -o merged --mode by-source
  ferro dataset merge -i 'clean/*' -o nep --type nep --ratio 9:1

Full documentation:  ferro doc dataset merge"#
    );
}

/// `ferro build` with no subcommand.
pub fn print_build_overview() {
    outln!(
        r#"ferro build — Make structures

  One product per command, <-o dir>/<op>_<input>[_<suffix>].<ext>, in the
  input's format unless --format-out names another:

  supercell  replicate a cell nx x ny x nz times
  vacuum     add a vacuum layer along one lattice vector
  merge      stack two structures, merge_<A>_<B>[_<suffix>].<ext>
  box        pack molecules into a cubic box, box[_<suffix>].vasp

Run a subcommand with no -i (box: no -c) for its full page:
  ferro build supercell"#
    );
}

pub fn print_build_supercell() {
    outln!(
        r#"ferro build supercell — Replicate a cell along a, b, c

  Give the replicas, or the size to reach: the smallest supercell whose
  interplanar spacings reach --min-length, grown along its thinnest axis
  until it holds --min-atoms. One input, one structure: a trajectory is
  refused (take one frame with convert --start K --end K).

Parameters:
  -i, --input  FILE       Input structure, one frame
      --dims NX NY NZ     Replicas along a, b, c
      --min-atoms N       At least N atoms
      --min-length LEN    Every interplanar spacing at least LEN [Å]; this is
                          the perpendicular thickness, which bounds a cutoff
                          (rcut <= LEN/2), not the lattice vector length
      --dry-run           Print the replicas and atom counts, write nothing
{OUT_OPTS}
      --format-out EXT    Output format: vasp, cif, extxyz, data...  [input's]
{READ_OPTS}
  -h, --help              Short parameter table

Output:
  supercell_<input>[_<suffix>].<ext>, atoms in (Z, symbol) order. Energy,
  forces, stress and velocities are dropped: they belong to the calculation,
  not the structure

Examples:
  ferro build supercell -i quartz.cif --dims 2 2 3
  ferro build supercell -i POSCAR --min-atoms 200 --min-length 12
  ferro build supercell -i OUTCAR --dims 2 2 2 --format-out vasp

Full documentation:  ferro doc build supercell"#
    );
}

pub fn print_build_vacuum() {
    outln!(
        r#"ferro build vacuum — Add a vacuum layer along one lattice vector

  Lengthens one lattice vector so that the gap between periodic images grows
  by --thickness, measured perpendicular to the other two vectors. Atoms are
  not moved or centred: a slab crossing the cell boundary is split by the gap.
  One input, one structure: a trajectory is refused.

Parameters:
  -i, --input  FILE       Input structure, one frame
      --axis X            Lattice vector to lengthen: x = a, y = b, z = c  [z]
      --thickness LEN     Vacuum thickness [Å]
{OUT_OPTS}
      --format-out EXT    Output format: vasp, cif, extxyz, data...  [input's]
{READ_OPTS}
  -h, --help              Short parameter table

Output:
  vacuum_<input>[_<suffix>].<ext>, atoms in (Z, symbol) order. Energy,
  forces, stress and velocities are dropped

Examples:
  ferro build vacuum -i slab.vasp --thickness 15
  ferro build vacuum -i slab.cif --axis y --thickness 20 -o vac --mkdir

Full documentation:  ferro doc build vacuum"#
    );
}

pub fn print_build_merge() {
    outln!(
        r#"ferro build merge — Stack two structures along one lattice vector

  Puts B on top of A along --axis with a gap of --gap between them, measured
  along the interface normal, and another above B when A is periodic along
  --axis. Neither block is strained: both are moved
  rigidly and centred in the interface plane, and the in-plane vectors are
  the longer of the two. The interfaces must be parallel.

Parameters:
  -i, --input  A B        The two structures, bottom first; one frame each
      --axis X            Lattice vector to stack along: x, y, z           [z]
      --gap LEN           Gap between the blocks [Å]; 0 allowed. Above B too
                          when A is periodic along --axis
{OUT_OPTS}
      --format-out EXT    Output format: vasp, cif, extxyz, data...      [A's]
{READ_OPTS}
  -h, --help              Short parameter table

Output:
  merge_<A>_<B>[_<suffix>].<ext>, atoms in (Z, symbol) order. Energy,
  forces, stress and velocities are dropped

Examples:
  ferro build merge -i substrate.vasp water.vasp --gap 2.5
  ferro build merge -i a.cif b.cif --axis x --gap 0 --format-out extxyz

Full documentation:  ferro doc build merge"#
    );
}

pub fn print_build_box() {
    outln!(
        r#"ferro build box — Pack molecules at random into a cubic box

  The box length comes from the total mass and --density. Atoms are placed
  at random, then pushed apart by a soft-core relaxation until no pair is
  closer than --min-dist; a box that still has such pairs is an error.
  Molecules are not kept whole: this is a starting structure for a melt.

Parameters:
  -c, --component SPEC    NAME:COUNT, a formula or a known compound name;
                          repeat for each component: -c H2O:100 -c 'P2O5:10'
      --density RHO       Mass density [g/cm³]
      --min-dist LEN      Closest allowed distance between atoms [Å]     [1.5]
      --relax-steps N     Relaxation steps                               [500]
      --seed N            Random seed; the same seed gives the same box  [666]
{OUT_OPTS}
      --format-out EXT    Output format: vasp, cif, extxyz, data...     [vasp]
  -h, --help              Short parameter table

Output:
  box[_<suffix>].<ext>, atoms in (Z, symbol) order, with the box length and
  atom count on stdout

Examples:
  ferro build box -c ZnO:43 -c P2O5:43 -c Al2O3:15 --density 3.2
  ferro build box -c H2O:200 --density 1.0 --format-out extxyz -s w200

Full documentation:  ferro doc build box"#
    );
}
