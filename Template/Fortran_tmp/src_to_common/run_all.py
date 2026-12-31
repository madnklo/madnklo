import argparse
import glob
import json
import math
import os
import re
import shutil
import statistics
import subprocess
import sys
import time
import heapq
import itertools
from collections import deque
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED



def check_onshell_widths():
    """Warn if the user has set a non-zero width for a particle that must be
    stable and on-shell in this process (e.g. WT for the top quark).
    The list of affected PDGs is recorded in Cards/onshell_zero_widths.dat
    at generation time.  If the file is absent the check is silently skipped.
    """
    import sys
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    sentinel = os.path.join(base, 'Cards', 'onshell_zero_widths.dat')
    if not os.path.isfile(sentinel):
        return
    with open(sentinel) as f:
        pdgs = [int(l.strip()) for l in f if l.strip()]
    if not pdgs:
        return

    param_card = os.path.join(base, 'Cards', 'param_card.dat')
    if not os.path.isfile(param_card):
        return

    widths = {}
    in_decay = False
    with open(param_card) as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith('#'):
                continue
            upper = stripped.upper()
            if upper.startswith('BLOCK') or upper.startswith('DECAY'):
                in_decay = upper.startswith('DECAY')
            if in_decay:
                parts = stripped.split()
                if len(parts) >= 3 and parts[0].upper() == 'DECAY':
                    try:
                        widths[int(parts[1])] = float(parts[2])
                    except ValueError:
                        pass

    bad = [(pdg, widths[pdg]) for pdg in pdgs if pdg in widths and widths[pdg] != 0.0]
    if bad:
        use_color = hasattr(sys.stderr, 'isatty') and sys.stderr.isatty()
        RED  = '\033[1;31m' if use_color else ''
        BOLD = '\033[1m'    if use_color else ''
        RST  = '\033[0m'    if use_color else ''
        sep = RED + '=' * 70 + RST
        sys.stderr.write('\n' + sep + '\n')
        for pdg, val in bad:
            sys.stderr.write(
                RED + BOLD +
                'WARNING: Width of particle PDG=%d (WT) = %.6g in param_card.dat' % (pdg, val) +
                RST + '\n')
        sys.stderr.write(BOLD + 'This particle is a stable on-shell final state in this process.' + RST + '\n')
        sys.stderr.write(BOLD + 'The Fortran matrix elements assume WT=0; a non-zero value gives wrong results.' + RST + '\n')
        sys.stderr.write(BOLD + 'Please set WT=0 in Cards/param_card.dat before rerunning.' + RST + '\n')
        sys.stderr.write(sep + '\n\n')

# ---------------- output of make and of the executables ----------------
# By default the output of make goes to P1_*/compile.log and the output of each
# executable to log_<executable>.txt (log_<executable>_test.txt with
# --test_only) in the directory where it runs, and run_all.py prints one line
# per directory compiled and per executable run; with --verbose everything is
# printed on the screen, as before. The setting is passed to the worker
# processes through the environment (macOS starts them with 'spawn').
VERBOSE_ENV = "MADNKLO_RUN_ALL_VERBOSE"


def verbose():
    return bool(os.environ.get(VERBOSE_ENV))


ERROR_RE = re.compile(r"error|fatal|\*\*\*|undefined|not found|cannot|no such", re.I)


def tail(path, n=12, width=160):
    """The interesting end of a log, for an error message: the lines of the last
    command (after the last '###' header) around those that look like errors
    (or else the last n lines), each cut to width characters."""
    try:
        with open(path, errors="replace") as f:
            lines = f.read().splitlines()
    except IOError:
        return ""
    for i in range(len(lines) - 1, -1, -1):
        if lines[i].startswith("### "):
            lines = lines[i + 1:]
            break
    hits = [i for i, line in enumerate(lines) if ERROR_RE.search(line)]
    if hits:
        keep = sorted({j for i in hits for j in range(max(0, i - 3), min(len(lines), i + 2))})
        shown = [lines[j] for j in keep][-n:]
    else:
        shown = lines[-n:]
    return "\n".join("      | " + (line if len(line) <= width else line[:width] + " ...")
                     for line in shown)


def run(cmd, cwd, log=None, append=False):
    """Run cmd in cwd, its output in the file log (on the screen if log is None
    or with --verbose). On failure the last lines of log are in the error."""
    if log is None or verbose():
        subprocess.run(cmd, shell=True, check=True, cwd=cwd)
        return
    with open(log, "a" if append else "w") as f:
        f.write(f"### {time.strftime('%Y-%m-%d %H:%M:%S')}  {cmd}  (in {relpath(cwd)})\n")
        f.flush()
        returncode = subprocess.run(cmd, shell=True, cwd=cwd, stdout=f,
                                    stderr=subprocess.STDOUT).returncode
    if returncode != 0:
        raise RuntimeError(f"'{cmd}' failed (exit status {returncode}); "
                           f"last lines of {relpath(log)}:\n{tail(log)}")


def short(path):
    """How a directory is shown: relative to the output directory, without
    the 'SubProcesses/' level."""
    return relpath(path).replace(os.sep + "SubProcesses" + os.sep, os.sep)


def compile_log(p):
    return os.path.join(p, "compile.log")


# The 'libs' target of every P1_* makefile runs 'make' in the shared Source
# directories (the contribution's Source/DHELAS and the top-level Source). The
# top-level Source rebuilds lib/libpdf.a at every call (its 'all' target ends with
# 'rm -f PDF/*.o', which makes the PDF directory newer than the library), so
# 'make' run concurrently in several P1_* directories races on libpdf.a (e.g. an
# archive member deleted or truncated while another process is archiving or
# linking). Hence: build 'libs' once per P1_* directory, serially, before the
# parallel phase, which then builds only the executables.
def make_targets_without_libs(p):
    """Targets of the 'all' rule of p/makefile, except 'libs' (None if not found)."""
    try:
        with open(os.path.join(p, "makefile")) as f:
            text = f.read().replace("\\\n", " ")
    except IOError:
        return None
    for line in text.splitlines():
        if line.startswith("all:"):
            return [t for t in line[len("all:"):].split() if t != "libs"]
    return None


def make_libs_serially(paths):
    width = max(len(short(p)) for p in paths)
    for p in paths:
        if not verbose():
            print(f"    libraries  {short(p):<{width}}  ", end="", flush=True)
        start = time.time()
        try:
            run("make libs", p, compile_log(p))
        except RuntimeError:
            if not verbose():
                print("FAILED")
            raise
        if not verbose():
            print(f"{time.time() - start:7.1f} s")
        remove_outdated_executables(p)


# ---------------- cards -> compiled settings ----------------
# The run_card values are compiled in (Source/run_card.inc, included by
# setrun.f in lib/libgeneric.a), while param_card.dat and MadLoopParams.dat are
# read at run time. When Cards/run_card.dat is newer than Source/run_card.inc,
# run_card.inc is regenerated here (as 'bin/treatcards run' does, with the
# Python 2 MadGraph code); 'make libs' then rebuilds libgeneric.a, and the
# executables older than run_card.inc are removed so that make relinks them.
RUN_CARD_INC_SCRIPT = """
import sys
sys.path.insert(0, sys.argv[1])
import madgraph.various.banner as banner_mod
run_card = banner_mod.RunCardNLO(sys.argv[2])
run_card.write_include_file(sys.argv[3])
"""


def output_dir():
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def find_python2():
    for exe in ("python2", "python2.7", "python"):
        path = shutil.which(exe)
        if not path:
            continue
        try:
            out = subprocess.run([path, "-c", "import sys; print(sys.version_info[0])"],
                                 capture_output=True, text=True, timeout=60)
        except Exception:
            continue
        if out.returncode == 0 and out.stdout.strip() == "2":
            return path
    return None


def run_card_include():
    return os.path.join(output_dir(), "Source", "run_card.inc")


def update_run_card_include():
    """Regenerate Source/run_card.inc if Cards/run_card.dat is newer."""
    card = os.path.join(output_dir(), "Cards", "run_card.dat")
    inc = run_card_include()
    if not os.path.isfile(card):
        return
    if os.path.isfile(inc) and os.path.getmtime(inc) >= os.path.getmtime(card):
        return
    python2 = find_python2()
    if python2 is None:
        sys.exit("Cards/run_card.dat was modified, but no Python 2 interpreter "
                 "(python2, python2.7 or python) was found to regenerate "
                 "Source/run_card.inc. Run 'bin/treatcards run' by hand.")
    print("Cards/run_card.dat was modified: regenerating Source/run_card.inc")
    subprocess.run([python2, "-c", RUN_CARD_INC_SCRIPT, os.path.dirname(output_dir()),
                    card, os.path.join(output_dir(), "Source")], check=True)
    if not (os.path.isfile(inc) and os.path.getmtime(inc) >= os.path.getmtime(card)):
        sys.exit("Source/run_card.inc was not regenerated: run 'bin/treatcards run' by hand.")


# Real emission: the sources, the executable and the outputs of each sector are
# in the sub-folder sector_<i>_<j> of the P1_* directory (the makefile of the
# P1_* directory builds sector_<i>_<j>/sector_<i>_<j>), and the executable is run
# there. Directories generated before this layout have everything in P1_*.
def exe_dir(p, exe):
    """Directory where executable exe of the P1_* directory p is and runs."""
    sub = os.path.join(p, exe)
    return sub if os.path.isdir(sub) else p


def remove_outdated_executables(p):
    """Remove the executables of p older than Source/run_card.inc,
    Source/analysis.mk or Source/lhapdf.stamp, so that make relinks them
    with the rebuilt libgeneric.a and libpdf.a or the analysis now chosen (the makefiles do not list the
    libraries among the prerequisites of the executables, and an analysis
    object compiled earlier can be older than the executables)."""
    times = [os.path.getmtime(f) for f in (run_card_include(), analysis_mk(),
                                           lhapdf_stamp())
             if os.path.isfile(f)]
    if not times:
        return
    t_inc = max(times)
    for target in make_targets_without_libs(p) or []:
        exe = os.path.join(exe_dir(p, target), target)
        if os.path.isfile(exe) and os.path.getmtime(exe) < t_inc:
            os.remove(exe)


# ---------------- hadron beams: LHAPDF ----------------
# With hadron beams (lpp1 or lpp2 != 0 in Cards/run_card.dat) the PDFs always
# come from LHAPDF 6 (>= 6.2), whose lhapdf-config is given in
# input/madnklo_config.txt of the MadNkLO directory (created from
# input/.madnklo_config_default.txt if missing). Here:
#  - the path is written as 'lhapdf=' in Source/make_opts (empty for lepton
#    beams, which keeps the built-in PDF library, never evaluated);
#  - lib/PDFsets is linked to the LHAPDF data directory (pdfwrap_lhapdf.f
#    looks for it), and the set lhaid of the run_card is checked there;
#  - when the LHAPDF setting changes, the PDF and generic libraries are
#    removed (rebuilt by 'make libs') and Source/lhapdf.stamp is updated, so
#    that the executables are relinked.
def madnklo_dir():
    return os.path.dirname(output_dir())


def madnklo_config_path():
    return os.path.join(madnklo_dir(), "input", "madnklo_config.txt")


def read_madnklo_config():
    """Options 'name = value' of input/madnklo_config.txt ('#' comments)."""
    path = madnklo_config_path()
    if not os.path.isfile(path):
        default = os.path.join(madnklo_dir(), "input", ".madnklo_config_default.txt")
        if os.path.isfile(default):
            shutil.copy(default, path)
            print(f"Created {path} from {default}")
    options = {}
    if os.path.isfile(path):
        with open(path) as f:
            for line in f:
                line = line.split("#", 1)[0].strip()
                if "=" in line:
                    name, value = line.split("=", 1)
                    options[name.strip().lower()] = value.strip()
    return options


def run_card_value(name, default=None):
    """Value of 'value = name' in Cards/run_card.dat (default if absent)."""
    card = os.path.join(output_dir(), "Cards", "run_card.dat")
    with open(card) as f:
        for line in f:
            line = line.split("#", 1)[0].split("!", 1)[0]
            if "=" not in line:
                continue
            value, key = line.split("=", 1)
            if key.strip().lower() == name.lower():
                return value.strip()
    return default


def lhapdf_stamp():
    return os.path.join(output_dir(), "Source", "lhapdf.stamp")


def lhapdf_config_output(lhapdf, option):
    out = subprocess.run([lhapdf, option], capture_output=True, text=True)
    if out.returncode != 0:
        sys.exit(f"'{lhapdf} {option}' failed:\n{out.stderr}")
    return out.stdout.strip()


def lhapdf_set_name(datadirs, lhaid):
    """Name of the set containing the LHAPDF id lhaid (pdfsets.index), and
    the directory where it is installed (None if not installed)."""
    for d in datadirs:
        index = os.path.join(d, "pdfsets.index")
        if not os.path.isfile(index):
            continue
        best = None
        with open(index) as f:
            for line in f:
                words = line.split()
                if len(words) >= 2 and words[0].isdigit() and int(words[0]) <= lhaid:
                    if best is None or int(words[0]) > best[0]:
                        best = (int(words[0]), words[1])
        if best is not None:
            for dd in datadirs:
                if os.path.isfile(os.path.join(dd, best[1], best[1] + ".info")):
                    return best[1], dd
            return best[1], None
    return None, None


def check_beam_energies(labels):
    """The real emission with two hadron beams evaluates the mirror processes
    by reflecting the events (z -> -z, NLO_Rsub_template.f): this needs equal
    beam energies. Stop before compiling if they differ (the executables
    would stop at their first phase-space point)."""
    if "R" not in labels:
        return
    lpp = [int(float(run_card_value(f"lpp{i}", "0"))) for i in (1, 2)]
    ebeam = [float(run_card_value(f"ebeam{i}", "0")) for i in (1, 2)]
    if lpp[0] != 0 and lpp[1] != 0 and ebeam[0] != ebeam[1]:
        sys.exit(f"run_card.dat: ebeam1 = {ebeam[0]}, ebeam2 = {ebeam[1]}: uneven beam "
                 "energies are not supported yet in the real emission with two hadron "
                 "beams (the mirror processes are evaluated by reflecting the events, "
                 "z -> -z, which needs ebeam1 = ebeam2)")


def setup_lhapdf():
    lpp = [int(float(run_card_value(f"lpp{i}", "0"))) for i in (1, 2)]
    hadrons = any(l != 0 for l in lpp)
    lhapdf = ""
    if hadrons:
        if any(abs(l) > 1 for l in lpp):
            sys.exit(f"run_card.dat: lpp1 = {lpp[0]}, lpp2 = {lpp[1]}: MadNkLO supports "
                     "0 (no PDF), 1 (proton) and -1 (antiproton)")
        pdlabel = run_card_value("pdlabel", "").lower()
        if pdlabel != "lhapdf":
            sys.exit(f"run_card.dat: hadron beams with pdlabel = {pdlabel}: MadNkLO "
                     "always takes the PDFs from LHAPDF, set 'lhapdf = pdlabel' and "
                     "the LHAPDF number of the set in 'lhaid'")
        options = read_madnklo_config()
        lhapdf = os.path.expanduser(options.get("lhapdf", ""))
        if not lhapdf:
            sys.exit(f"Hadron beams: set the path to lhapdf-config (LHAPDF >= 6.2) as "
                     f"'lhapdf = <path>' in {madnklo_config_path()}")
        if not (os.path.isfile(lhapdf) and os.access(lhapdf, os.X_OK)):
            sys.exit(f"{madnklo_config_path()}: lhapdf = {lhapdf} is not an executable "
                     "lhapdf-config")
        lhapdf = os.path.abspath(lhapdf)
        version = lhapdf_config_output(lhapdf, "--version")
        v = [int(x) for x in re.findall(r"\d+", version)[:2]]
        if len(v) < 2 or v[0] != 6 or v[1] < 2:
            sys.exit(f"{lhapdf}: LHAPDF version {version}, MadNkLO needs LHAPDF 6 (>= 6.2)")
        datadir = os.path.expanduser(options.get("lhapdf_data_path", "")) or \
            lhapdf_config_output(lhapdf, "--datadir")
        datadir = os.path.abspath(datadir)
        if not os.path.isdir(datadir):
            sys.exit(f"LHAPDF data directory {datadir} does not exist "
                     f"(lhapdf_data_path in {madnklo_config_path()})")
        lhaid = int(float(run_card_value("lhaid", "0")))
        name, where = lhapdf_set_name([datadir], lhaid)
        if name is None:
            sys.exit(f"run_card.dat: lhaid = {lhaid} is not in {datadir}/pdfsets.index")
        if where is None:
            sys.exit(f"run_card.dat: lhaid = {lhaid} is the set {name}, not installed in "
                     f"{datadir} (e.g. 'lhapdf install {name}', or download it there)")
        link = os.path.join(output_dir(), "lib", "PDFsets")
        if os.path.islink(link) and os.path.realpath(link) != os.path.realpath(datadir):
            os.remove(link)
        if not os.path.lexists(link):
            os.symlink(datadir, link)
        elif not os.path.islink(link):
            sys.exit(f"{link} exists and is not a link: remove it, MadNkLO links it to "
                     f"the LHAPDF data directory {datadir}")
        print(f"Hadron beams: LHAPDF {version} ({lhapdf}), set {name} "
              f"(lhaid = {lhaid}) in {datadir}")
    write_make_opts_lhapdf(lhapdf)


def write_make_opts_lhapdf(lhapdf):
    """Set 'lhapdf=' in the variables of Source/make_opts; when it changes,
    remove the libraries that depend on it and update Source/lhapdf.stamp."""
    make_opts = os.path.join(output_dir(), "Source", "make_opts")
    with open(make_opts) as f:
        lines = f.read().split("\n")
    end = next((i for i, l in enumerate(lines)
                if l.startswith("#end_of_make_opts_variables")), None)
    if end is None:
        sys.exit(f"{make_opts}: no '#end_of_make_opts_variables' line")
    old = None
    head = []
    for l in lines[:end]:
        if re.match(r"\s*lhapdf\s*=", l):
            old = l.split("=", 1)[1].strip()
        elif re.match(r"\s*lhapdfversion\s*=", l):
            continue
        else:
            head.append(l)
    if lhapdf:
        head += [f"lhapdf={lhapdf}", "lhapdfversion=6"]
    else:
        head += ["lhapdf="]
    stamp = lhapdf_stamp()
    if (old or "") == lhapdf and (os.path.isfile(stamp) or not lhapdf):
        # unchanged (lepton beams in an output that never used LHAPDF:
        # make_opts is left untouched)
        return
    with open(make_opts, "w") as f:
        f.write("\n".join(head + lines[end:]))
    libdir = os.path.join(output_dir(), "lib")
    for lib in ("libpdf.a", "libgeneric.a"):
        path = os.path.join(libdir, lib)
        if os.path.isfile(path):
            os.remove(path)
    for obj in glob.glob(os.path.join(output_dir(), "Source", "*.o")) + \
            glob.glob(os.path.join(output_dir(), "Source", "PDF", "*.o")):
        os.remove(obj)
    with open(stamp, "w") as f:
        f.write((lhapdf or "no LHAPDF (lepton beams)") + "\n")
    if (old or "") != lhapdf:
        print("Source/make_opts: " + (f"lhapdf={lhapdf}" if lhapdf else "LHAPDF not used")
              + " (PDF and generic libraries will be rebuilt)")


# ---------------- fixed-order analysis ----------------
# 'analysis' in Cards/run_card.dat names the analysis file in Common_Files/
# (default analysis.f). The makefiles compile Common_Files/$(ANALYSIS).f, with
# ANALYSIS read from Source/analysis.mk, which is written here when the choice
# changes; the executables older than it are then relinked (see
# remove_outdated_executables).
ANALYSIS_RE = re.compile(r"^\s*(\S+)\s*=\s*analysis\s*(?:[!#].*)?$", re.I)
DEFAULT_ANALYSIS = "analysis.f"


def analysis_mk():
    return os.path.join(output_dir(), "Source", "analysis.mk")


def card_analysis():
    """The analysis file named in Cards/run_card.dat (default analysis.f)."""
    card = os.path.join(output_dir(), "Cards", "run_card.dat")
    try:
        with open(card, errors="replace") as f:
            for line in f:
                if line.lstrip().startswith("#"):
                    continue
                m = ANALYSIS_RE.match(line.rstrip("\n"))
                if m:
                    return m.group(1).strip("'\"")
    except IOError:
        pass
    return DEFAULT_ANALYSIS


def update_analysis():
    """Check the analysis file of the run_card and write Source/analysis.mk."""
    name = card_analysis()
    stem, ext = os.path.splitext(name)
    if ext != ".f" or os.path.basename(name) != name or not stem:
        sys.exit(f"run_card.dat: analysis = {name}: give the name of a .f file "
                 f"in Common_Files/ (e.g. {DEFAULT_ANALYSIS})")
    if not os.path.isfile(os.path.join(output_dir(), "Common_Files", name)):
        sys.exit(f"run_card.dat: analysis = {name}, but Common_Files/{name} does not exist")
    if name != DEFAULT_ANALYSIS:
        # makefiles written before the analysis became a run_card parameter
        # would silently compile analysis.f
        old = [p for p in glob.glob(os.path.join(output_dir(), "*", "SubProcesses", "P*", "makefile"))
               if "$(ANALYSIS).o" not in open(p, errors="replace").read()]
        if old:
            sys.exit(f"run_card.dat: analysis = {name}, but the makefiles of this output "
                     f"(e.g. {relpath(old[0])}) always compile analysis.f: regenerate the "
                     f"output, or use analysis.f")
    text = ("# written by bin/run_all.py from 'analysis' in Cards/run_card.dat\n"
            f"ANALYSIS = {stem}\n")
    path = analysis_mk()
    try:
        with open(path) as f:
            old_text = f.read()
    except IOError:
        old_text = None
    if old_text != text:
        with open(path, "w") as f:
            f.write(text)
        print(f"Analysis: Common_Files/{name} (Source/analysis.mk updated)")


def make_executables(p):
    """Build the executables of the 'all' rule of p (the libraries are built
    beforehand, serially, by make_libs_serially)."""
    targets = make_targets_without_libs(p)
    if targets:
        run("make " + " ".join(targets), p, compile_log(p), append=True)
    else:
        run("make", p, compile_log(p), append=True)
    return p


def collect_p1_paths(pattern):
    paths = []
    for path in sorted(glob.glob(pattern)):
        paths.extend(sorted(glob.glob(f"{path}/P1_*")))
    return paths


def unsupported_reason(p):
    """Why the P1_* directory p cannot be built and run yet (None if it can):
    the double virtual of a loop-induced process (no Born, e.g. e+ e- > g g)
    is generated without its integrand NNLO_VV_<proc>.f."""
    if contribution_of(p) == "VV" and not glob.glob(os.path.join(p, "NNLO_VV_*.f")):
        return "loop-induced process (no Born): its double virtual is not generated yet"
    return None


def usable_p1_paths(label, pattern, quiet=False):
    """The P1_* directories of the contribution label that can be built and
    run (see unsupported_reason), printing the others unless quiet."""
    paths = []
    for p in collect_p1_paths(pattern):
        reason = unsupported_reason(p)
        if reason is None:
            paths.append(p)
        elif not quiet:
            print(f"--- {label}: skipping {short(p)}: {reason}")
    return paths


# ---------------- results bookkeeping ----------------
# Each executable writes results_<tag>.log and seed_<iseed>_plot_<tag>.dat in
# the directory where it runs (P1_*, or P1_*/sector_<i>_<j> for the real
# emission). The files produced by the last *complete* run of each
# contribution (B, V, R) are recorded in Events/run_manifest.json, and
# Events/collect.py only uses those: other files left in the
# P1_* directories (other seeds, saved copies, sectors that no longer exist)
# are ignored. The entry of a contribution is removed when its run starts and
# written back only if all its executables succeed.
def manifest_path():
    return os.path.join(output_dir(), "Events", "run_manifest.json")


def load_manifest():
    try:
        with open(manifest_path()) as f:
            manifest = json.load(f)
    except (IOError, ValueError):
        manifest = {}
    manifest.setdefault("format", 1)
    manifest.setdefault("contributions", {})
    return manifest


def save_manifest(manifest):
    path = manifest_path()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(manifest, f, indent=1, sort_keys=True)
    os.replace(tmp, path)


# Integrated counterterms of the virtual (VC = I + J + C): when n_VC_folds > 1
# in the run_card, the virtual executable of each NLO_V P1_* directory is run
# twice, as 'virtual' (loop only, results_V.log) and as 'virtual --counterterms'
# (I + J + C only, with n_VC_folds times the calls, results_VC.log); both are
# part of the contribution V, which collect.py sums.
VC_TASK = "virtual --counterterms"
N_VC_FOLDS_RE = re.compile(r"^\s*N_VC_FOLDS\s*=\s*(\d+)", re.IGNORECASE | re.MULTILINE)


def vc_split():
    """True if I + J + C are integrated separately (n_VC_folds > 1 in
    Source/run_card.inc)."""
    try:
        with open(run_card_include()) as f:
            m = N_VC_FOLDS_RE.search(f.read())
    except IOError:
        return False
    return bool(m) and int(m.group(1)) > 1


def vc_extra_tasks(label, p, exe):
    """Extra executables run for exe of the P1_* directory p (see VC_TASK)."""
    if label == "V" and exe == "virtual" and vc_split():
        return [VC_TASK]
    return []


def log_name(exe):
    """log_<executable>.txt, with the arguments in the name ('virtual
    --counterterms' -> log_virtual_counterterms.txt)."""
    return "log_" + "_".join(exe.replace("-", " ").split()) + ".txt"


# contribution directories, as named by the exporter (NNLO first: 'NLO_R_'
# would not tell them apart, but 'NNLO_RR_x_...' does not start with 'NLO_')
CONTRIBUTION_PREFIXES = (("NNLO_RR_", "RR"), ("NNLO_RV_", "RV"), ("NNLO_VV_", "VV"),
                         ("NLO_R_", "R"), ("NLO_V_", "V"), ("LO_", "B"))


def contribution_of(p):
    """Contribution (B, V, R, VV, RV, RR) of the P1_* directory p (or of one of
    its sector sub-folders), from the name of its contribution directory;
    None if not found."""
    for part in reversed(os.path.abspath(p).split(os.sep)):
        for prefix, label in CONTRIBUTION_PREFIXES:
            if part.startswith(prefix):
                return label
    return None


def output_tag(exe, p=None):
    """'Born' -> 'B', 'virtual' -> 'V', 'virtual --counterterms' -> 'VC',
    'double_virtual' -> 'VV', 'sector_3_4' -> 'R_3_4' (NLO_R) or 'RV_3_4'
    (NNLO_RV, in the directory p), 'sector_3_4_4_5' -> 'RR_3_4_4_5'"""
    if exe == "Born":
        return "B"
    if exe == "virtual":
        return "V"
    if exe == VC_TASK:
        return "VC"
    if exe == "double_virtual":
        return "VV"
    if exe.startswith("sector_"):
        label = contribution_of(p) if p is not None else None
        return (label if label in ("RR", "RV") else "R") + "_" + exe[len("sector_"):]
    raise ValueError(f"unknown executable '{exe}'")


def relpath(path):
    return os.path.relpath(os.path.abspath(path), output_dir())


def run_executable(task):
    """Run one executable and return the files it has written."""
    p, exe = task
    start = time.time() - 1.0  # tolerance for the file-system time resolution
    run(f"./{exe}", exe_dir(p, exe), os.path.join(exe_dir(p, exe), log_name(exe)))
    return executable_outputs(p, exe, start)


def executable_outputs(p, exe, start):
    """results_<tag>.log and the plot written by exe since start."""
    p = exe_dir(p, exe)
    tag = output_tag(exe, p)
    results = os.path.join(p, f"results_{tag}.log")
    if not (os.path.isfile(results) and os.path.getmtime(results) >= start):
        raise RuntimeError(f"{exe} in {p} did not write results_{tag}.log")
    plots = [f for f in glob.glob(os.path.join(p, f"seed_*_plot_{tag}.dat"))
             if os.path.getmtime(f) >= start]
    if not plots:
        raise RuntimeError(f"{exe} in {p} did not write seed_*_plot_{tag}.dat")
    plot = max(plots, key=os.path.getmtime)
    return {"dir": relpath(p), "executable": exe,
            "results": relpath(results), "results_mtime": os.path.getmtime(results),
            "plot": relpath(plot), "plot_mtime": os.path.getmtime(plot)}


def timed_call(fn, item):
    start = time.time()
    return fn(item), time.time() - start


# ---------------- warm-up and main phases ----------------
# For the contributions in TWO_PHASE (by default; --equal-calls switches it
# off), each executable runs twice: './<exe> --warmup' runs the warm-up of its
# vegas grids and writes warmup_<tag>.dat (standard deviation per point s of
# each of its channels, measured on the adapted grids, and CPU time per call
# c); when the warm-ups of all the executables of the contribution are over,
# the calls per iteration of the main runs are shared among them as
# N ~ S/sqrt(c), S = sum of s over the channels of the executable (the
# weights that minimise the total error at fixed CPU time), keeping the
# total number of calls of the default ones (npoints_<X> per executable,
# divided among the sectors for R, RV, RR), at least min(1000 nch, default) each,
# and written to main_calls_<tag>.dat (for V,
# the loop and, with n_VC_folds > 1, the I + J + C executables 'virtual
# --counterterms' are shared separately); then
# './<exe> --main' runs the main integration from the saved grids and state
# of the random numbers. With the default calls, warm-up + main give exactly
# the results of a single run of the executable.
# In the NNLO contributions the minimum number of calls is a tenth of the
# default one, if larger than the above: the weights of RR - K have rare
# large values, and a short warm-up can underestimate s. For the same reason
# s is there the median over the warm-up iterations after the first one, and
# not their average: a single large weight in one iteration would otherwise
# give an executable many more calls than it needs.
# The main runs of a contribution start in order of expected CPU time, the
# longest first, so that no long one is left alone at the end.
TWO_PHASE = ("B", "V", "R", "VV", "RV", "RR")
CALL_FLOOR = 1000
NNLO_FLOOR = 0.1
NNLO_LABELS = ("VV", "RV", "RR")


def warmup_file(p, exe):
    return os.path.join(exe_dir(p, exe), f"warmup_{output_tag(exe, p)}.dat")


def main_calls_file(p, exe):
    return os.path.join(exe_dir(p, exe), f"main_calls_{output_tag(exe, p)}.dat")


def read_warmup(path):
    """nch, default main calls per iteration, main iterations, warm-up calls,
    CPU time per call and the standard deviations per point s of the
    channels, from warmup_<tag>.dat."""
    with open(path) as f:
        lines = f.read().split("\n")
    if not lines or not lines[0].strip().startswith("MADNKLO_WARMUP"):
        raise RuntimeError(f"{relpath(path)}: not a warm-up file")
    head = lines[1].split()
    nch, ndim, ndmx = int(head[0]), int(head[1]), int(head[2])
    ncl, nit = int(head[3]), int(head[4])
    ncalls, cpu = float(head[5].replace("D", "E")), float(head[6].replace("D", "E"))
    nxi = ndmx * ndim
    rows_xi = (nxi + 3) // 4
    s, i = [], 2
    for _ in range(nch):
        s.append(float(lines[i].split()[0].replace("D", "E")))
        i += 1 + rows_xi
    return {"nch": nch, "ncl": ncl, "nit": nit, "ncalls": ncalls, "cpu": cpu, "s": s}


def median_spread(p, exe, nch):
    """Standard deviation per point of each of the nch channels, median over
    the warm-up iterations after the first one (if there are more), from the
    'sd/point' lines of the log of the channels. None if some are missing."""
    tag = output_tag(exe, p)
    path = os.path.join(exe_dir(p, exe), "VV_chan.log" if tag == "VV" else f"chan_{tag}.log")
    values = [[] for _ in range(nch)]
    try:
        with open(path) as f:
            for line in f:
                if "warmup: channel, itn, calls, sd/point =" in line:
                    ich, _, _, s = line.split("=")[1].split()
                    values[int(ich) - 1].append(float(s.replace("D", "E")))
    except (OSError, ValueError, IndexError):
        return None
    if not all(values):
        return None
    return [statistics.median(v[1:] or v) for v in values]


def run_warmup(task):
    p, exe = task
    d = exe_dir(p, exe)
    start = time.time() - 1.0
    run(f"./{exe} --warmup", d, os.path.join(d, log_name(exe)))
    path = warmup_file(p, exe)
    if not (os.path.isfile(path) and os.path.getmtime(path) >= start):
        raise RuntimeError(f"{exe} in {d} did not write {os.path.basename(path)}")
    info = read_warmup(path)
    if output_tag(exe, p).split("_")[0] in NNLO_LABELS:
        s = median_spread(p, exe, info["nch"])
        if s is None:
            print(f"    {exe} in {short(p)}: no warm-up iterations in its log, "
                  f"average error used to share the calls", flush=True)
        elif sum(s) > 0:
            info["s"] = s
    return info


def run_main(task):
    p, exe = task
    d = exe_dir(p, exe)
    start = time.time() - 1.0
    run(f"./{exe} --main", d, os.path.join(d, log_name(exe)), append=True)
    return executable_outputs(p, exe, start)


def allocate_calls(infos, min_fraction=0.0):
    """Main calls per iteration of the executables (infos: {task: warm-up
    info}), see above; at least min_fraction times the default ones.
    Returns {task: calls}."""
    tasks = list(infos)
    cpu_min = min([i["cpu"] for i in infos.values() if i["cpu"] > 0] or [1.0])
    data = {}
    for t in tasks:
        i = infos[t]
        c = i["cpu"] if i["cpu"] > 0 else cpu_min
        S = sum(x for x in i["s"] if x > 0 and math.isfinite(x))
        floor = min(max(CALL_FLOOR * i["nch"], int(min_fraction * i["ncl"])), i["ncl"])
        data[t] = {"c": c, "nit": i["nit"], "S": S, "floor": floor, "def": i["ncl"]}
    # the total number of main calls (sum of the defaults) is kept
    budget = sum(d["nit"] * d["def"] for d in data.values())
    if not any(d["S"] > 0 for d in data.values()):
        return {t: data[t]["def"] for t in tasks}
    free = [t for t in tasks if data[t]["S"] > 0]
    fixed = {t: data[t]["floor"] for t in tasks if data[t]["S"] <= 0}
    while True:
        left = budget - sum(data[t]["nit"] * n for t, n in fixed.items())
        w = {t: data[t]["S"] / math.sqrt(data[t]["c"]) for t in free}
        denom = sum(data[t]["nit"] * w[t] for t in free)
        lam = left / denom if denom > 0 else 0.0
        low = [t for t in free if lam * w[t] < data[t]["floor"]]
        if not low:
            break
        for t in low:
            fixed[t] = data[t]["floor"]
            free.remove(t)
        if not free:
            break
    calls = dict(fixed)
    for t in free:
        calls[t] = max(data[t]["floor"], int(round(lam * w[t])))
    return calls


def write_allocation(label, infos, calls):
    """main_calls_<tag>.dat of each executable, and a summary in
    Events/alloc_<label>.txt."""
    for (p, exe), n in calls.items():
        with open(main_calls_file(p, exe), "w") as f:
            f.write(f"{n}\n")
    path = os.path.join(output_dir(), "Events", f"alloc_{label}.txt")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    budget = sum(i["cpu"] * i["nit"] * i["ncl"] for i in infos.values())
    used = sum(infos[t]["cpu"] * infos[t]["nit"] * calls[t] for t in calls)
    ndef = sum(i["ncl"] for i in infos.values())
    nused = sum(calls.values())
    with open(path, "w") as f:
        f.write(f"# {label}: main calls per iteration shared among {len(calls)} executables, "
                f"N ~ S/sqrt(c) (see run_all.py)\n")
        f.write(f"# main calls per iteration: default {ndef}, shared {nused}\n")
        f.write(f"# CPU of the main runs (estimate from the warm-ups): default {budget:.4g} s, "
                f"shared {used:.4g} s\n")
        f.write(f"# {'executable':<60} {'S':>12} {'c [s]':>11} {'default':>9} {'calls':>9}\n")
        for (p, exe) in sorted(calls, key=lambda t: short(os.path.join(*t))):
            i = infos[(p, exe)]
            f.write(f"  {short(os.path.join(p, exe)):<60} {sum(i['s']):12.5g} {i['cpu']:11.4g} "
                    f"{i['ncl']:9d} {calls[(p, exe)]:9d}\n")
    ratios = [calls[t] / infos[t]["ncl"] for t in calls if infos[t]["ncl"] > 0]
    print(f"--- {label}: main calls shared among {len(calls)} executables from their warm-ups "
          f"(calls/default between {min(ratios):.2g} and {max(ratios):.2g}; {relpath(path)})",
          flush=True)


# ---------------- scheduling ----------------
# All the contributions of the mode share one set of n process slots. The
# libraries are built first, serially, for all the P1_* directories (they
# rebuild the shared Source, see make_libs_serially). Then the P1_* directories
# are compiled, at most compile_jobs at the same time, and each executable
# starts as soon as its directory is compiled and a slot is free: free slots go
# to compilation first, then to the executables in the order RV, RR, V, R,
# VV, B (the slowest first: the real-virtual and the virtuals call MadLoop,
# the double real has many sectors). So, e.g., the real-emission sectors run
# while the virtuals are still compiling or running. A failure in one
# contribution does not stop the others; each contribution is recorded in the
# manifest as soon as all its executables have succeeded.
# --sequential runs the contributions one after the other, as before.
RUN_ORDER = ("RV", "RR", "V", "R", "VV", "B")


def schedule(labels, n, compile_jobs, run_fn, run_verb, exe_filter=None, label_done=None,
             extra_tasks=None, two_phase=()):
    """Build and run the executables of the contributions labels (see above).
    run_fn((p, exe)) runs one executable; exe_filter(exe) selects the
    executables (default all); label_done(label, state) is called when all
    the tasks of a contribution are over; extra_tasks(label, p, exe) gives
    more executables to run after exe (see VC_TASK); the contributions in
    two_phase run each executable as warm-up, then, when all their warm-ups
    are over, main (see TWO_PHASE). Returns {label: state}, state =
    {"tasks": [(p, exe), ...], "results": {(p, exe): result}, "failed": [names]}."""
    order = sorted(labels, key=RUN_ORDER.index)
    paths = {}
    for label in order:
        paths[label] = usable_p1_paths(label, CONTRIBUTIONS[label])
        if not paths[label]:
            print(f"--- {label}: no P1_* directories found for {CONTRIBUTIONS[label]}")
    order = [label for label in order if paths[label]]
    all_paths = [p for label in order for p in paths[label]]
    if not all_paths:
        return {}
    where = "" if verbose() else " (make output in P1_*/compile.log)"
    print(f"--- libraries, {len(all_paths)} P1_* directories one at a time{where}")
    make_libs_serially(all_paths)

    state = {}
    for label in order:
        tasks = [(p, exe) for p in paths[label] for exe in (make_targets_without_libs(p) or [])
                 if exe_filter is None or exe_filter(exe)]
        if extra_tasks is not None:
            tasks = [(p, e) for p, exe in tasks for e in [exe] + extra_tasks(label, p, exe)]
        phases = 2 if label in two_phase else 1
        state[label] = {"tasks": tasks, "results": {}, "failed": [], "phases": phases,
                        "left": len(paths[label]) + phases * len(tasks),
                        "warm_left": len(tasks) if phases == 2 else 0, "warmups": {}}
    n_tasks = sum(st["phases"] * len(st["tasks"]) for st in state.values())
    slots, compile_slots = max(1, n), max(1, min(n, compile_jobs))
    output = "" if verbose() else f", output in log_<executable>{'_test' if run_verb == 'tested' else ''}.txt"
    print(f"--- compiling {len(all_paths)} P1_* directories ({compile_slots} at a time) and "
          f"running their {n_tasks} executables as soon as they are compiled: "
          f"{slots} processes at a time, order {', '.join(order)}{output}")

    names = [short(p) for p in all_paths] + [short(os.path.join(*t)) for label in order
                                             for t in state[label]["tasks"]]
    width = max(len(name) for name in names)
    counters = {"compile": [0, len(all_paths)], "run": [0, n_tasks]}
    compile_queue = deque((label, p) for label in order for p in paths[label])
    ready, seq = [], itertools.count()
    running, n_compiling = {}, 0

    def finished(label):
        st = state[label]
        st["left"] -= 1
        if st["left"] == 0 and label_done is not None:
            label_done(label, st)

    def warmup_over(label):
        """All the warm-ups of label are over: share the main calls and queue
        the main runs."""
        st = state[label]
        pools, cost = {}, {}
        for task, info in st["warmups"].items():
            pools.setdefault("VC" if task[1] == VC_TASK else label, {})[task] = info
        for pool, infos in sorted(pools.items()):
            calls = allocate_calls(infos, NNLO_FLOOR if label in NNLO_LABELS else 0.0)
            write_allocation(pool, infos, calls)
            cost.update({t: infos[t]["cpu"] * infos[t]["nit"] * calls[t] for t in calls})
        for task in sorted(cost, key=lambda t: (-cost[t], t)):
            heapq.heappush(ready, (RUN_ORDER.index(label), next(seq), label, ("main", task)))

    with ProcessPoolExecutor(max_workers=slots) as executor:
        while compile_queue or ready or running:
            while len(running) < slots:
                if compile_queue and n_compiling < compile_slots:
                    label, p = compile_queue.popleft()
                    future = executor.submit(timed_call, make_executables, p)
                    running[future] = ("compile", label, p)
                    n_compiling += 1
                elif ready:
                    _, _, label, (phase, task) = heapq.heappop(ready)
                    fn = {"warmup": run_warmup, "main": run_main}.get(phase, run_fn)
                    future = executor.submit(timed_call, fn, task)
                    running[future] = (phase, label, task)
                else:
                    break
            done, _ = wait(running, return_when=FIRST_COMPLETED)
            for future in done:
                kind, label, item = running.pop(future)
                st = state[label]
                if kind == "compile":
                    n_compiling -= 1
                    name, verb = short(item), "compiled"
                else:
                    name = short(os.path.join(*item))
                    verb = "warmed up" if kind == "warmup" else run_verb
                    kind, phase = "run", kind
                counter = counters[kind]
                counter[0] += 1
                k = f"{counter[0]:>{len(str(n_tasks if kind == 'run' else len(all_paths)))}}/{counter[1]}"
                try:
                    result, seconds = future.result()
                except Exception as e:
                    print(f"    [{k}] FAILED    {name}: {e}", flush=True)
                    st["failed"].append(name)
                    if kind == "compile":
                        # its executables cannot run
                        skipped = [t for t in st["tasks"] if t[0] == item]
                        counters["run"][1] -= st["phases"] * len(skipped)
                        st["left"] -= st["phases"] * len(skipped)
                        if st["phases"] == 2:
                            st["warm_left"] -= len(skipped)
                            if st["warm_left"] == 0:
                                warmup_over(label)
                    elif phase == "warmup":
                        # its main run is skipped
                        counters["run"][1] -= 1
                        st["left"] -= 1
                        st["warm_left"] -= 1
                        if st["warm_left"] == 0:
                            warmup_over(label)
                    finished(label)
                    continue
                print(f"    [{k}] {verb:<9} {name:<{width}}  {seconds:7.1f} s", flush=True)
                if kind == "compile":
                    first = "warmup" if st["phases"] == 2 else "run"
                    for task in st["tasks"]:
                        if task[0] == item:
                            heapq.heappush(ready, (RUN_ORDER.index(label), next(seq), label,
                                                   (first, task)))
                elif phase == "warmup":
                    st["warmups"][item] = result
                    st["warm_left"] -= 1
                    if st["warm_left"] == 0:
                        warmup_over(label)
                else:
                    st["results"][item] = result
                finished(label)
    return state


def record_contribution(label, st):
    """Manifest entry of a contribution whose executables all succeeded."""
    if st["failed"]:
        print(f"--- {label}: {len(st['failed'])} failure(s), not recorded in "
              f"{relpath(manifest_path())}", flush=True)
        return
    manifest = load_manifest()
    manifest["contributions"][label] = {
        "finished": time.strftime("%Y-%m-%d %H:%M:%S"),
        "runs": [st["results"][task] for task in st["tasks"]],
    }
    save_manifest(manifest)
    print(f"--- {label}: done, {len(st['tasks'])} results recorded in "
          f"{relpath(manifest_path())}", flush=True)


def run_mode(labels, n, compile_jobs, sequential, equal_calls=False):
    """Run the contributions labels: all together (default) or one after the
    other (sequential, stopping at the first failure)."""
    manifest = load_manifest()
    for label in labels:
        manifest["contributions"].pop(label, None)
    save_manifest(manifest)
    groups = [[label] for label in labels] if sequential else [list(labels)]
    failed = []
    for group in groups:
        print(f"=== Running {' + '.join(NAMES[label] for label in group)}"
              + (" (in parallel)" if len(group) > 1 else "") + " ===")
        state = schedule(group, n, compile_jobs, run_executable, "done",
                         label_done=record_contribution, extra_tasks=vc_extra_tasks,
                         two_phase=() if equal_calls else TWO_PHASE)
        failed += [label for label in group if state.get(label, {}).get("failed")]
        if failed:
            break
    if failed:
        recorded = [label for label in labels if label in load_manifest()["contributions"]]
        raise RuntimeError(
            f"failures in {', '.join(NAMES[label] for label in failed)} (see the FAILED "
            f"lines above)" + (f"; recorded: {', '.join(recorded)} (collect them with "
                               f"'python3 Events/collect.py <MODE>')" if recorded else ""))


# ---------------- contributions ----------------
CONTRIBUTIONS = {
    "B": "../LO_*/SubProcesses",
    "V": "../NLO_V_*/SubProcesses",
    "R": "../NLO_R_*/SubProcesses",
    "VV": "../NNLO_VV_*/SubProcesses",
    "RV": "../NNLO_RV_*/SubProcesses",
    "RR": "../NNLO_RR_*/SubProcesses",
}
MODES = {
    "B": ["B"],
    "V": ["V"],
    "R": ["R"],
    "NLOcorr": ["V", "R"],
    "NLO": ["B", "V", "R"],
    "VV": ["VV"],
    "RV": ["RV"],
    "RR": ["RR"],
    "NNLOcorr": ["VV", "RV", "RR"],
    "NNLO": ["B", "V", "R", "VV", "RV", "RR"],
}
NAMES = {"B": "LO (Born)", "V": "NLO_V (Virtual)", "R": "NLO_R (Real)",
         "VV": "NNLO_VV (Double virtual)", "RV": "NNLO_RV (Real-virtual)",
         "RR": "NNLO_RR (Double real)"}
MODES_HELP = ("B = Born, V = Virtual, R = Real, NLOcorr = V+R, NLO = B+V+R; "
              "VV = double virtual, RV = real-virtual, RR = double real, "
              "NNLOcorr = VV+RV+RR, NNLO = B+V+R+VV+RV+RR")


# ---------------- test-only mode ----------------
# 'run_all.py <mode> --test_only' compiles as usual, then runs each tested
# executable with '--test_only' (which can also be done by hand in the P1_*
# directory, './virtual --test_only', or in the sector folder,
# 'cd sector_3_4; ./sector_3_4 --test_only'): the executables only write
# their test logs, then stop, without integrating and without touching
# results_*.log, the plots or Events/run_manifest.json:
#   virtual (NLO_V)            test_poles_V.log      poles of V+I
#   sector_<i>_<j> (NLO_R)     testR_<i>_<j>.log     IR limits of R-K
#   double_virtual (NNLO_VV)   test_poles_VV.log     poles of VV+I2+IRV
#   sector_<i>_<j> (NNLO_RV)   testRV_<i>_<j>.log    IR limits of RV-KRV
#                              testI1_I12_<i>_<j>.log  IR limits of I1-I12
#                              poles_RV_<i>_<j>.log  poles of RV+I1, KRV+I12
#   sector_<i>_<j>_<k>_<l> (NNLO_RR)  testRR_<i>_<j>_<k>_<l>.log  IR limits of RR-K
# The NNLO executables test the same points as at the start of a normal run
# (the first 20 calls of the integrand that pass the cuts).
TESTED = ("V", "R", "VV", "RV", "RR")


def is_tested(exe):
    """Executables with tests (all but the Born)."""
    return exe in ("virtual", "double_virtual") or exe.startswith("sector_")


def test_log_names(p, exe):
    """Names of the test logs of executable exe of the P1_* directory p."""
    if exe == "virtual":
        return ["test_poles_V.log"]
    if exe == "double_virtual":
        return ["test_poles_VV.log"]
    if exe.startswith("sector_"):
        sec = exe[len("sector_"):]
        label = contribution_of(p)
        if label == "RR":
            return [f"testRR_{sec}.log"]
        if label == "RV":
            return [f"testRV_{sec}.log", f"testI1_I12_{sec}.log", f"poles_RV_{sec}.log"]
        return [f"testR_{sec}.log"]
    return []


def test_executable(task):
    p, exe = task
    d = exe_dir(p, exe)
    start = time.time() - 1.0
    run(f"./{exe} --test_only", d, os.path.join(d, f"log_{exe}_test.txt"))
    logs = []
    for name in test_log_names(p, exe):
        log = os.path.join(d, name)
        if not (os.path.isfile(log) and os.path.getmtime(log) >= start):
            raise RuntimeError(f"{exe} in {d} did not write {name}")
        logs.append(log)
    return logs


def test_log_kind(log):
    """'poles_V', 'poles_VV', 'poles_RV' or 'limits' (testR, testRR, testRV,
    testI1_I12), from the name of the log."""
    name = os.path.basename(log)
    if name == "test_poles_V.log":
        return "poles_V"
    if name == "test_poles_VV.log":
        return "poles_VV"
    if name.startswith("poles_RV_"):
        return "poles_RV"
    return "limits"


def summarize_poles(log):
    """Relative |V+I|/max(|V|,|I|) of the double and single poles, per point."""
    rel = {"Double": [], "Single": []}
    pattern = re.compile(r"\s*(Double|Single) pole V, I, sum\s+(\S+)\s+(\S+)\s+(\S+)")
    with open(log) as f:
        for line in f:
            m = pattern.match(line)
            if not m:
                continue
            v, i, s = (float(x.replace("D", "E")) for x in m.group(2, 3, 4))
            scale = max(abs(v), abs(i))
            rel[m.group(1)].append(abs(s) / scale if scale > 0 else abs(s))
    return rel


POLE_ORDERS = ("Quadruple", "Triple", "Double", "Single")


def summarize_poles_nnlo(log):
    """Relative |sum|/max(|terms|) of each pole, per point, for the NNLO pole
    tests: {(terms, order): [values]}, terms = 'VV+I2+IRV' (test_poles_VV),
    'RV+I1' or 'KRV+I12' (poles_RV)."""
    rel = {}
    pattern = re.compile(r"\s*(Quadruple|Triple|Double|Single)\s+pole\s+([A-Za-z0-9]+(?:,\s*"
                         r"[A-Za-z0-9]+)*),\s*sum\s+(.*)$")
    with open(log) as f:
        for line in f:
            m = pattern.match(line)
            if not m:
                continue
            terms = [t.strip() for t in m.group(2).split(",")]
            try:
                values = [float(x.replace("D", "E")) for x in m.group(3).split()]
            except ValueError:
                continue
            if len(values) != len(terms) + 1:
                continue
            scale = max(abs(v) for v in values[:-1])
            s = values[-1]
            rel.setdefault(("+".join(terms), m.group(1)), []).append(
                abs(s) / scale if scale > 0 else abs(s))
    return rel


# Limits tested by testR_<i>_<j>.f: Si and Cij are singular limits of the
# sector, where R and the counterterm K must agree (|R-K|/|K| -> 0); Cir and
# Cjr are spurious limits (damped by the sector function), where R and K must
# only stay finite. Sj (j soft, tested in the ordered gg sectors) is damped by
# the sector function too, but only by one power: there R*W and K grow like
# 1/lambda, while the soft singularity is 1/lambda**2 (the approach rescales
# zCS and yCS together, measure ~ lambda dlambda). Both are integrable, and
# need not agree: the check is on the growth exponent of |R| and |K|.
# The double real (testRR, sectors_for_RR.py) also tests the spurious limits
# Ckr, Cijr, Cikr. In the NNLO tests (testRR, testRV, testI1_I12) R and K
# grow in the spurious limits too (up to ~1/lambda), so there they are checked
# as the integrable limits: growth exponent at most MAX_INTEGRABLE_POWER.
# Same for the barred limits of the 4-particle sectors, single and double.
DOUBLE_SPURIOUS_LIMITS = ("CikbarCkjbar", "CikbarCljbar", "CjkbarCkjbar", "CjkbarCljbar")
SPURIOUS_LIMITS = ("Cir", "Cjr", "Ckr", "Cijr", "Cikr",
                   "Cikbar", "Cjkbar", "Ckjbar", "Cljbar") + DOUBLE_SPURIOUS_LIMITS
NNLO_LIMIT_LOGS = ("testRR_", "testRV_", "testI1_I12_")
INTEGRABLE_LIMITS = ("Sj",)
# growth exponent p (|X| ~ lambda**-p) above which an integrable limit is
# flagged: 1 is expected, 2 is the non-integrable soft singularity
MAX_INTEGRABLE_POWER = 1.5
# Double spurious limits: measure ~ lambda dlambda, integrable below 1/lambda**2.
# At smaller lambda K is dominated by double precision rounding.
MAX_DOUBLE_SPURIOUS_POWER = 2.0
DOUBLE_SPURIOUS_LAMBDA_MIN = 1e-5
# The NNLO tests use the same limit names (testRV, testI1_I12: Si, Cij
# singular, Cir, Cjr spurious).


def summarize_limits(log):
    """{limit: [rows of one test event, ...]}, rows = (lambda, R, K, rels):
    rels are the relative differences of the Laurent coefficients when the log
    has one column per order (testRV, testI1_I12: |RV-K|/|K| at eps^0, eps^-1,
    eps^-2), () otherwise (one column, recomputed from R and K)."""
    res = {}
    lim, rows = None, []

    def flush():
        if lim is not None and rows:
            res.setdefault(lim, []).append(rows)

    with open(log) as f:
        for line in f:
            if "EVENT NUMBER" in line or line.strip().startswith("LIM ="):
                flush()
                lim = line.split("=", 1)[1].strip() if line.strip().startswith("LIM =") else None
                rows = []
                continue
            parts = line.split()
            if lim is None or len(parts) < 3:
                continue
            try:
                values = [float(x.replace("D", "E")) for x in parts]
            except ValueError:
                continue
            lam, r, k = values[:3]
            rels = tuple(values[3:]) if len(values) >= 5 else ()
            rows.append((lam, r, k, rels))
    flush()
    return res


def row_rel(row):
    """Relative difference of R and K in one row (the largest over the
    Laurent coefficients when the log gives them)."""
    lam, r, k, rels = row
    if rels:
        return max(abs(x) for x in rels)
    return abs(r - k) / abs(k) if k != 0.0 else float("inf")


def is_nnlo_limit_log(log):
    return os.path.basename(log).startswith(NNLO_LIMIT_LOGS)


def check_limit(lim, events, tol, nnlo=False):
    """(value, ok, n_ok) for one limit over all its test events. Singular
    limits: the best |R-K|/|K| along the approach, worst event (n_ok: the
    events within tol). Spurious limits: the largest growth of |R| or |K| from
    lambda ~ 1e-2 to the smallest lambda (finite: ~1). Integrable limits: the
    largest growth exponent p of |R| or |K| (|X| ~ lambda**-p) over the same
    range. nnlo: the spurious limits are checked as the integrable ones (NNLO
    test logs, see SPURIOUS_LIMITS); the double ones down to
    DOUBLE_SPURIOUS_LAMBDA_MIN, with exponent below MAX_DOUBLE_SPURIOUS_POWER."""
    double = nnlo and lim.startswith(DOUBLE_SPURIOUS_LIMITS)
    spurious = lim.startswith(SPURIOUS_LIMITS)
    integrable = lim.startswith(INTEGRABLE_LIMITS) or (nnlo and spurious)
    worst = 0.0
    n_ok = 0
    for rows in events:
        if integrable:
            ref = min(rows, key=lambda row: abs(math.log10(abs(row[0]) or 1e-300) + 2))
            last = rows[-1]
            if double:
                last = min(rows, key=lambda row: abs(math.log10(abs(row[0]) or 1e-300)
                                                     - math.log10(DOUBLE_SPURIOUS_LAMBDA_MIN)))
            if not (ref[0] and last[0]) or abs(ref[0]) <= abs(last[0]):
                continue
            decades = math.log10(abs(ref[0]) / abs(last[0]))
            for i in (1, 2):
                if ref[i] and last[i]:
                    worst = max(worst, math.log10(abs(last[i]) / abs(ref[i])) / decades)
        elif spurious:
            ref = min(rows, key=lambda row: abs(math.log10(abs(row[0]) or 1e-300) + 2))
            last = rows[-1]
            growth = max(abs(last[1]) / abs(ref[1]) if ref[1] else 0.0,
                         abs(last[2]) / abs(ref[2]) if ref[2] else 0.0)
            worst = max(worst, growth)
        else:
            rels = [row_rel(row) for row in rows if row[2] != 0.0]
            best = min(rels) if rels else float("inf")
            worst = max(worst, best)
            n_ok += best <= tol
    if double:
        return worst, worst < MAX_DOUBLE_SPURIOUS_POWER, n_ok
    if integrable:
        return worst, worst <= MAX_INTEGRABLE_POWER, n_ok
    if spurious:
        return worst, worst <= 10.0, n_ok
    return worst, worst <= tol, n_ok


def test_header(title, tol_poles, tol_limits):
    return [f"{title}, {time.strftime('%Y-%m-%d %H:%M:%S')}",
            f"tolerances: poles {tol_poles:g} (|V+I|/max(|V|,|I|), and the same with "
            f"the terms of each NNLO pole test), "
            f"limits {tol_limits:g} (best |R-K|/|K| along the approach, worst event, "
            f"the largest over the Laurent coefficients when the log has them; "
            f"spurious limits {', '.join(SPURIOUS_LIMITS)}: R and K must stay finite "
            f"(NLO) or grow at most as lambda^-{MAX_INTEGRABLE_POWER:g} (NNLO), the double "
            f"ones {', '.join(DOUBLE_SPURIOUS_LIMITS)} slower than "
            f"lambda^-{MAX_DOUBLE_SPURIOUS_POWER:g} down to lambda = "
            f"{DOUBLE_SPURIOUS_LAMBDA_MIN:g}; "
            f"integrable limit Sj: R and K must grow at most as "
            f"lambda^-{MAX_INTEGRABLE_POWER:g}, 1 expected)", ""]


def summarize_test_log(exe, log, tol_poles, tol_limits, show_time=False):
    """(line, ok) summarizing the test log log of executable exe."""
    where = relpath(log)
    if show_time:
        where += " (" + time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(log))) + ")"
    kind = test_log_kind(log)
    if kind == "poles_V":
        rel = summarize_poles(log)
        if not rel["Double"]:
            return f"[CHECK] {where}: no pole tests found", False
        worst = max(rel["Double"] + rel["Single"])
        ok = worst <= tol_poles
        return (f"[{'OK' if ok else 'CHECK':5}] {where}: {len(rel['Double'])} points, max relative "
                f"V+I: double pole {max(rel['Double']):.2e}, "
                f"single pole {max(rel['Single'] + [0.0]):.2e}"), ok
    if kind in ("poles_VV", "poles_RV"):
        rel = summarize_poles_nnlo(log)
        if not rel:
            return f"[CHECK] {where}: no pole tests found", False
        groups = []
        for terms, _ in rel:
            if terms not in groups:
                groups.append(terms)
        parts, worst, n_points = [], 0.0, 0
        for terms in groups:
            orders = [o for o in POLE_ORDERS if (terms, o) in rel]
            n_points = max(n_points, max(len(rel[(terms, o)]) for o in orders))
            worst = max([worst] + [max(rel[(terms, o)]) for o in orders])
            parts.append(f"{terms}: " + ", ".join(f"{o.lower()} {max(rel[(terms, o)]):.2e}"
                                                  for o in orders))
        ok = worst <= tol_poles
        return (f"[{'OK' if ok else 'CHECK':5}] {where}: {n_points} points, max relative "
                + "; ".join(parts)), ok
    res = summarize_limits(log)
    if not res:
        return f"[CHECK] {where}: no limit tests found", False
    parts = []
    all_ok = True
    nnlo = is_nnlo_limit_log(log)
    for lim, events in res.items():
        value, ok, n_ok = check_limit(lim, events, tol_limits, nnlo)
        all_ok = all_ok and ok
        if lim.startswith(INTEGRABLE_LIMITS) or (nnlo and lim.startswith(SPURIOUS_LIMITS)):
            parts.append(f"{lim} ~lambda^-{value:.1f}" + (" integrable" if ok else "(!)"))
        elif lim.startswith(SPURIOUS_LIMITS):
            parts.append(f"{lim} " + ("finite" if ok else f"grows x{value:.1e}(!)"))
        else:
            parts.append(f"{lim} {value:.1e}" + ("" if ok else f"(!) [{n_ok}/{len(events)} ok]"))
    return f"[{'OK' if all_ok else 'CHECK':5}] {where}: " + ", ".join(parts), all_ok


def limit_details(log):
    """Approach to the limits of one test log: one table per limit, with,
    for each lambda, the worst and the median of |R-K|/|K| over the test
    events (8 significant digits)."""
    res = summarize_limits(log)
    if not res:
        return []
    lines = [relpath(log)]
    for lim, events in res.items():
        table = {}
        for rows in events:
            for row in rows:
                lam = row[0]
                if not lam:
                    continue
                key = round(math.log10(abs(lam)), 3)
                table.setdefault(key, []).append(row_rel(row))
        multi = any(row[3] for rows in events for row in rows)
        if lim.startswith(INTEGRABLE_LIMITS):
            kind = ("integrable limit: R and K must grow slower than 1/lambda^2, "
                    "|R-K|/|K| need not vanish")
        elif lim.startswith(SPURIOUS_LIMITS) and is_nnlo_limit_log(log):
            kind = (f"spurious limit: R and K must grow at most as "
                    f"lambda^-{MAX_INTEGRABLE_POWER:g}, |R-K|/|K| need not vanish")
        elif lim.startswith(SPURIOUS_LIMITS):
            kind = "spurious limit: R and K are only required to stay finite"
        else:
            kind = "singular limit: |R-K|/|K| -> 0"
        lines.append(f"  limit {lim} ({kind})")
        lines.append(f"    |R-K|/|K| at each lambda, over the {len(events)} test events"
                     + (" (largest over the Laurent coefficients)" if multi else ""))
        lines.append(f"    {'lambda':>8}   {'worst':>15}   {'median':>15}")
        lines.append("    " + "-" * 44)
        for key in sorted(table, reverse=True):
            vals = sorted(table[key])
            lines.append(f"    {10 ** key:8.0e}   {vals[-1]:15.7e}   {vals[len(vals) // 2]:15.7e}")
        lines.append("")
    return lines


def details_section(entries):
    """Detailed approach to the limits for the test logs with IR limits,
    entries = [(exe, log), ...]; appended after the summary."""
    lines = []
    for exe, log in entries:
        if test_log_kind(log) == "limits":
            lines.extend(limit_details(log))
    if lines:
        lines = ["", "=" * 78, "Details: approach to the limits, lambda -> 0", "=" * 78, ""] + lines
    return lines


def run_tests(mode, labels, n, compile_jobs, tol_poles, tol_limits):
    if not any(label in TESTED for label in labels):
        print(f"--- {mode}: nothing to test (no tests for the Born)")
        return
    lines = test_header(f"run_all.py {mode} --test_only", tol_poles, tol_limits)
    n_check = 0
    entries = []
    test_labels = [label for label in labels if label in TESTED]
    if "B" in labels:
        print("--- B: nothing to test")
    print(f"=== Testing {' + '.join(NAMES[label] for label in test_labels)} ===")
    state = schedule(test_labels, n, compile_jobs, test_executable, "tested",
                     exe_filter=is_tested)
    failed = [name for st in state.values() for name in st["failed"]]
    if failed:
        raise RuntimeError(f"{len(failed)} failure(s): " + ", ".join(failed))
    for label in test_labels:
        if label not in state:
            continue
        for task in state[label]["tasks"]:
            p, exe = task
            for log in state[label]["results"][task]:
                line, ok = summarize_test_log(exe, log, tol_poles, tol_limits)
                n_check += not ok
                lines.append(line)
                entries.append((exe, log))
        lines.append("")
    lines.append(f"{n_check} test log(s) to check" if n_check else "all tests within tolerance")
    details = details_section(entries)

    summary = os.path.join(new_run_dir(f"run_{mode}_tests"), "tests.txt")
    with open(summary, "w") as f:
        f.write("\n".join(lines + details) + "\n")
    print("\n" + "\n".join(lines))
    print(f"\nTest summary (with the approach to the limits) written to {relpath(summary)}")


def collect_test_logs(tol_poles, tol_limits, labels=("V", "R")):
    """Summary of the test logs currently present (from 'run_all.py --test_only',
    from the executables run by hand with --test_only, or from the first points
    of a normal run): one line per test log of the current makefiles, with the
    time each log was written; missing logs are listed."""
    lines = test_header("summary of the test logs", tol_poles, tol_limits)
    n_check = 0
    entries = []
    for label in [l for l in TESTED if l in labels]:
        missing = []
        for p in usable_p1_paths(label, os.path.join(output_dir(), CONTRIBUTIONS[label][3:]),
                                 quiet=True):
            for exe in make_targets_without_libs(p) or []:
                for name in test_log_names(p, exe):
                    log = os.path.join(exe_dir(p, exe), name)
                    if not os.path.isfile(log):
                        missing.append(relpath(log))
                        continue
                    line, ok = summarize_test_log(exe, log, tol_poles, tol_limits,
                                                  show_time=True)
                    n_check += not ok
                    lines.append(line)
                    entries.append((exe, log))
        for m in missing:
            lines.append(f"[MISSING] {m}")
        n_check += len(missing)
        lines.append("")
    lines.append(f"{n_check} test log(s) to check" if n_check else "all tests within tolerance")
    return lines + details_section(entries)


def new_run_dir(stem):
    """Create and return Events/<stem>_<N>, with N = 1, 2, ... the first free
    number (as MG5's Events/run_NN; mkdir reserves the name, so that two runs
    started at the same time never share a directory)."""
    events = os.path.join(output_dir(), "Events")
    os.makedirs(events, exist_ok=True)
    i = 1
    while True:
        path = os.path.join(events, f"{stem}_{i}")
        try:
            os.mkdir(path)
            return path
        except FileExistsError:
            i += 1


# ---------------- collection ----------------
# At the end of a run, Events/collect.py <MODE> writes Events/run_<MODE>_<N>/
# (cross sections with scale variations, test summary, histograms and plots,
# copies of the cards); it can also be run by hand.
def collect_run(mode, tol_poles, tol_limits):
    script = os.path.join(output_dir(), "Events", "collect.py")
    if not os.path.isfile(script):
        print(f"\n{relpath(script)} not found: results not collected")
        return
    print("\n=== Collecting results ===")
    result = subprocess.run([sys.executable, script, mode,
                             f"--tol-poles={tol_poles}", f"--tol-limits={tol_limits}"])
    if result.returncode != 0:
        print(f"\nWARNING: {relpath(script)} {mode} failed (exit status "
              f"{result.returncode}); the results of the run are recorded in "
              f"{relpath(manifest_path())}: run it again by hand")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Run LO/NLO/NNLO computations in parallel across P1_* directories"
    )
    parser.add_argument(
        "mode",
        choices=list(MODES),
        help=MODES_HELP,
    )
    parser.add_argument(
        "-n",
        type=int,
        default=os.cpu_count(),
        help="Maximum number of processes at the same time, compilations and "
             "executables (Born, virtual, double_virtual, sector_*) of all the "
             "contributions of MODE "
             "together (default: the number of CPU cores, here %(default)s)",
    )
    parser.add_argument(
        "--test_only",
        action="store_true",
        help="Only run the tests: pole cancellation in the virtuals (V+I, VV+I2+IRV, "
             "RV+I1, KRV+I12), IR limits in the real-emission sectors (R, RR, RV, I1-I12) "
             "(summary in Events/run_<MODE>_tests_N/tests.txt); no integration",
    )
    parser.add_argument(
        "--tol-poles",
        type=float,
        default=1e-5,
        help="Tests (--test_only, and tests.txt of the collection at the end of a run): "
             "tolerance on |V+I|/max(|V|,|I|) for the poles (default 1e-5)",
    )
    parser.add_argument(
        "--tol-limits",
        type=float,
        default=1e-3,
        help="Tests (--test_only, and tests.txt of the collection at the end of a run): "
             "tolerance on the best |R-K|/|K| reached in each limit (default 1e-3)",
    )
    parser.add_argument(
        "-j", "--compile-jobs",
        type=int,
        default=2,
        help="Of these, maximum number of P1_* directories compiled at the same time "
             "(default 2; compilation, especially of the virtuals, can take a lot of memory)",
    )
    parser.add_argument(
        "--sequential",
        action="store_true",
        help="Run the contributions of MODE one after the other (B, V, R), each "
             "compiled and run completely before the next one starts; by default "
             "they share the n processes, and an executable starts as soon as its "
             "directory is compiled (virtuals first)",
    )
    parser.add_argument(
        "-v", "--verbose",
        action="store_true",
        help="Print the full output of make and of the executables (by default it "
             "goes to P1_*/compile.log and log_<executable>.txt, and run_all.py "
             "prints one line per directory compiled and per executable run)",
    )
    parser.add_argument(
        "--equal-calls",
        action="store_true",
        help="Run each executable once, with the calls of the run_card (npoints_*, "
             "divided equally among the sectors for R, RV and RR), instead of sharing "
             "the main calls among the executables of the contribution (P1_* "
             "directories, and sectors for R, RV and RR) from their warm-ups",
    )
    parser.add_argument(
        "--no-collect",
        action="store_true",
        help="Do not run Events/collect.py at the end (by default it writes the "
             "results, tests and plots of the run to Events/run_<MODE>_N/)",
    )

    check_onshell_widths()
    args = parser.parse_args()
    if args.verbose:
        os.environ[VERBOSE_ENV] = "1"
    else:
        os.environ.pop(VERBOSE_ENV, None)
    # run from bin/, where the patterns above are relative to
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    update_run_card_include()
    update_analysis()
    setup_lhapdf()
    check_beam_energies(MODES[args.mode])

    try:
        if args.test_only:
            run_tests(args.mode, MODES[args.mode], args.n, args.compile_jobs,
                      args.tol_poles, args.tol_limits)
            sys.exit(0)
        run_mode(MODES[args.mode], args.n, args.compile_jobs, args.sequential,
                 equal_calls=args.equal_calls)
    except (RuntimeError, subprocess.CalledProcessError) as e:
        sys.exit(f"\nrun_all.py stopped: {e}")
    if not args.no_collect:
        collect_run(args.mode, args.tol_poles, args.tol_limits)
