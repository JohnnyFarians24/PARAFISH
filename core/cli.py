"""Plan 3.3: the ``parafish`` command.

    parafish serve               the interface, as on a server
    parafish worker              the process that runs the queued runs
    parafish run my_run.toml     a run without the interface (core/run_file.py)
    parafish export <run folder> the run file of a run that exists
    parafish db fetch            download and install the references (databases/reference_store.py)
    parafish check [my_run.toml] tools, references, disk and memory; and the run, if given

Everything here starts what already exists: a run uses the same engine and the same request as
the Start button, so it is found, shown and repeated by the interface like any other.
"""

from __future__ import annotations

import argparse
import os
import signal
import sys
import threading
import warnings
from pathlib import Path
from typing import List, Optional

OK, WARN, FAIL = "ok", "warning", "FAIL"


def _version() -> str:
    from importlib.metadata import PackageNotFoundError, version

    from core.export import git_commit, image_reference, parafish_version

    try:
        number = version("parafish")
    except PackageNotFoundError:
        number = parafish_version()
    image = image_reference()
    return f"parafish {number}, commit {git_commit()[:10]}" + (f", image {image}" if image else "")


def _go_to_clone() -> None:
    """In a clone, work from its folder: projects/, runs/ and relative paths of .env are there."""
    from core.config import CODE_ROOT

    if (CODE_ROOT / "pyproject.toml").is_file():
        os.chdir(CODE_ROOT)


# ── serve, worker ────────────────────────────────────────────────────────

def _serve(args) -> int:
    from core.config import CODE_ROOT

    _go_to_clone()
    # Without a login (plan 4.3): only this machine unless asked otherwise, here or in .env.
    os.environ["PARAFISH_HOST"] = args.host or os.environ.get("PARAFISH_HOST") or "127.0.0.1"
    if args.port:
        os.environ["PORT"] = str(args.port)
    command = [sys.executable, "-m", "gunicorn", "--config", str(CODE_ROOT / "core" / "gunicorn_settings.py"), "--pythonpath", str(CODE_ROOT), "wsgi:server"]
    sys.stdout.flush()
    os.execv(sys.executable, command)
    return 0  # not reached


def _worker(_args) -> int:
    from core.worker import Worker

    _go_to_clone()
    Worker().serve()
    return 0


# ── check ────────────────────────────────────────────────────────────────

def _tested_versions() -> dict:
    """What the image has, from environment.yml (only in a clone)."""
    import re

    from core.config import CODE_ROOT

    try:
        text = (CODE_ROOT / "environment.yml").read_text(encoding="utf-8")
    except OSError:
        return {}
    found = dict(re.findall(r"^\s*-\s*([\w-]+)=([\w.]+)", text, re.MULTILINE))
    names = {
        "fastqc": "fastqc", "vsearch": "vsearch", "blastn": "blast", "mafft": "mafft", "FastTree": "fasttree", "RAxML-NG": "raxml-ng",
        "Trimmomatic": "trimmomatic", "DADA2": "bioconductor-dada2", "Rscript": "r-base",
    }
    return {tool: found[name] for tool, name in names.items() if name in found}


_USED_FOR = {
    "vsearch": "OTUs, merging and SILVA/PR2", "fastqc": "QC", "cutadapt": "primer removal", "Trimmomatic": "trimming", "blastn": "NCBI and reference packages",
    "mafft": "the alignment", "FastTree": "the tree", "RAxML-NG": "the tree (hybrid and robust)", "Rscript": "DADA2", "DADA2": "ASVs",
    "boldigger3": "BOLD", "PEAR": "only if chosen as the merger",
}


def _check_tools() -> List[tuple]:
    from types import SimpleNamespace

    from ui.callbacks_progress import _recorded_tool_versions

    versions = _recorded_tool_versions(SimpleNamespace(analysis_method="both"))
    tested = _tested_versions()
    lines = []
    for tool, used_for in _USED_FOR.items():
        version = versions.get(tool, "unresolved") if isinstance(versions, dict) else "unresolved"
        if version == "unresolved":
            lines.append((WARN if tool == "PEAR" else FAIL, tool, f"not found; needed for {used_for}" if tool != "PEAR" else f"not found ({used_for})"))
        elif tool in tested and not (version.rstrip("+") + ".").startswith(tested[tool] + "."):
            lines.append((WARN, tool, f"{version}; PARAFISH is tested with {tested[tool]}, and another version can give other results"))
        else:
            lines.append((OK, tool, version))
    return lines


def _check_references() -> List[tuple]:
    from core.config import get_bold_credentials, get_db_paths
    from databases.reference_package import discover_packages
    from databases.reference_store import DEFAULT_SET, installed

    paths = get_db_paths()
    lines, missing = [], False
    for name, variable, path, why in (
        ("SILVA", "DB_SILVA_PATH", paths.silva, "the source SILVA is left out"),
        ("SILVA ranks", "DB_SILVA_RANKS_PATH", paths.silva_ranks, "SILVA gives only the domain and the species"),
        ("PR2", "DB_PR2_PATH", paths.pr2, "the source PR2 is left out"),
        ("PR2 taxonomy", "DB_PR2_TAX_PATH", paths.pr2_tax, "PR2 cannot name its sequences"),
        ("NCBI taxdump", "DB_TAXDUMP_PATH", paths.taxdump, "names are compared as each reference writes them"),
    ):
        if path and Path(path).exists():
            size = Path(path).stat().st_size if Path(path).is_file() else 0
            lines.append((OK, name, f"{path}" + (f" ({size / 1e6:.0f} MB)" if size else "")))
        else:
            missing = True
            lines.append((WARN, name, (f"{path} does not exist" if path else "not installed") + f" ({variable}): {why}"))
    if missing and not all(installed(name) for name in DEFAULT_SET):
        lines.append((WARN, "", "SILVA, PR2 and the NCBI taxonomy are installed with: parafish db fetch"))
    for name, folder in discover_packages(paths.packages).items():
        lines.append((OK, "Package", f"{name} ({folder})"))
    lines.append((OK, "BOLD login", "set") if get_bold_credentials() else (OK, "BOLD login", "not set; it is optional"))
    return lines


def _check_host_paths() -> List[tuple]:
    from core.config import IGNORED_HOST_PATHS

    if not IGNORED_HOST_PATHS:
        return []
    return [(OK, "Not used", f"{', '.join(sorted(IGNORED_HOST_PATHS))}: .env gives paths of the computer, which do not exist inside the container")]


def _not_writable(root) -> str:
    if os.environ.get("PARAFISH_IN_CONTAINER", "").strip() != "1":
        return f"{root} cannot be written (RUNS_DIR)"
    # docker compose makes the folders that do not exist, and they belong to root.
    return (
        f"{root} cannot be written: Docker made the folder on the computer, as root. On the computer, in the folder of docker-compose.yml: "
        f"sudo chown -R {os.getuid()}:{os.getgid()} data   (or the folder in HOST_RUNS_DIR)"
    )


def _check_machine() -> List[tuple]:
    from core.disk import free_bytes, gb
    from core.preflight import available_memory_bytes, max_samples_for_memory, total_memory_bytes
    from core.run_queue import run_mode
    from ui.runtime_state import runs_root

    root = runs_root()
    writable = os.access(root, os.W_OK)
    lines = [(OK, "Runs folder", f"{root}, {gb(free_bytes(root))} free") if writable else (FAIL, "Runs folder", _not_writable(root))]
    available, total = available_memory_bytes(), total_memory_bytes()
    if available and total:
        lines.append((OK, "Memory", f"{gb(available)} free of {gb(total)}; about {max_samples_for_memory(available)} samples per run"))
    lines.append((OK, "Processors", str(os.cpu_count())))
    lines.append((OK, "Runs", "in the queue, by the worker" if run_mode() == "queue" else "in the interface's own process"))
    return lines


def _print_lines(title: str, lines: List[tuple]) -> bool:
    print(f"\n{title}")
    for level, name, text in lines:
        print(f"  {level:8}{name:14}{text}")
    return any(level == FAIL for level, _, _ in lines)


def _run_checks(request: dict, output_dir) -> List[tuple]:
    """What would stop the run (FAIL) or is worth knowing before it."""
    from core.config import get_db_paths
    from core.disk import check_disk_enabled, disk_problem, run_read_files
    from core.preflight import preflight_notes
    from databases.taxonomy_runner import SOURCE_SUPPORTED_MARKERS, _marker_incompatible
    from preprocess.primer_check import run_problems
    from ui.runtime_state import run_config_from_store

    data = request["run_config_data"]
    config = run_config_from_store(request["project_data"], request["samples_data"], data)
    stages, sources = data["enabled_stages"], data["db_sources"]
    missing = [str(path) for path in run_read_files(config.samples) if not Path(path).is_file()]
    if missing:
        return [(FAIL, "Reads", f"{len(missing)} file(s) not found: {', '.join(missing[:3])}{'...' if len(missing) > 3 else ''}")]
    lines = [(OK, "Reads", f"{len(config.samples)} sample(s), {len(run_read_files(config.samples))} file(s)")]
    settings = config.vsearch_params
    for name, path in (("Host FASTA", settings.get("host_sequences")), ("Custom FASTA", settings.get("custom_db_path"))):
        if path and not Path(path).is_file():
            lines.append((FAIL, name, f"{path} not found"))
    if stages["preprocess"]:
        problems = run_problems(config)
        lines += [(FAIL, "Primers" if number == 0 else "", text) for number, text in enumerate(problems)]
        if not problems:
            from preprocess.cutadapt_runner import resolve_primers

            forward, reverse = resolve_primers(config)
            lines.append((OK, "Primers", f"{forward} / {reverse}" if forward or reverse else "none: the reads are taken as they are"))
    if check_disk_enabled(settings) and (stages["preprocess"] or stages["analysis"]):
        problem = disk_problem(run_read_files(config.samples), output_dir, config.analysis_method, stages)
        lines.append((FAIL, "Disk", problem) if problem else (OK, "Disk", "enough"))
    if stages["databases"]:
        from databases.reference_package import PACKAGE_SOURCE_PREFIX, discover_packages

        installed = {name.lower() for name in discover_packages(get_db_paths().packages)}
        for source in sources:
            if source.lower().startswith(PACKAGE_SOURCE_PREFIX) and source[len(PACKAGE_SOURCE_PREFIX):].lower() not in installed:
                lines.append((FAIL, "Package", f"{source[len(PACKAGE_SOURCE_PREFIX):]} is not installed (DB_PACKAGES_PATH)"))
        inapplicable = [key for key in SOURCE_SUPPORTED_MARKERS if _marker_incompatible(key, config.marker)]
        notes = preflight_notes(sources, get_db_paths(), len(config.samples), config.analysis_method, inapplicable=inapplicable, marker=config.marker)
        lines += [(WARN, "", note) for note in notes]
    return lines


def _check(args) -> int:
    request = None
    if args.file:
        from core.run_file import load

        request = load(args.file)
    _go_to_clone()
    print(_version())
    failed = _print_lines("Tools", _check_tools())
    _print_lines("References", _check_references())
    failed = _print_lines("Machine", _check_machine() + _check_host_paths()) or failed
    if request:
        from ui.runtime_state import runs_root

        failed = _print_lines(f"Run {Path(args.file).name}", _run_checks(request, runs_root())) or failed
    print("\n" + ("Something is missing: see the lines marked FAIL." if failed else "Ready. A warning says what is left out or may surprise."))
    return 1 if failed else 0


# ── run, export ──────────────────────────────────────────────────────────

def _follow(progress_path: Path, stop: threading.Event) -> None:
    """Print the run's log as it is written."""
    from core.progress_writer import read_progress

    shown = 0
    while True:
        finished = stop.wait(1.0)
        lines = read_progress(progress_path).get("log_lines") or []
        for line in lines[shown:]:
            print(f"{str(line.get('ts') or '')[11:19]}  {line.get('level', ''):4} {line.get('msg', '')}", flush=True)
        shown = max(shown, len(lines))
        if finished:
            return


def _run(args) -> int:
    from core.run_file import RunFileError, load

    request = load(args.file)
    data = request["run_config_data"]
    if args.limit:
        request["samples_data"]["samples"] = request["samples_data"]["samples"][: args.limit]
    if args.threads:
        data["vsearch_params"]["threads"] = args.threads
    data["reuse_from"] = args.reuse_from
    chosen = Path(args.out).expanduser().absolute() if args.out else None
    _go_to_clone()

    from core import run_queue
    from ui.runtime_state import project_run_dir

    out = chosen or project_run_dir(request["project_data"])
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise RunFileError(f"{out} already exists and is not empty; choose another --out")
    request["run_id"] = data["run_id"] = out.name
    data["output_dir"] = str(out)
    print(f"Run      {out}")
    print(f"Method   {data['analysis_method']}; stages: {', '.join(name for name, on in data['enabled_stages'].items() if on)}")
    print(f"Sources  {', '.join(data['db_sources']) or 'none'}")
    if _print_lines("Before the run", _run_checks(request, out)):
        print("\nThe run was not started.")
        return 2
    if args.dry_run:
        print("\nThe run was not started (--dry-run).")
        return 0
    if args.queue:
        run_queue.submit(out.name, out, request)
        print(f"\nQueued, position {run_queue.position(out.name)}. The worker runs it; follow it on the interface or in {out / 'progress.json'}.")
        return 0

    from core.failures import as_text, run_failures
    from core.progress_writer import read_progress
    from core.run_job import run
    from core.worker import _mark_interrupted

    run_queue.write_request(out, request)
    print()
    stop = threading.Event()
    follower = threading.Thread(target=_follow, args=(out / "progress.json", stop), daemon=True)
    follower.start()

    def _terminated(*_):  # a cluster stops a job with SIGTERM
        raise KeyboardInterrupt

    signal.signal(signal.SIGTERM, _terminated)
    code = None
    try:
        code = run(out)
    except KeyboardInterrupt:
        _mark_interrupted(str(out), "the command was stopped")
    finally:
        stop.set()
        follower.join(5)
    if code is None:
        print("\nStopped. Run the same file with --reuse-from auto to keep the stages already made.")
        return 130
    state = read_progress(out / "progress.json")
    print("\n" + "\n".join(f"  {stage:12} {status}" for stage, status in (state.get("stages") or {}).items()))
    failures = run_failures(state, out)
    if failures:
        print("\n" + as_text(failures))
    print(f"\nFinished: {state.get('overall')}. Results in {out}")
    return code


def _export(args) -> int:
    from core.run_file import RunFileError, of_run

    text = of_run(Path(args.run).expanduser())
    if text is None:
        raise RunFileError(f"{args.run} has no record of what was asked (run_request.json): it is not a run, or was made by an older version")
    if args.output:
        target = Path(args.output).expanduser()
        if target.exists():
            raise RunFileError(f"{target} already exists")
        target.write_text(text, encoding="utf-8")
        print(target)
    else:
        sys.stdout.write(text)
    return 0


def _methods(args) -> int:
    """Plan 5.4: methods.md and references.bib of a run, beside its results."""
    from core.methods_text import BIB_FILE, METHODS_FILE, describe_run
    from core.run_file import RunFileError
    from core.run_registry import load_run_state

    run_dir = Path(args.run).expanduser()
    state = load_run_state(run_dir)
    if not state:
        raise RunFileError(f"{args.run} has no record of a run (progress.json)")
    methods = describe_run(state, run_dir)
    folder = Path(args.output).expanduser() if args.output else run_dir
    folder.mkdir(parents=True, exist_ok=True)
    texts = {folder / METHODS_FILE: methods.markdown, folder / BIB_FILE: methods.bib}
    # Someone may have edited the text by hand since.
    edited = [str(path) for path, text in texts.items() if path.exists() and path.read_text(encoding="utf-8") != text]
    if edited:
        raise RunFileError(f"{' and '.join(edited)} already there and different; give another folder with -o")
    for path, text in texts.items():
        path.write_text(text, encoding="utf-8")
        print(path)
    return 0


# ── db ───────────────────────────────────────────────────────────────────

def _db_list(_args) -> int:
    from databases import reference_store as store

    print(f"Installed in {store.root()}\n")
    for row in store.overview():
        state = f"{row['version']}, installed {row['date']}, {row['size'] / 1e6:.0f} MB" if row["installed"] else "not installed"
        print(f"  {row['name']:10}{row['title']:26}{state}")
        print(f"  {'':10}{row['use']}. Licence: {row['licence']}")
        if row["others"]:
            print(f"  {'':10}Also there, not in use: {', '.join(row['others'])}. These folders can be deleted.")
    return 0


def _db_fetch(args) -> int:
    from databases import reference_store as store

    names = list(dict.fromkeys(args.names or store.DEFAULT_SET))
    for name in names:  # before downloading anything
        if name not in store.CATALOGUE:
            raise store.InstallError(f"'{name}' is not known; use one of: {', '.join(store.CATALOGUE)}")
    failed = []
    # The taxonomy first: other references are built with it.
    for name in sorted(names, key=lambda name: name != "taxdump"):
        try:
            store.fetch(name, from_folder=args.from_folder, again=args.again)
        except store.InstallError as exc:
            failed.append(name)
            print(f"  {FAIL} {exc}", file=sys.stderr)
    if len(failed) < len(names):
        print("\nRuns use what is installed here unless .env gives another path. Restart the interface to see new packages in Setup.")
    if failed:
        print(f"Not installed: {', '.join(failed)}", file=sys.stderr)
    return 1 if failed else 0


def _db_verify(_args) -> int:
    from databases import reference_store as store

    bad = False
    for row in store.overview():
        if row["installed"]:
            problems = store.verify(row["name"])
            bad = bad or bool(problems)
            print(f"  {FAIL if problems else OK:8}{row['name']:10}{row['version']}" + "".join(f"\n{'':20}{problem}" for problem in problems))
    return 1 if bad else 0


def _db_build(args) -> int:
    from databases.package_builder import main as build

    return build(args.arguments)


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="parafish", description="PARAFISH: metabarcoding of fish parasites, with or without the interface.")
    parser.add_argument("--version", action="store_true", help="the version and the commit")
    commands = parser.add_subparsers(dest="command", metavar="command")

    serve = commands.add_parser("serve", help="start the interface")
    serve.add_argument("--host", help="address to listen on (default: PARAFISH_HOST, or this machine only)")
    serve.add_argument("--port", type=int, help="default: PORT, or 8050")
    serve.set_defaults(action=_serve)

    commands.add_parser("worker", help="run the queued runs (PARAFISH_RUN_MODE=queue)").set_defaults(action=_worker)

    run = commands.add_parser("run", help="start a run described in a TOML file")
    run.add_argument("file", help="the run file")
    run.add_argument("--out", help="folder of the run (default: a new one in RUNS_DIR, where the interface finds it)")
    run.add_argument("--threads", type=int, help="instead of the file's")
    run.add_argument("--limit", type=int, help="only the first N samples, to try")
    run.add_argument("--reuse-from", choices=["never", "auto", "Preprocess", "Analysis", "Databases", "Phylo"], default="never", help="take stages an earlier run of the project already made (default: never)")
    run.add_argument("--dry-run", action="store_true", help="check everything and stop there")
    run.add_argument("--queue", action="store_true", help="leave it to the worker and return")
    run.set_defaults(action=_run)

    export = commands.add_parser("export", help="write the run file of a run that exists")
    export.add_argument("run", help="the folder of the run")
    export.add_argument("-o", "--output", help="file to write (default: the screen)")
    export.set_defaults(action=_export)

    methods = commands.add_parser("methods", help="write the methods text and the citations of a finished run")
    methods.add_argument("run", help="the folder of the run")
    methods.add_argument("-o", "--output", metavar="FOLDER", help="where to write them (default: the folder of the run)")
    methods.set_defaults(action=_methods)

    db = commands.add_parser("db", help="install and list the references").add_subparsers(dest="db_command", metavar="command", required=True)
    db.add_parser("list", help="what can be installed and what is").set_defaults(action=_db_list)
    fetch = db.add_parser("fetch", help="download, check and install references")
    fetch.add_argument("names", nargs="*", help="silva, pr2, taxdump, ncbi-ssu, midori2 (default: the first three)")
    fetch.add_argument("--from", dest="from_folder", metavar="FOLDER", help="take the files, already downloaded, from this folder (a computer without internet)")
    fetch.add_argument("--again", action="store_true", help="install again a version that is already there")
    fetch.set_defaults(action=_db_fetch)
    db.add_parser("verify", help="check that the installed files did not change").set_defaults(action=_db_verify)
    build = db.add_parser("build", help="build a package from files of your own: bold, from-tsv, ncbi-blastdb, midori2", add_help=False)
    build.add_argument("arguments", nargs=argparse.REMAINDER)
    build.set_defaults(action=_db_build)

    check = commands.add_parser("check", help="check the tools, references, disk and memory")
    check.add_argument("file", nargs="?", help="also check this run file")
    check.set_defaults(action=_check)
    return parser


def main(argv: Optional[list] = None) -> int:
    from core.run_file import RunFileError
    from databases.reference_store import InstallError

    # Biopython sees the pyproject.toml of Conda's own Python and takes it for its source tree.
    warnings.filterwarnings("ignore", message="You may be importing Biopython")
    parser = _parser()
    args = parser.parse_args(argv)
    if args.version:
        print(_version())
        return 0
    if not args.command:
        parser.print_help()
        return 2
    try:
        return args.action(args)
    except (RunFileError, InstallError) as exc:
        print(f"parafish: {exc}", file=sys.stderr)
        return 2
    except BrokenPipeError:  # parafish export ... | head
        sys.stderr.close()
        return 0


if __name__ == "__main__":
    sys.exit(main())
