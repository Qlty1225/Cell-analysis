"""Local scientific reproducibility commands. Imports for analyses are lazy by design."""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from . import environment, snapshot
from .files import digest, encode, external, load


def _parser():
    parser = argparse.ArgumentParser(prog="liverbio repro")
    sub = parser.add_subparsers(dest="command", required=True)
    py = sub.add_parser("restore-python", help="Create a new isolated Python worker")
    py.add_argument("--venv", required=True, type=Path)
    py.add_argument("--profile", choices=("analysis", "desktop"), default="analysis")
    py.add_argument("--wheelhouse", type=Path, help="Use local checked wheels and source only")
    r = sub.add_parser("restore-r", help="Install the locked R packages into a new library")
    r.add_argument("--library", type=Path, required=True)
    r.add_argument("--cache", type=Path, required=True)
    r.add_argument("--profile", choices=("analysis", "replay"), required=True)
    r.add_argument("--offline", action="store_true")
    check = sub.add_parser("env", help="Verify versions, imports and dependency consistency")
    check.add_argument("--profile", choices=("analysis", "replay", "python", "desktop"), default="analysis")
    check.add_argument("--report", type=Path)
    study = sub.add_parser("design", help="Plan an endpoint or audit observed independent units")
    study.add_argument("--study", type=Path, required=True)
    study.add_argument("--metadata", type=Path, help="CSV or TSV with coded subject identities")
    study.add_argument("--report", type=Path)
    demo = sub.add_parser("demo", help="Freeze a portable synthetic two-site count dataset")
    demo.add_argument("--output", type=Path, required=True)
    freeze = sub.add_parser("freeze", help="Verify and copy files from a versioned source inventory")
    freeze.add_argument("--sources", type=Path, required=True)
    freeze.add_argument("--output", type=Path, required=True)
    for name, help_text in [
        ("verify", "Verify an input snapshot"),
        ("restore", "Extract checked inputs into a new directory"),
        ("replay", "Run two independent offline analyses and compare all required artifacts"),
    ]:
        command = sub.add_parser(name, help=help_text)
        command.add_argument("--snapshot", type=Path, required=True)
        command.add_argument("--sha256", required=True, help="Expected digest recorded at freeze time")
        if name != "verify":
            command.add_argument("--output", type=Path, required=True)
        if name == "replay":
            command.add_argument("--profile", required=True, choices=("bulk",))
    run = sub.add_parser("check-run", help="Recheck both result trees, the source inventory and the ZIP")
    run.add_argument("--directory", type=Path, required=True)
    run.add_argument("--sha256", required=True, help="Expected replay.json SHA-256")
    compare = sub.add_parser("compare", help="Compare two complete verified replays, including across systems")
    for side in ("left", "right"):
        compare.add_argument("--" + side, type=Path, required=True)
        compare.add_argument("--" + side + "-sha256", required=True, help="Expected replay.json SHA-256")
    compare.add_argument("--report", type=Path)
    package = sub.add_parser("check-package", help="Verify the complete submission package against a recorded hash")
    package.add_argument("--package", required=True, type=Path)
    package.add_argument("--sha256", required=True)
    return parser


def _design(args):
    from common.study_design import audit_study_design, plan_sample_size, read_metadata

    study = load(args.study)
    if (not isinstance(study, dict) or not isinstance(study.get("primary_endpoint"), str)
            or not study["primary_endpoint"].strip()):
        raise ValueError("define a primary endpoint")
    plan = plan_sample_size(study.get("sample_size"))
    if (study.get("pairing") not in ("independent", "paired")
            or (plan["assumptions"]["method"] == "paired_t") != (study["pairing"] == "paired")):
        raise ValueError("specify pairing consistent with the planned endpoint")
    result = {"primary_endpoint": study["primary_endpoint"], "pairing": study["pairing"]}
    if not args.metadata:
        return {**result, "status": "planned", "sample_size": plan}, True
    data = read_metadata(args.metadata)
    report = audit_study_design(data, study)
    ok = report["status"] == "estimable" and report["sample_size"]["status"] == "meets_target"
    return {**result, **report}, ok


def _execute(args):
    if args.command == "restore-python":
        return environment.restore_python(args.venv, args.profile, args.wheelhouse), True
    if args.command == "restore-r":
        return environment.restore_r(args.library, args.cache, args.profile, args.offline), True
    if args.command == "env":
        report = environment.inspect_environment(args.profile)
        return report, report["matched"]
    if args.command == "design":
        return _design(args)
    if args.command == "demo":
        from .demo import create

        return {"synthetic": True, "snapshot_sha256": create(args.output)}, True
    if args.command == "freeze":
        key = snapshot.freeze(args.sources, args.output)
        return {"snapshot_sha256": key, "status": "frozen"}, True
    if args.command == "verify":
        manifest = snapshot.verify(args.snapshot, args.sha256)
        return {"snapshot_sha256": args.sha256, "verified_files": len(manifest["files"])}, True
    if args.command == "restore":
        manifest = snapshot.materialize(args.snapshot, args.output, args.sha256)
        return {"snapshot_sha256": args.sha256, "restored_files": len(manifest["files"])}, True
    if args.command == "replay":
        from .replay import run_twice

        report = run_twice(args.profile, args.snapshot, args.sha256, args.output)
        report["report_sha256"] = digest(args.output / "replay.json")
        return report, report["matched"]
    if args.command == "check-run":
        from .comparison import check_run

        report = check_run(args.directory, args.sha256)
        return {"verified": True, "profile": report["profile"], "artifacts": report["artifacts"]}, True
    if args.command == "compare":
        from .comparison import compare_runs

        report = compare_runs(args.left, args.left_sha256, args.right, args.right_sha256)
        return report, report["matched"]
    if args.command == "check-package":
        from .submission import verify_package

        return verify_package(args.package, args.sha256), True
    raise ValueError("unknown command")


def main(argv=None):
    args = _parser().parse_args(argv)
    try:
        report, ok = _execute(args)
        body = encode(report)
        if getattr(args, "report", None):
            path = external(args.report)
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as stream:
                stream.write(body)
        print(body.decode("utf-8"), end="")
        return 0 if ok else 1
    except (ValueError, OSError, RuntimeError, subprocess.SubprocessError, ImportError) as exc:
        print(f"repro failed: {exc}", file=sys.stderr)
        return 2
