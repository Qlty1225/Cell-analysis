"""Local review materials derived only from the two matching runs."""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
import zipfile
from pathlib import Path

from . import environment
from .files import digest, encode, external, load
from .snapshot import portable_path


def _hash(data):
    return hashlib.sha256(data).hexdigest()


def write_package(results: Path, target: Path, files: dict, text: dict) -> str:
    """Export a positive list. Do not traverse a run tree or copy per-subject data."""
    target = external(target)
    if os.path.lexists(target):
        raise FileExistsError(target)
    entries = dict(text)
    for name, relative in files.items():
        path = results / portable_path(relative)
        if (not path.is_file() or path.is_symlink() or not path.resolve().is_relative_to(results.resolve())
                or not path.stat().st_size or name in entries):
            raise ValueError(f"missing or unsafe supplement: {name}")
        entries[name] = path.read_bytes()
    if not entries or "checksums.json" in entries:
        raise ValueError("invalid review manifest")
    entries["checksums.json"] = encode({name: _hash(blob) for name, blob in entries.items()})
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        artifact = Path(temp) / "review.zip"
        with zipfile.ZipFile(artifact, "w") as bundle:
            for name, content in sorted(entries.items()):
                info = zipfile.ZipInfo(portable_path(name), date_time=(1980, 1, 1, 0, 0, 0))
                info.create_system = 3
                info.external_attr = 0o100644 << 16
                bundle.writestr(info, content, compress_type=zipfile.ZIP_DEFLATED, compresslevel=6)
        key = digest(artifact)
        verify_package(artifact, key)
        if os.path.lexists(target):
            raise FileExistsError(target)
        artifact.rename(target)
    return key


def verify_package(path, key):
    if digest(path) != key:
        raise ValueError("review ZIP checksum mismatch")
    try:
        with zipfile.ZipFile(path) as bundle:
            names = [portable_path(k) for k in bundle.namelist()]
            if len({k.casefold() for k in names}) != len(names) or "checksums.json" not in names:
                raise ValueError("invalid review ZIP index")
            hashes = json.loads(bundle.read("checksums.json"))
            if (not isinstance(hashes, dict) or not hashes or set(hashes) != set(names) - {"checksums.json"}
                    or bundle.read("checksums.json") != encode(hashes)):
                raise ValueError("review file set changed")
            for name in hashes:
                with bundle.open(name) as handle:
                    if hashlib.file_digest(handle, "sha256").hexdigest() != hashes[name]:
                        raise ValueError(f"supplement checksum mismatch: {name}")
    except zipfile.BadZipFile as exc:
        raise ValueError("invalid review ZIP") from exc
    return {"verified_files": len(hashes), "sha256": key}


def _bulk_text(s):
    design = s["design"]
    a, b = s["reference"], s["case"]
    proxy = design.get("unit_source") == "sample_proxy"
    notes = [
        f"# Transcriptome analysis · {s['input_type']}",
        (f"The analysis compared {b} (n = {s['counts'][b]}) with {a} (n = {s['counts'][a]}). "
        "Reported contrasts are case minus reference."),
    ]
    if proxy:
        notes.append(
            f"The public series matrix used platform {design['platform']}. "
            f"We matched {design['mapped_probes']:,} of {design['input_probes']:,} probes to frozen annotations "
            "and collapsed intensities by the sample-wise median for each symbol. "
            "Sample accessions served as proxies. Independent donor counts, study site and sample-size adequacy "
            "could not be verified. The unadjusted analysis is exploratory."
        )
        if s["input_type"] == "GSE89632":
            counts = design["original_groups"]
            notes.append(f"The NAFLD group comprised {counts['SS']} SS samples and {counts['NASH']} NASH samples.")
        else:
            notes.append("This comparison concerns fibrosis severity within the cohort.")
    else:
        plan = design["sample_size"]
        assumptions = plan["assumptions"]
        unit = "complete pairs" if design["pairing"] == "paired" else "independent units"
        notes.append(
            f"The {s['status']} analysis included {design['independent_units']} {unit}. "
            f"Endpoint planning used {plan['model']} with a prespecified difference of {assumptions['difference']}, "
            f"SD {assumptions['sd']}, two-sided alpha {plan['alpha_per_test']:.5g} per test and "
            f"target power {assumptions['power']:.3g}. "
            f"The analyzable targets were {', '.join(f'{k} {n}' for k, n in plan['analyzable'].items())}. "
            f"The count check returned {plan['status']}. This calculation applies to the planned endpoint only. "
            "Genome-wide power was not estimated."
        )
    pairing = " with subject fixed effects" if design.get("pairing") == "paired" else ""
    if design.get("adjustment_columns"):
        notes.append(
            f"The design included {design['adjustment_columns']} prespecified adjustment columns after encoding. "
            f"Residual degrees of freedom were {design['residual_df']}. "
            "The estimated contrast is reported as logFC. The column delta is an unadjusted mean difference."
        )
    transform = ("We analyzed the supplied log expression values."
                 if s["model_input"] == "log_expression" else
                 "We filtered low-expression genes using edgeR filterByExpr, applied TMM library normalization "
                 "and used voom precision weights. We fitted the contrast directly as a model coefficient. "
                 "Display values are log2(1 + CPM) on retained genes.")
    notes.append(
        f"{transform} We fitted linear models{pairing} in limma with empirical Bayes moderation. "
        "CI.L and CI.R give pointwise 95% confidence limits for each logFC. "
        f"Benjamini–Hochberg (BH) adjustment covered all {s['genes_tested']:,} genes tested. "
        f"The prespecified threshold was BH-adjusted P < 0.05. {s['genes_significant']:,} genes met that threshold."
    )
    if s["family"] == "kegg_human":
        notes.append("Human KEGG pathway membership was matched to unique approved symbols using the frozen HGNC export.")
    else:
        notes.append("Gene sets were read from a versioned GMT file using exact identifier matching.")
    notes.append(
        "The enrichment background comprised all tested genes. Eligible gene sets contained 10–500 measured genes. "
        "When a foreground was present we used a one-sided hypergeometric test and BH correction across the entire "
        "eligible family, including sets with zero overlap."
    )
    if s["pathways_significant"] is None:
        notes.append("The foreground was empty. Enrichment P values were left missing.")
        last = "Coverage of the eligible gene sets."
    else:
        n = s["pathways_significant"]
        notes.append(f"{n} of {s['pathways_tested']} gene sets met the BH threshold.")
        last = ("Up to ten significant terms ranked by BH-adjusted P, shown on a −log10 scale."
                if n else "BH-adjusted P distribution across all tested terms. No term passed the threshold.")
    legends = [
        "# Figure legends", "**A.** Sample PCA with centered expression, using full singular value decomposition.",
        "**B.** Case-minus-reference log2 expression contrast and −log10(BH-adjusted P).",
        ("**C.** Up to 20 genes with highest sample variability, standardized by row and clustered "
        "on both axes using Euclidean distance and average linkage."),
        "**D.** " + last,
        "# Supplementary tables", "**S1.** All tested genes with pointwise 95% confidence intervals and BH-adjusted P.",
        "**S2.** Complete eligible pathway family. Missing test values indicate an empty foreground.",
    ]
    return "\n\n".join(notes), "\n\n".join(legends)


def assemble(profile, results, target, report, manifest):
    from .replay import required

    if not report["matched"] or not report["environment"]["matched"]:
        raise ValueError("review requires a matching replay and environment")
    files = {p: p for p in required(profile) if p.startswith("figures/")}
    stamp = {k: report[k] for k in ("profile", "seed", "code_sha256", "snapshot_sha256")}
    env = report["environment"]
    stamp.update({k: env[k] for k in ("platform", "python_lock", "renv_lock")})
    stamp["python"] = environment.PYTHON
    stamp["packages"] = environment.read_pins(environment.python_lock(env["profile"]))
    stamp["r"] = environment.r_pins(env["profile"])
    stamp["independent_workers"] = 2
    stamp["matched_artifacts"] = report["artifacts"]
    stamp["scope"] = "local computational review, verify provenance, interpretation and permissions before sharing"
    methods, legends = _bulk_text(load(results / "summary.json"))
    files.update({"supplement/S1_differential.csv": "differential.csv",
                  "supplement/S2_pathways.csv": "pathways.csv"})
    if all(r["source"] == "LiverBio synthetic demo" for r in manifest["files"]):
        methods = "**Synthetic software example. No biological inference.**\n\n" + methods
        stamp["synthetic"] = True
    stamp["sources"] = [{k: row[k] for k in ("path", "source", "release", "retrieved", "role", "access", "sha256")}
                        for row in manifest["files"]]
    for path in files.values():
        if digest(results / path) != report["sha256"][path]:
            raise ValueError("a reviewed result has changed")
    stamp["software_locks"] = {"r_archives": digest(environment.LOCKS / "r-archives.json")}
    methods += (f"\n\nWe used Python {stamp['python']} and R {stamp['r']['R']}. "
                f"The computational replay used seed {stamp['seed']} in two fresh processes. "
                "Version pins and input digests are recorded in provenance.json.\n")
    return write_package(results, target, files, {
        "methods.md": methods.encode("utf8"), "legends.md": (legends + "\n").encode("utf8"),
        "provenance.json": encode(stamp),
    })
