"""A self-contained expression replay using the project's GEO parser and limma engine."""
from __future__ import annotations

import csv
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, hypergeom

from common.study_design import adjustment_matrix, audit_study_design, read_metadata

from . import native
from .files import encode, load
from .native import bh_fdr, collapse_probes, parse_series_matrix, save_expression

# Registered contrasts have different endpoints. They are never pooled.
_ARRAYS = {
    "GSE89632": ("GPL14951", "HC", "NAFLD", "diagnosis", {"HC": "HC", "SS": "SS", "NASH": "NASH"}),
    "GSE49541": ("GPL570", "mild_fibrosis", "advanced_fibrosis", "stage", {
        "mild (fibrosis stage 0-1)": "mild_fibrosis",
        "advanced (fibrosis stage 3-4)": "advanced_fibrosis",
    }),
}
_FDR = .05


def _read_table(path):
    frame = read_metadata(path, index_header_optional=True)
    header = list(frame.columns)
    ids = frame.iloc[:, 0].str.strip()
    if frame.empty or ids.str.casefold().duplicated().any() or (ids == "").any():
        raise ValueError(f"missing or duplicate keys in {path.name}")
    data = frame.iloc[:, 1:].copy()
    data.index = pd.Index(ids, name=header[0] or "gene")
    return data


def array_labels(meta, accession):
    field, allowed = _ARRAYS[accession][3:]
    if field not in meta:
        raise ValueError(f"missing {field} for {accession}")
    labels = meta[field].str.strip().map(allowed)
    if labels.isna().any():
        raise ValueError(f"unrecognized {field} in {accession}")
    return labels


def _array_data(folder, accession):
    platform, reference, case = _ARRAYS[accession][:3]
    matrix, meta, fields = parse_series_matrix(folder / f"{accession}_series_matrix.txt.gz")
    if (fields["series"].get("Series_geo_accession") != [accession]
            or fields["series"].get("Series_platform_id") != [platform]
            or not meta["Sample_platform_id"].eq(platform).all()
            or not meta["Sample_organism_ch1"].eq("Homo sapiens").all()):
        raise ValueError("GEO accession, organism or platform mismatch")
    probes = _read_table(folder / f"{platform}_probe_to_symbol.csv")
    if (probes.index.name != "probe_id" or "symbol" not in probes
            or not set(probes.index) <= set(matrix.index.astype(str))
            or probes.symbol.str.strip().eq("").any()):
        raise ValueError("probe annotation mismatch")
    expression = collapse_probes(matrix, probes.symbol.to_dict())
    labels = array_labels(meta, accession)
    original = labels.value_counts().to_dict()
    if accession == "GSE89632":
        labels = labels.replace({"SS": "NAFLD", "NASH": "NAFLD"})
    if set(labels) != {reference, case}:
        raise ValueError("unrecognized contrast")
    # GEO sample IDs are not proof of independent donors.
    design = {"status": "unverified_units", "independent_units": None, "center": None,
              "observed_units": len(labels), "unit_source": "sample_proxy",
              "original_groups": original, "platform": platform, "mapped_probes": len(probes),
              "input_probes": len(matrix), "sample_size": {"status": "unverifiable", "observed": None}}
    return expression, labels.rename("condition").to_frame(), reference, case, design


def _matrix_data(folder, params):
    study = params.get("study")
    if not isinstance(study, dict) or "sample_size" not in study:
        raise ValueError("a matrix requires a prespecified study and sample_size plan")
    meta = _read_table(folder / "metadata.csv")
    if meta.index.name != "sample_id" or study.get("pairing") not in ("paired", "independent"):
        raise ValueError("specify sample_id and pairing")
    result = audit_study_design(meta.reset_index(), study)
    if result["status"] != "estimable":
        raise ValueError(f"design is not estimable: {result['status']}")
    paired = study["pairing"] == "paired"
    if result["independent_units"] * (2 if paired else 1) != len(meta):
        raise ValueError("aggregate repeated measures before fitting")
    if study["sample_size"]["method"] not in {"paired_t", "two_sample_t"}:
        raise ValueError("binary endpoints cannot justify a gene-expression design")
    if params["mode"] == "formal" and result["sample_size"]["status"] != "meets_target":
        raise ValueError("planned sample size not met")
    reference, case = study["reference"], study["case"]
    if any(not re.fullmatch(r"[\w .+-]{1,64}", x) for x in [case, reference]):
        raise ValueError("use short coded contrast labels")
    expr = _read_table(folder / "expression.csv").astype(float)
    if set(meta.index) != set(expr.columns):
        raise ValueError("expression and metadata sample identifiers must match exactly")
    rows = pd.DataFrame({"condition": meta[study["group"]].str.strip()}, index=meta.index)
    if paired:
        rows["pair"] = meta[study["unit"]].str.strip()
    adjust = adjustment_matrix(meta, study)
    if adjust.shape[1] != result["adjustment_columns"]:
        raise ValueError("adjustment does not match the audited design")
    result["adjustment_encoding"] = {f"adjust_{i:03d}": name for i, name in enumerate(adjust.columns)}
    adjust.columns = list(result["adjustment_encoding"])
    rows = pd.concat([rows, adjust], axis=1)
    return expr, rows.loc[expr.columns], reference, case, result


def read_inputs(folder: Path, params):
    keys = {"input_type", "gene_sets", "mode", "seed"}
    if not isinstance(params, dict) or not keys <= params.keys() <= keys | {"study"}:
        raise ValueError("invalid replay protocol")
    if (params["mode"] not in ("exploratory", "formal") or type(params["seed"]) is not int
            or not 0 <= params["seed"] < 2**32 or params["gene_sets"] not in ("gmt", "kegg_human")):
        raise ValueError("invalid mode, gene-set format or seed")
    source = params["input_type"]
    if not isinstance(source, str) or not source:
        raise ValueError("invalid input type")
    if source in _ARRAYS:
        if params["mode"] != "exploratory" or "study" in params:
            raise ValueError("GEO sample proxies support the fixed exploratory contrast only")
        inputs = _array_data(folder, source)
    elif source in {"log_expression", "counts", "estimated_counts"}:
        inputs = _matrix_data(folder, params)
    else:
        raise ValueError("invalid input type")
    expression = inputs[0]
    if source in {"counts", "estimated_counts"}:
        values = expression.to_numpy()
        if ((values < 0).any() or (values.sum(axis=0) <= 0).any()
                or (source == "counts" and (values != np.floor(values)).any())):
            raise ValueError("counts require positive libraries and an appropriate scale")
    if (len(expression) < 2 or not expression.index.is_unique or not np.isfinite(expression.to_numpy()).all()
            or not expression.columns.equals(inputs[1].index)):
        raise ValueError("invalid or misaligned expression matrix")
    return inputs


def _required(params):
    required = {"protocol.json": "protocol"}
    accession = params["input_type"]
    if accession in _ARRAYS:
        platform = _ARRAYS[accession][0]
        required[f"{accession}_series_matrix.txt.gz"] = "raw"
        required[f"{platform}_probe_to_symbol.csv"] = "annotation"
    else:
        required.update({"expression.csv": "raw", "metadata.csv": "raw"})
    if params["gene_sets"] == "gmt":
        required["sets.gmt"] = "database"
    else:
        required.update({"hgnc_complete_set.txt": "annotation", "kegg_human_pathway_genes.tsv": "database",
                         "kegg_human_pathway_names.tsv": "database", "kegg_pathway_version.txt": "database"})
    return required


def _sets(folder, kind):
    if kind == "gmt":
        result = {}
        with (folder / "sets.gmt").open(encoding="utf-8-sig") as stream:
            for line in stream:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 3 or parts[0] in result or not all(value.strip() for value in parts):
                    raise ValueError("invalid or duplicate GMT record")
                result[parts[0]] = (parts[1], set(parts[2:]))
        return result
    mapping = defaultdict(set)
    with (folder / "hgnc_complete_set.txt").open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["status"] == "Approved" and row["entrez_id"] and row["symbol"]:
                mapping[row["entrez_id"]].add(row["symbol"])
    members = defaultdict(set)
    with (folder / "kegg_human_pathway_genes.tsv").open(encoding="utf-8-sig") as stream:
        for line in stream:
            gene, term = line.strip().split("\t")
            if not gene.startswith("hsa:") or not term.startswith("path:hsa"):
                raise ValueError("expected human KEGG pathway membership")
            candidates = mapping.get(gene[4:], set())
            if len(candidates) == 1:
                members[term[5:]].update(candidates)
    with (folder / "kegg_human_pathway_names.tsv").open(encoding="utf-8-sig") as stream:
        names = dict(line.strip().split("\t", 1) for line in stream)
    if not members.keys() <= names.keys():
        raise ValueError("KEGG name and membership exports disagree")
    return {term: (names[term].removesuffix(" - Homo sapiens (human)"), genes)
            for term, genes in members.items()}


def over_representation(universe, hits, gene_sets):
    """Define the entire family by measurable size before considering overlap."""
    if not hits <= universe:
        raise ValueError("foreground must be contained in the tested universe")
    rows = []
    for term, (name, genes) in sorted(gene_sets.items()):
        measured = universe & genes
        if 10 <= len(measured) <= 500:
            overlap = hits & measured
            rows.append({"term": term, "description": name, "measured_size": len(measured),
                         "overlap": len(overlap), "genes": "/".join(sorted(overlap))})
    if not rows or not any(universe & genes for _, genes in gene_sets.values()):
        raise ValueError("no eligible gene sets in the measured universe")
    family = pd.DataFrame(rows)
    if not hits:
        family["pvalue"] = family["p.adjust"] = np.nan
        return family, "not_testable"
    p = hypergeom.sf(family.overlap - 1, len(universe), family.measured_size, len(hits))
    family["pvalue"] = p
    family["p.adjust"] = bh_fdr(p)
    np.testing.assert_allclose(family["p.adjust"], false_discovery_control(p), rtol=1e-12, atol=0)
    status = "completed_significant" if (family["p.adjust"] < _FDR).any() else "valid_negative"
    return family.sort_values(["p.adjust", "term"]).reset_index(drop=True), status


def run(folder: Path, manifest: dict, output: Path, *, plot=True) -> dict:
    params = load(folder / "protocol.json")
    roles = {r["path"]: r["role"] for r in manifest["files"]}
    expression, metadata, reference, case, design = read_inputs(folder, params)
    if roles != _required(params):
        raise ValueError("the declared inputs must match the protocol and source roles exactly")
    if params["gene_sets"] == "kegg_human":
        records = [r for r in manifest["files"] if r["role"] == "database"]
        version = (folder / "kegg_pathway_version.txt").read_text("utf8")
        update = re.search(r"Last update\s+(\d{4}/\d{2}/\d{2})", version)
        if (not update or {r["release"] for r in records} != {update[1].replace("/", "-")}):
            raise ValueError("KEGG resource release mismatch")
        if params.get("study", {}).get("species", "Homo sapiens") not in {"Homo sapiens", "human"}:
            raise ValueError("human pathways require human gene identifiers")
    sets = _sets(folder, params["gene_sets"])
    output.mkdir(parents=True)
    kind = params["input_type"] if params["input_type"] not in _ARRAYS else "log_expression"
    save_expression(expression, output / "expression.csv.gz")
    metadata.to_csv(output / "metadata.csv", index_label="sample_id", lineterminator="\n")
    native.differential_expression_limma(
        output / "expression.csv.gz", output / "metadata.csv", output / "differential.csv",
        condition_column="condition", group1=[reference], group2=[case], input_type=kind,
        comparison=f"{reference}_vs_{case}", pair_column="pair" if "pair" in metadata else "",
        adjustment_columns=tuple(design.get("adjustment_encoding", {})),
    )
    # Re-read IDs as strings even when limma outputs purely numeric identifiers.
    result = pd.read_csv(output / "differential.csv", dtype={"gene": str}, keep_default_na=False)
    p = result["P.Value"].to_numpy(dtype=float)
    adj = result["adj.P.Val"].to_numpy(dtype=float)
    if (not len(result) or result.gene.duplicated().any() or not set(result.gene) <= set(expression.index)
            or not np.isfinite(result[["P.Value", "adj.P.Val", "logFC", "CI.L", "CI.R"]].to_numpy(dtype=float)).all()
            or not result.logFC.between(result["CI.L"], result["CI.R"]).all()
            or ((p < 0) | (p > 1)).any()):
        raise ValueError("invalid differential-expression family")
    if kind == "log_expression" and len(result) != len(expression):
        raise ValueError("unexpectedly truncated log-expression family")
    computed = false_discovery_control(p)
    if (not np.allclose(computed, adj, rtol=1e-9, atol=1e-15)
            or not np.array_equal(computed < _FDR, adj < _FDR)):
        raise ValueError("limma BH audit failed")
    design_table = pd.read_csv(output / "differential.csv.design.csv", dtype=str, keep_default_na=False)
    labels = metadata.condition.map({reference: "reference", case: "case"})
    if (list(design_table.sample_id) != list(metadata.index) or list(design_table.group) != list(labels)
            or not design_table.input_type.eq(kind).all()):
        raise ValueError("limma did not model the declared samples and contrast")
    if "residual_df" in design:
        numeric = design_table.iloc[:, 3:].to_numpy(dtype=float)
        if (len(numeric) - np.linalg.matrix_rank(numeric) != design["residual_df"]
                or numeric.shape[1] != len(numeric) - design["residual_df"]):
            raise ValueError("the fitted design and rank audit disagree")
        for name in design["adjustment_encoding"]:
            if name not in design_table or not np.allclose(
                design_table[name].to_numpy(float), metadata[name].to_numpy(float), rtol=1e-12, atol=1e-14
            ):
                raise ValueError("adjustment columns differ from the archived design")
    hits = set(result.loc[adj < _FDR, "gene"])
    family, status = over_representation(set(result.gene), hits, sets)
    family.to_csv(output / "pathways.csv", index=False, lineterminator="\n")
    summary = {
        "status": params["mode"], "input_type": params["input_type"], "model_input": kind,
        "reference": reference, "case": case, "counts": metadata.condition.value_counts().to_dict(),
        "design": design, "genes_input": len(expression), "genes_tested": len(result),
        "genes_significant": len(hits), "fdr": _FDR, "seed": params["seed"],
        "family": params["gene_sets"], "pathway_status": status, "eligible_sets": len(family),
        "confidence_level": .95, "interval": "pointwise",
        "pathways_tested": len(family) if hits else 0,
        "pathways_significant": int((family["p.adjust"] < _FDR).sum()) if hits else None,
        "pathway_universe": "all tested genes", "family_size_bounds": [10, 500],
    }
    if plot:
        from .plots import draw_bulk

        draw_bulk(expression.loc[sorted(result.gene)], metadata.condition, result, family, summary, output)
    (output / "summary.json").write_bytes(encode(summary))
    return summary
