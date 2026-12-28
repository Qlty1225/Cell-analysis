"""The bulk benchmark may be rerun in a clean locked worker with Rscript."""
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import hypergeom

from liverbio_suite.repro import bulk, snapshot
from liverbio_suite.repro.files import digest, encode, load


def write_study(directory, *, seed=7, counts=False):
    directory.mkdir()
    n = 16
    ids = [f"private-{i:03d}" for i in range(n)]
    x = np.random.default_rng(37).normal(6, .2, (50, n))
    x[:14, 8:] += 2
    if counts:
        x = np.rint(2**x).astype(int)
    symbols = [f"GENE{i:02d}" for i in range(len(x))]
    pd.DataFrame(x, index=symbols, columns=ids).to_csv(directory / "expression.csv")
    pd.DataFrame({"sample_id": ids, "donor_id": ["U" + n for n in ids], "site": "s1",
                  "condition": ["case" if i >= 8 else "control" for i in range(n)],
                  "unit_source": "annotated"}).iloc[::-1].to_csv(directory / "metadata.csv", index=False)
    sets = ["\t".join([name, "fixture", *genes]) for name, genes in
            [("first", symbols[:14]), ("second", symbols[17:45]), ("third", symbols[28:])]]
    (directory / "sets.gmt").write_text("\n".join(sets)+"\n", encoding="utf8")
    study = load(Path(__file__).resolve().parents[1] / "reproducibility/example-study.json")
    protocol = {"input_type": "counts" if counts else "log_expression", "study": study,
                "seed": seed, "mode": "exploratory", "gene_sets": "gmt"}
    (directory / "protocol.json").write_bytes(encode(protocol))
    files = [{"path": p, "file": p, "role": role, "source": "fixture", "release": "1",
              "access": "local_only", "retrieved": None} for p, role in [
              ("protocol.json", "protocol"), ("expression.csv", "raw"),
              ("metadata.csv", "raw"), ("sets.gmt", "database")]]
    recipe = directory / "inputs.json"
    recipe.write_bytes(encode({"schema": 1, "files": files}))
    return recipe


def test_full_family_includes_nonoverlap_and_keeps_no_query_missing():
    genes = set(map(str, range(100)))
    selected = set(map(str, range(10)))
    sets = {k: (k, set(map(str, range(i, i+15)))) for k, i in [("T1", 0), ("T2", 20), ("T3", 40)]}
    family, status = bulk.over_representation(genes, selected, sets)
    assert status == "completed_significant"
    assert list(family["overlap"]) == [10, 0, 0]
    assert family["p.adjust"].iloc[0] == pytest.approx(3 * hypergeom.sf(9, 100, 15, 10), abs=1e-16)
    assert family["p.adjust"].iloc[1] == 1
    family, status = bulk.over_representation(genes, {"71"}, sets)
    assert status == "valid_negative" and family["p.adjust"].eq(1).all()
    family, status = bulk.over_representation(genes, set(), sets)
    assert status == "not_testable" and family["p.adjust"].isna().all()
    with pytest.raises(ValueError):
        bulk.over_representation(genes, selected, {"bad": ("bad", {"a"})})


@pytest.mark.parametrize("problem", ["missing", "duplicate", "mismatch", "covariate", "confounding",
                                      "unknown", "unplanned", "repeated", "nonfinite", "duplicate_header"])
def test_matrix_contract_is_checked_before_fitting(tmp_path, problem):
    recipe = write_study(tmp_path / "tmp")
    source = recipe.parent
    m = source / "metadata.csv"
    frame = pd.read_csv(m)
    params = load(source / "protocol.json")
    if problem == "missing":
        frame.loc[0, "sample_id"] = ""
    if problem == "duplicate":
        frame.loc[0, "sample_id"] = frame.loc[1, "sample_id"]
    if problem == "mismatch":
        frame.loc[0, "sample_id"] = "unobserved"
    if problem == "covariate":
        params["study"]["covariates"] = ["age"]
    if problem == "confounding":
        frame["site"] = frame["condition"]
    if problem == "unknown":
        frame.loc[0, "condition"] = "other"
    if problem == "unplanned":
        params["mode"] = "formal"
    if problem == "repeated":
        frame.loc[0, "donor_id"] = frame.loc[1, "donor_id"]
    if problem in ("nonfinite", "duplicate_header"):
        file = source / "expression.csv"
        text = file.read_text()
        if problem == "duplicate_header":
            text = text.replace("private-003", "private-004")
        else:
            text = text.replace(text.splitlines()[1].split(",")[1], "inf")
        file.write_text(text)
    frame.to_csv(m, index=False)
    with pytest.raises(ValueError):
        bulk.read_inputs(source, params)


def test_de_and_contrast_integrity(tmp_path):
    if not shutil.which("Rscript"):
        pytest.skip("R worker unavailable")
    import subprocess
    if subprocess.run(["Rscript", "--vanilla", "-e",
                       'quit(status=as.integer(!requireNamespace("limma",quietly=TRUE)))'], check=False).returncode:
        pytest.skip("limma unavailable")
    recipe = write_study(tmp_path / "raw")
    key = snapshot.freeze(recipe, tmp_path / "frozen")
    data = tmp_path / "data"
    manifest = snapshot.materialize(tmp_path / "frozen", data, key)
    output = tmp_path / "out"
    out = bulk.run(data, manifest, output, plot=False)
    assert out["status"] == "exploratory" and out["genes_tested"] == 50
    assert out["design"]["sample_size"]["status"] == "shortfall"
    assert out["counts"] == {"control": 8, "case": 8}
    de = pd.read_csv(output / "differential.csv")
    assert (de.iloc[:12]["logFC"] > 1).all()
    assert de.logFC.between(de["CI.L"], de["CI.R"]).all()
    assert len(pd.read_csv(output / "pathways.csv")) == 3
    assert digest(output / "differential.csv")
    assert "private-" not in json.dumps(out)


@pytest.mark.parametrize("pairing", ["independent", "paired"])
def test_declared_adjusters_actually_enter_the_limma_contrast(tmp_path, pairing):
    import subprocess

    if not shutil.which("Rscript") or subprocess.run(
        ["Rscript", "--vanilla", "-e", 'quit(status=as.integer(!requireNamespace("limma",quietly=TRUE)))'],
        check=False,
    ).returncode:
        pytest.skip("limma unavailable")
    base = (write_study(tmp_path / "fixture")).parent
    protocol = load(base / "protocol.json")
    protocol["study"].update(covariates=["age"], continuous_covariates=["age"], pairing=pairing)
    frame = pd.read_csv(base / "metadata.csv").iloc[::-1].reset_index(drop=True)
    frame["site"] = ["s1", "s2"] * 8
    frame["age"] = [20, 22, 21, 26, 28, 30, 35, 24, 26, 28, 33, 27, 29, 37, 53, 40]
    if pairing == "paired":
        protocol["study"]["sample_size"]["method"] = "paired_t"
        frame["donor_id"] = [f"D{i}" for i in range(8)] * 2
    frame.to_csv(base / "metadata.csv", index=False)
    (base / "protocol.json").write_bytes(encode(protocol))
    x = pd.read_csv(base / "expression.csv", index_col=0)
    x.iloc[0] += .7 * frame["age"].to_numpy()
    x.to_csv(base / "expression.csv")
    summary = bulk.run(base, load(base / "inputs.json"), tmp_path / "output", plot=False)
    data = pd.read_csv(tmp_path / "output/differential.csv").set_index("gene")
    design = pd.read_csv(tmp_path / "output/differential.csv.design.csv")
    assert len(design.filter(regex="^adjust_").columns) == (1 if pairing == "paired" else 2)
    actual = design.iloc[:, 3:].to_numpy(dtype=float)
    assert len(design) - np.linalg.matrix_rank(actual) == summary["design"]["residual_df"]
    coef = np.linalg.lstsq(actual, x.iloc[0].to_numpy(), rcond=None)[0]
    row = data.loc["GENE00"]
    assert row.logFC == pytest.approx(coef[1] - coef[0], abs=1e-8)
    assert abs(row.logFC - row["delta"]) > 3
    assert row.logFC == pytest.approx(2, abs=.5)


@pytest.mark.parametrize("kind", ["counts", "estimated_counts"])
def test_weighted_adjusted_limma_matches_direct_case_coefficient(tmp_path, kind):
    """Compare to an independent intercept model with unequal sequencing depths."""
    import subprocess

    if not shutil.which("Rscript"):
        pytest.skip("R unavailable")
    generator = """
    if (!requireNamespace("edgeR", quietly=TRUE)) quit(status=45L)
    suppressPackageStartupMessages(library(edgeR))
    set.seed(4)
    group <- factor(rep(c("ref","case"), each=12), levels=c("ref","case"))
    batch <- rep(0:1,12)
    age <- seq_len(24)+rnorm(24)
    counts <- matrix(rnbinom(300*24, size=4, mu=100), nrow=300)
    counts <- sweep(counts,2,sample(c(1,2,10,24),24,replace=TRUE), "*")
    counts[1:15,13:24] <- counts[1:15,13:24]*5
    rownames(counts) <- paste0("G",seq_len(nrow(counts)))
    colnames(counts) <- paste0("S",1:24)
    write.csv(counts,"counts.csv")
    write.csv(data.frame(group,adjust_000=age,adjust_001=batch,row.names=colnames(counts)),"meta.csv")
    d <- model.matrix(~group+age+batch)
    y <- DGEList(counts=counts)
    y <- calcNormFactors(y[filterByExpr(y,design=d),,keep.lib.sizes=FALSE])
    direct <- eBayes(lmFit(voom(y,design=d,plot=FALSE),d))
    write.csv(topTable(direct,coef="groupcase",number=Inf,adjust.method="BH",confint=.95),"expected.csv")
    """
    proc = subprocess.run(["Rscript", "--vanilla", "-"], text=True, input=generator, cwd=tmp_path, check=False)
    if proc.returncode == 45:
        pytest.skip("edgeR unavailable")
    proc.check_returncode()
    bulk.native.differential_expression_limma(
        tmp_path / "counts.csv", tmp_path / "meta.csv", tmp_path / "observed.csv",
        condition_column="group", group1=["ref"], group2=["case"], comparison="arm",
        input_type=kind, adjustment_columns=("adjust_000", "adjust_001"),
    )
    expected = pd.read_csv(tmp_path / "expected.csv", index_col=0).sort_index()
    actual = pd.read_csv(tmp_path / "observed.csv", index_col="gene").sort_index()
    assert actual.index.equals(expected.index)
    for col in ["logFC", "P.Value", "adj.P.Val", "t", "CI.L", "CI.R"]:
        np.testing.assert_allclose(actual[col], expected[col], rtol=1e-9, atol=1e-12)
    assert (actual["adj.P.Val"] < .05).equals(expected["adj.P.Val"] < .05)


@pytest.mark.parametrize("row", ["GENE,1,2,3,4,5", "GENE,1,2,3", '"bad,1,2,3,4'])
def test_uneven_rows_never_create_an_implicit_index(tmp_path, row):
    path = tmp_path / "input.csv"
    path.write_text(f"gene,s1,s2,s3,s4\n{row}\n", encoding="utf-8")
    with pytest.raises(ValueError):
        bulk._read_table(path)


@pytest.mark.parametrize("condition", ["HCC", "NASH-associated HCC", "HC and SS", "unknown"])
def test_cannot_treat_cancer_or_ambiguous_conditions_as_healthy_or_nafld(condition):
    with pytest.raises(ValueError):
        bulk.array_labels(pd.DataFrame({"diagnosis": ["HC", condition]}), "GSE89632")


def test_two_array_profiles_keep_exact_registered_labels():
    assert bulk.array_labels(pd.DataFrame({"diagnosis": ["HC", "SS", "NASH"]}), "GSE89632").tolist() == [
        "HC", "SS", "NASH"]
    labels = ["mild (fibrosis stage 0-1)", "advanced (fibrosis stage 3-4)"]
    assert bulk.array_labels(pd.DataFrame({"stage": labels}), "GSE49541").tolist() == [
        "mild_fibrosis", "advanced_fibrosis"]
    with pytest.raises(ValueError):
        bulk.array_labels(pd.DataFrame({"stage": ["not advanced"]}), "GSE49541")

@pytest.mark.parametrize(("accession", "field", "cases", "expected"), [
    ("GSE89632", "diagnosis", ("HC", "SS"), ["HC", "NAFLD"]),
    ("GSE49541", "stage", ("mild (fibrosis stage 0-1)", "advanced (fibrosis stage 3-4)"),
     ["mild_fibrosis", "advanced_fibrosis"]),
])
def test_series_matrix_reorders_by_id_and_preserves_donor_uncertainty(tmp_path, accession, field, cases, expected):
    import gzip

    platform = bulk._ARRAYS[accession][0]
    source = tmp_path / f"{accession}_series_matrix.txt.gz"
    with gzip.open(source, "wt", encoding="utf-8") as f:
        f.write(f"!Series_geo_accession\t{accession}\n!Series_platform_id\t{platform}\n"
                "!Sample_geo_accession\tA\tB\n!Sample_organism_ch1\tHomo sapiens\tHomo sapiens\n"
                f"!Sample_platform_id\t{platform}\t{platform}\n"
                f"!Sample_characteristics_ch1\t{field}: {cases[0]}\t{field}: {cases[1]}\n"
                "!series_matrix_table_begin\nID_REF\tB\tA\n01\t6\t2\n02\t4\t2\n03\t3\t7\n"
                "!series_matrix_table_end\n")
    lookup = tmp_path / f"{platform}_probe_to_symbol.csv"
    lookup.write_text("probe_id,symbol\n01,X\n02,X\n03,Y\n", encoding="utf-8")
    params = {"input_type": accession, "mode": "exploratory", "seed": 5, "gene_sets": "gmt"}
    values, meta, reference, case, design = bulk.read_inputs(tmp_path, params)
    assert values.columns.tolist() == ["A", "B"]
    assert values.loc["X"].tolist() == [2.0, 5.0]
    assert meta.condition.tolist() == [reference, case] == expected
    assert design["independent_units"] is None and design["sample_size"]["status"] == "unverifiable"
    with pytest.raises(ValueError, match="exploratory"):
        bulk.read_inputs(tmp_path, {**params, "mode": "formal"})
