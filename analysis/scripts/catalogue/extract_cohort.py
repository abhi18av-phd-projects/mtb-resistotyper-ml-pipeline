"""Emit catomatic's two input tables for one drug, from the compendium.

catomatic asks for a samples table of `UNIQUEID, PHENOTYPE` and a mutations
table of `UNIQUEID, MUTATION, FRS`. The vocabularies are already ours -- the
projects descend from the same CRyPTIC ecosystem -- but the tables are NOT two
filtered SELECTs. The published catalogues are built from inputs the authors
prepare first, and a build that skips that preparation returns a catalogue that
looks like theirs and disagrees with it.

The preparation below is a port of `prep_phenotypes` and `prep_mutations` from
`protocols/functions.py` in fowler-lab/cryptic-catalogues-2025 (their v3.4.0
branch), written as SQL so that it is deterministic and reads only the genes in
scope. Step for step:

  phenotypes  cohort = wgs_samples.dataset == <tag> AND in_final_tables
              drop QUALITY == 'LOW'; keep R and S only
              one call per isolate, R taking priority over S
  mutations   FRS is taken from the VARIANTS table, not from mutations.FRS:
                  MINOR_READS / COVERAGE if MINOR_READS > 0 else 1
              joined on (UNIQUEID, GENE, GENE_POSITION)
              drop null calls (IS_NULL)
              a minor-allele row is named by MINOR_MUTATION, not MUTATION
              drop synonymous calls (first character == last character)
              drop filter-fail calls (trailing Z or z)
              one row per (UNIQUEID, MUTATION, FRS)

The read-support THRESHOLD is not applied here. catomatic applies it (`--frs`),
as the authors' builds do; this step supplies the column and reports how many
rows it would keep.

Why this is not optional. Measured on the CRyPTIC-v1.0 cohort against the
published v1.1.1 catalogue, with the grading parameters held at the authors'
values: naming minor-allele rows by MUTATION instead of MINOR_MUTATION, and
changing nothing else, removes 49 of the 411 named rifampicin entries from the
build and 27 of the 209 bedaquiline ones, and bedaquiline recovers 26 resistant
mutations instead of 33. Most published entries the build then lacks occur in
the cohort only as minor alleles. The phenotype rules matter less and still
matter: without the quality filter and the R-priority rule rifampicin agrees on
410 of its 411 named entries, and with them on all 411.

The provenance record is the other part worth care. A catalogue is only
interpretable against the cohort that produced it, and the cohort here is
defined by a *release tag*, `wgs_samples.dataset`, rather than by a sample
list.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import duckdb

PREPARATION = ("fowler-lab/cryptic-catalogues-2025 protocols/functions.py, "
               "prep_phenotypes and prep_mutations (v3.4.0 branch), ported to SQL")


class CohortUnavailable(SystemExit):
    """The database cannot express the requested cohort. Never approximated."""


def _columns(con, table: str) -> set[str]:
    rows = con.execute(
        "SELECT column_name FROM information_schema.columns "
        "WHERE lower(table_name) = ?", [table.lower()]).fetchall()
    return {str(c).upper() for (c,) in rows}


def _release(con) -> str:
    """The compendium release, from the database's own metadata."""
    try:
        rows = con.execute("SELECT key, value FROM _database_metadata").fetchall()
    except Exception:
        return "unknown"
    meta = {k: v for k, v in rows}
    import re
    v = (meta.get("source_version") or "").strip()
    m = re.search(r"cryptic-tables-(v[0-9]+(?:\.[0-9]+)*)", v)
    if m:
        v = m.group(1)
    elif not v.startswith("v"):
        m = re.search(r"cryptic-tables-(v[0-9]+(?:\.[0-9]+)*)",
                      meta.get("source_dir") or "")
        v = m.group(1) if m else "unknown"
    return f"{v}-slim" if any(k.startswith("slim_") for k in meta) else v


PHENOTYPE_SOURCES = {
    # The DST phenotype: what the catomatic paper's cohort is built on.
    "dst_measurements": {"column": "PHENOTYPE"},
    # The MIC-plate reading the feature marts use. Available deliberately, so a
    # comparison between the two is a run rather than a rewrite.
    "ukmyc_phenotypes": {"column": "BINARY_PHENOTYPE"},
}

# The columns the mutation preparation reads. Checked before anything is
# built, so a compendium that lacks one fails with its name.
MUTATION_COLUMNS = {"UNIQUEID", "GENE", "GENE_POSITION", "MUTATION", "IS_NULL",
                    "IS_MINOR", "MINOR_MUTATION"}
VARIANT_COLUMNS = {"UNIQUEID", "GENE", "GENE_POSITION", "MINOR_READS", "COVERAGE"}


def extract(db: Path, drug: str, dataset_tag: str, frs: float | None,
            out_dir: Path, phenotype_source: str = "dst_measurements",
            genes: list[str] | None = None,
            threads: int | None = None, memory_limit: str | None = None) -> dict:
    con = duckdb.connect(str(db), read_only=True)
    # DuckDB takes every core and most of the memory it can see, and inside a
    # container it sees the host's. On a shared node that is the task taking
    # what it was not given, so the process passes its own allocation.
    if threads:
        con.execute(f"SET threads = {int(threads)}")
    if memory_limit:
        con.execute("SET memory_limit = ?", [memory_limit])

    # The cohort tag is a hard requirement, not a preference. CRyPTIC v2.1.2
    # publishes no `dataset` column at all, and a build that quietly fell back
    # to the whole compendium would produce a catalogue that looks like the
    # paper's and answers a different question. Fail, and say which database.
    if phenotype_source not in PHENOTYPE_SOURCES:
        raise CohortUnavailable(f"unknown phenotype source {phenotype_source!r}")
    pheno_cols = _columns(con, phenotype_source)
    if not pheno_cols:
        raise CohortUnavailable(
            f"{db.name} has no {phenotype_source} table; the slim build drops "
            "several phenotype tables. Build the catalogue against a full "
            "compendium.")
    sample_cols = _columns(con, "wgs_samples")
    if "DATASET" not in sample_cols:
        raise CohortUnavailable(
            f"{db.name} has no wgs_samples.dataset column, so the cohort "
            f"{dataset_tag!r} cannot be selected. This is a property of the "
            "CRyPTIC release, not of the build: v2.1.2 does not publish it. "
            "Build the catalogue against a v3.4.0 compendium, or supply a "
            "cohort by another means and change this script deliberately."
        )
    if "IN_FINAL_TABLES" not in sample_cols:
        raise CohortUnavailable(
            f"{db.name} has no wgs_samples.in_final_tables column. The "
            "published catalogues are built over isolates that carry it, and "
            "a cohort selected on the tag alone is a different cohort.")

    # The variants table is a hard requirement for the same reason. Read
    # support is defined on it, and mutations.FRS is no substitute: that column
    # is populated for 10.19% of rows in the v3.4.0 build, so a threshold on it
    # discards most of the cohort and still returns a catalogue. Stage 09 of
    # the compendium build loads the table; a build without VARIANTS.parquet
    # skips it with a warning.
    missing = VARIANT_COLUMNS - _columns(con, "variants")
    if missing:
        raise CohortUnavailable(
            f"{db.name} has no usable variants table (missing: "
            f"{sorted(missing)}). The catalogue inputs take read support from "
            "it, as the authors' preparation does. Build the catalogue "
            "against a compendium that includes stage 09 (09_variants.sh).")
    missing = MUTATION_COLUMNS - _columns(con, "mutations")
    if missing:
        raise CohortUnavailable(
            f"{db.name}: the mutations table lacks {sorted(missing)}, which "
            "the catalogue preparation reads.")

    tags = [t for (t,) in con.execute(
        "SELECT DISTINCT dataset FROM wgs_samples WHERE dataset IS NOT NULL"
    ).fetchall()]
    if dataset_tag not in tags:
        raise CohortUnavailable(
            f"cohort tag {dataset_tag!r} is not in {db.name}. Available: "
            f"{sorted(tags)}")

    out_dir.mkdir(parents=True, exist_ok=True)
    samples_path = out_dir / f"samples_{drug}.csv"
    mutations_path = out_dir / f"mutations_{drug}.csv"

    # ---- cohort ----------------------------------------------------------
    con.execute("""
        CREATE OR REPLACE TEMP TABLE cohort AS
        SELECT DISTINCT ws.UNIQUEID
        FROM   wgs_samples ws
        WHERE  ws.dataset = ?
          AND  ws.in_final_tables
    """, [dataset_tag])
    n_tag_only = con.execute(
        "SELECT count(DISTINCT UNIQUEID) FROM wgs_samples WHERE dataset = ?",
        [dataset_tag]).fetchone()[0]

    # ---- phenotypes ------------------------------------------------------
    # One call per isolate, R or S only; catomatic's binary builder has no
    # vocabulary for an intermediate call.
    #
    # The source is dst_measurements, NOT ukmyc_phenotypes. Both tables carry a
    # binary call and either will produce a catalogue, which is what makes the
    # choice dangerous: on this cohort ukmyc_phenotypes yields a third of the
    # phenotyped samples dst_measurements does, and only the latter is what the
    # published catalogues are built on.
    #
    # An isolate can carry MORE THAN ONE measurement for a drug, and they do
    # not always agree: 271 isolates in this cohort have both an R and an S row
    # for rifampicin. The authors' rule (`filter_multiple_phenos`) is that R
    # takes priority, and that rule is applied here and counted. Low-quality
    # measurements are dropped first, as theirs are, so an isolate whose only R
    # call is low quality is S.
    src = PHENOTYPE_SOURCES[phenotype_source]
    col = src["column"]
    has_quality = "QUALITY" in pheno_cols
    quality_clause = "AND ph.QUALITY IS DISTINCT FROM 'LOW'" if has_quality else ""
    # Streptomycin carries the code STR in the phenotype table and STM
    # everywhere else; the authors recode it, so both are read.
    drug_codes = [drug, "STR"] if drug == "STM" else [drug]
    drug_in = ", ".join("?" for _ in drug_codes)

    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE pheno AS
        SELECT ph.UNIQUEID,
               count(DISTINCT ph.{col}) AS n_distinct,
               min(ph.{col})            AS PHENOTYPE      -- 'R' < 'S': R wins
        FROM   {phenotype_source} ph
        JOIN   cohort USING (UNIQUEID)
        WHERE  ph.DRUG IN ({drug_in})
          AND  ph.{col} IN ('R','S')
          {quality_clause}
        GROUP BY ph.UNIQUEID
    """, drug_codes)
    n_conflicting = con.execute(
        "SELECT count(*) FROM pheno WHERE n_distinct > 1").fetchone()[0]
    n_low_quality = con.execute(f"""
        SELECT count(*)
        FROM   {phenotype_source} ph
        JOIN   cohort USING (UNIQUEID)
        WHERE  ph.DRUG IN ({drug_in})
          AND  ph.{col} IN ('R','S')
          AND  ph.QUALITY = 'LOW'
    """, drug_codes).fetchone()[0] if has_quality else None
    con.execute(f"""
        COPY (
            SELECT UNIQUEID, PHENOTYPE FROM pheno ORDER BY UNIQUEID
        ) TO '{samples_path}' (FORMAT CSV, HEADER)
    """)

    # ---- mutations -------------------------------------------------------
    # Gene restriction is not an optimisation. The published per-drug
    # catalogues are built over the drug's own genes -- rifampicin over rpoB,
    # bedaquiline over Rv0678, atpE and pepQ -- and an unrestricted build
    # grades the whole genome, including the PE/PPE families no catalogue
    # entry mentions. The resulting catalogue is not comparable with the
    # reference at all.
    gene_clause, gene_params = "", []
    if genes:
        gene_clause = "AND {t}.GENE IN (" + ", ".join("?" for _ in genes) + ")"
        gene_params = list(genes)

    # Read support, per VCF record. A record with no minor reads is a clean
    # call and scores 1. COVERAGE of zero on a minor call would be a division
    # by zero; pandas returns infinity there and so does this, explicitly,
    # rather than leaving it to an engine setting.
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE var AS
        SELECT v.UNIQUEID, v.GENE, v.GENE_POSITION,
               CASE WHEN v.MINOR_READS > 0
                    THEN CASE WHEN v.COVERAGE = 0 THEN 'Infinity'::DOUBLE
                              ELSE v.MINOR_READS::DOUBLE / v.COVERAGE::DOUBLE END
                    ELSE 1.0 END AS FRS
        FROM   variants v
        WHERE  v.UNIQUEID IN (SELECT UNIQUEID FROM pheno)
          {gene_clause.format(t='v')}
    """, gene_params)

    # The join is on (UNIQUEID, GENE, GENE_POSITION), and a position can carry
    # more than one VCF record, so a mutation can pick up more than one FRS
    # value. Those stay as separate rows, as they do in the authors' merge, and
    # only exact (UNIQUEID, MUTATION, FRS) repeats are collapsed. A missing
    # position matches a missing position, which is what a pandas merge does.
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE joined AS
        SELECT m.UNIQUEID,
               m.GENE,
               CASE WHEN m.IS_MINOR THEN m.MINOR_MUTATION ELSE m.MUTATION END AS CALL,
               coalesce(m.IS_NULL, false)  AS IS_NULL,
               coalesce(m.IS_MINOR, false) AS IS_MINOR,
               v.FRS
        FROM   mutations m
        LEFT JOIN var v
               ON  v.UNIQUEID = m.UNIQUEID
               AND v.GENE = m.GENE
               AND v.GENE_POSITION IS NOT DISTINCT FROM m.GENE_POSITION
        WHERE  m.UNIQUEID IN (SELECT UNIQUEID FROM pheno)
          {gene_clause.format(t='m')}
    """, gene_params)

    n_raw, n_null, n_unnamed, n_syn, n_z = con.execute("""
        SELECT count(*),
               count(*) FILTER (WHERE IS_NULL),
               count(*) FILTER (WHERE NOT IS_NULL AND CALL IS NULL),
               count(*) FILTER (WHERE NOT IS_NULL AND CALL IS NOT NULL
                                  AND left(CALL, 1) = right(CALL, 1)),
               count(*) FILTER (WHERE NOT IS_NULL AND CALL IS NOT NULL
                                  AND left(CALL, 1) <> right(CALL, 1)
                                  AND right(CALL, 1) IN ('Z', 'z'))
        FROM joined
    """).fetchone()

    con.execute("""
        CREATE OR REPLACE TEMP TABLE prepared AS
        SELECT UNIQUEID,
               GENE || '@' || CALL AS MUTATION,
               FRS,
               bool_or(IS_MINOR)   AS IS_MINOR
        FROM   joined
        WHERE  NOT IS_NULL
          AND  CALL IS NOT NULL
          AND  left(CALL, 1) <> right(CALL, 1)        -- synonymous
          AND  right(CALL, 1) NOT IN ('Z', 'z')       -- filter-fail
        GROUP BY UNIQUEID, GENE, CALL, FRS
    """)
    con.execute(f"""
        COPY (
            SELECT UNIQUEID, MUTATION, FRS, IS_MINOR
            FROM   prepared
            ORDER BY UNIQUEID, MUTATION, FRS
        ) TO '{mutations_path}' (FORMAT CSV, HEADER)
    """)

    n_prepared, n_minor, n_no_frs, n_isolates_mut = con.execute("""
        SELECT count(*),
               count(*) FILTER (WHERE IS_MINOR),
               count(*) FILTER (WHERE FRS IS NULL),
               count(DISTINCT UNIQUEID)
        FROM prepared
    """).fetchone()
    n_at_threshold = None
    if frs is not None:
        n_at_threshold = con.execute(
            "SELECT count(*) FROM prepared WHERE FRS >= ?", [frs]).fetchone()[0]

    n_cohort = con.execute("SELECT count(*) FROM cohort").fetchone()[0]
    # The paper's 39,358 is a COHORT figure -- samples carrying an R/S
    # phenotype for any drug -- not a per-drug one. Both counts are reported,
    # and only the cohort-level one is ever compared.
    n_cohort_phenotyped = con.execute(f"""
        SELECT count(DISTINCT ph.UNIQUEID)
        FROM   {phenotype_source} ph
        JOIN   cohort USING (UNIQUEID)
        WHERE  ph.{col} IN ('R','S')
          {quality_clause}
    """).fetchone()[0]
    n_samples, n_r = con.execute(
        "SELECT count(*), count(*) FILTER (WHERE PHENOTYPE = 'R') FROM pheno"
    ).fetchone()

    report = {
        "drug": drug,
        "cryptic_version": _release(con),
        "dataset_tag": dataset_tag,
        "preparation": PREPARATION,
        "phenotype_source": phenotype_source,
        "genes_requested": genes,
        # Recorded, not applied: catomatic applies the threshold.
        "frs_threshold": frs,
        "frs_source": "variants: MINOR_READS / COVERAGE if MINOR_READS > 0 else 1",
        "n_cohort_tag_only": n_tag_only,
        "n_cohort_samples": n_cohort,
        "n_cohort_phenotyped_any_drug": n_cohort_phenotyped,
        "n_phenotyped_this_drug": n_samples,
        "n_low_quality_measurements_dropped": n_low_quality,
        "n_conflicting_phenotype_resolved_R": n_conflicting,
        "n_resistant": n_r,
        "n_susceptible": n_samples - n_r,
        "n_mutation_rows_in_scope": n_raw,
        "n_dropped_null_call": n_null,
        "n_dropped_unnamed_minor": n_unnamed,
        "n_dropped_synonymous": n_syn,
        "n_dropped_filter_fail": n_z,
        "n_mutation_rows": n_prepared,
        "n_minor_allele_rows": n_minor,
        "n_rows_without_frs": n_no_frs,
        "n_rows_at_frs_threshold": n_at_threshold,
        "n_isolates_with_a_mutation": n_isolates_mut,
        "samples_file": samples_path.name,
        "mutations_file": mutations_path.name,
        # The paper's own count for the training cohort, carried so a reader of
        # the report can see the delta without going to the publication. The
        # paper notes its figure is itself seven fewer than the list used to
        # build WHOv1, "the reason for this is unknown", so agreement here is
        # stated as a delta and never as identity.
        "reference_n_phenotyped": 39358 if dataset_tag == "CRyPTIC-v1.0" else None,
    }
    ref = report["reference_n_phenotyped"]
    if ref:
        report["delta_vs_reference"] = n_cohort_phenotyped - ref
        report["delta_pct"] = round(100.0 * (n_cohort_phenotyped - ref) / ref, 3)
        report["delta_is_over"] = "cohort phenotyped for any drug"

    # ---- wildcards -------------------------------------------------------
    # catomatic's piezo export requires a wildcards file: the GARC1 rules a
    # catalogue carries beyond its explicit entries. catomatic ships a TEMPLATE
    # whose key is the literal string "gene", not a gene list, so it cannot be
    # used as-is against a real cohort.
    #
    # The rules below are catomatic's own defaults, verbatim, expanded over the
    # genes in scope. For rifampicin and bedaquiline the result is the same
    # rule set as the authors' data/wildcards/<drug>_wildcards.json. Supply
    # --wildcards to override, which is the right move if the grading rules are
    # ever a finding rather than a default.
    wildcard_genes = list(genes) if genes else [g for (g,) in con.execute(
        "SELECT DISTINCT GENE FROM joined ORDER BY 1").fetchall() if g]
    rules = {
        "*=": {"pred": "S", "evid": {"default_rule": "True"}},
        "-*_indel": {"pred": "U", "evid": {"default_rule": "True"}},
        "*_indel": {"pred": "U", "evid": {"default_rule": "True"}},
        "-*?": {"pred": "U", "evid": {"default_rule": "True"}},
        "*?": {"pred": "U", "evid": {"default_rule": "True"}},
        "del_0.0": {"pred": "U", "evid": {"default_rule": "True"}},
    }
    wildcards = {f"{g}@{suffix}": rule
                 for g in wildcard_genes for suffix, rule in rules.items()}
    (out_dir / f"wildcards_{drug}.json").write_text(
        json.dumps(wildcards, indent=2) + "\n")
    report["n_genes"] = len(wildcard_genes)
    report["wildcards_file"] = f"wildcards_{drug}.json"
    report["wildcards_origin"] = (
        "catomatic default rules, expanded over the genes in scope; not a "
        "curated rule set")

    (out_dir / f"cohort_{drug}.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def main() -> None:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--db", type=Path, required=True)
    p.add_argument("--drug", required=True)
    p.add_argument("--dataset-tag", default="CRyPTIC-v1.0",
                   help="wgs_samples.dataset value defining the cohort")
    p.add_argument("--phenotype-source", default="dst_measurements",
                   choices=sorted(PHENOTYPE_SOURCES),
                   help="dst_measurements is the DST phenotype the catomatic "
                        "cohort uses; ukmyc_phenotypes is the MIC-plate reading "
                        "the feature marts use, and yields a third of the cohort")
    p.add_argument("--genes", default=None,
                   help="comma-separated gene restriction, e.g. rpoB. Omit to "
                        "grade every gene, which is not what the published "
                        "per-drug catalogues do")
    p.add_argument("--frs", type=float, default=None,
                   help="the read-support threshold catomatic will apply. "
                        "Recorded and counted here, not applied: the mutations "
                        "table carries every row with its FRS")
    p.add_argument("--threads", type=int, default=None,
                   help="DuckDB threads; default is every core it can see")
    p.add_argument("--memory-limit", default=None,
                   help="DuckDB memory limit, e.g. 12GB")
    p.add_argument("--out", type=Path, default=Path("."))
    a = p.parse_args()
    genes = [g.strip() for g in a.genes.split(",")] if a.genes else None
    r = extract(a.db, a.drug, a.dataset_tag, a.frs, a.out, a.phenotype_source, genes,
                a.threads, a.memory_limit)
    print(f"{r['drug']:<5} {r['cryptic_version']:<12} cohort={r['n_cohort_samples']} "
          f"phenotyped(any)={r['n_cohort_phenotyped_any_drug']} "
          f"phenotyped({r['drug']})={r['n_phenotyped_this_drug']} (R={r['n_resistant']}) "
          f"mutations={r['n_mutation_rows']} (minor={r['n_minor_allele_rows']}) "
          f"frs={r['frs_threshold']}"
          + (f" delta_vs_paper={r['delta_vs_reference']:+}"
             if r.get("delta_vs_reference") is not None else ""))


if __name__ == "__main__":
    main()
