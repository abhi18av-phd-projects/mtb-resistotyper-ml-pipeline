/*
 * The Binary Builder, one task per drug.
 *
 * catomatic is consumed as published: it is on PyPI, it exposes a command-line
 * interface, and its dependencies already include piezo. No wrapper is written,
 * which is the point -- the claim this stage supports is that a published,
 * notebook-bound analysis survives being decomposed into declared cluster jobs,
 * and rewriting it would forfeit that claim.
 *
 * Read support is applied HERE, by catomatic's own --frs, on the FRS column
 * EXTRACT_COHORT derives from the variants table. That is how the authors
 * build, and the threshold is part of the grading, so it belongs with the
 * other grading parameters. The extraction reports how many rows carry an FRS
 * value and how many pass the threshold, so a threshold that discards most of
 * the cohort is visible in the cohort report rather than only in the result.
 *
 * Background and p arrive per drug. The published catalogues are built at
 * per-drug settings, and one background rate for every drug does not
 * reproduce them: rifampicin at 0.05 instead of 0.2 changes the call on 42
 * published entries and loses 5 more.
 */
process RUN_CATOMATIC {
    tag "${drug}/frs${frs}"
    label 'catalogue'

    input:
    tuple val(drug), val(dataset_tag), val(frs), val(background), val(p_value),
          path(samples), path(mutations), path(cohort), path(wildcards)

    output:
    tuple val(drug), val(dataset_tag), val(frs),
          path("catalogue_${drug}.csv"),
          path("catalogue_${drug}.json"),
          path("build_${drug}.json"), emit: catalogue

    script:
    def name = "${params.catalogue_name}-${dataset_tag}"
    def version = "${params.catalogue_version}"
    // String param, and "false" is truthy in Groovy.
    def strict = params.catalogue_strict_unlock.toString().toBoolean() ? '--strict_unlock' : ''
    // The manifest below is written by a Python heredoc, so the boolean has to be a Python
    // literal. Interpolating the param itself emitted `true`, which Python read as a name
    // and the stage died with a NameError after the catalogue had already been exported.
    def strict_py = params.catalogue_strict_unlock.toString().toBoolean() ? 'True' : 'False'
    // 'none' builds without a threshold. The manifest takes a Python literal,
    // for the same reason the boolean above does.
    def has_frs = !(frs == null || frs.toString() == 'none')
    def frs_arg = has_frs ? "--frs ${frs}" : ''
    def frs_py  = has_frs ? "${frs}" : 'None'
    """
    # Exported here, not read from the ambient environment: a task runs in a
    # container that inherits nothing, so a manifest that reads these from
    # os.environ records "unknown" for all three unless the process puts them
    # there. The first run of this stage did exactly that.
    export MTB_CONTAINER_TAG='${params.catalogue_container_tag}'
    export MTB_GIT_REVISION='${workflow.commitId ?: workflow.scriptId}'
    export NXF_UUID='${workflow.sessionId}'

    catomatic binary \\
        --samples ${samples} \\
        --mutations ${mutations} \\
        --to_piezo \\
        --outfile catalogue_${drug}.csv \\
        --genbank_ref '${params.catalogue_genbank_ref}' \\
        --catalogue_name '${name}' \\
        --version '${version}' \\
        --drug ${drug} \\
        --wildcards ${wildcards} \\
        --grammar ${params.catalogue_grammar} \\
        --values ${params.catalogue_values} \\
        --test ${params.catalogue_test} \\
        --background ${background} \\
        --p ${p_value} \\
        ${frs_arg} \\
        ${strict}

    catomatic binary \\
        --samples ${samples} \\
        --mutations ${mutations} \\
        --to_json \\
        --outfile catalogue_${drug}.json \\
        --test ${params.catalogue_test} \\
        --background ${background} \\
        --p ${p_value} \\
        ${frs_arg} \\
        ${strict}

    # The build manifest is what makes the catalogue interpretable later: the
    # compendium release and cohort come from the extraction's own report, and
    # the grading parameters, image tag and revision from this run. A catalogue
    # that cannot name these is not a release, it is a file.
    ${params.python_catalogue} - <<'PY'
import json, os
from pathlib import Path
cohort = json.loads(Path("${cohort}").read_text())
Path("build_${drug}.json").write_text(json.dumps({
    "drug": "${drug}",
    "catalogue_name": "${name}",
    "catalogue_version": "${version}",
    "genbank_ref": "${params.catalogue_genbank_ref}",
    "grading": {
        "test": "${params.catalogue_test}",
        "background": ${background},
        "p": ${p_value},
        "strict_unlock": ${strict_py},
        "grammar": "${params.catalogue_grammar}",
        "values": "${params.catalogue_values}",
        "frs_threshold": ${frs_py},
        "frs_applied_by": "catomatic --frs",
    },
    "cohort": cohort,
    "provenance": {
        "container_tag": os.environ.get("MTB_CONTAINER_TAG", "unknown"),
        "git_revision": os.environ.get("MTB_GIT_REVISION", "unknown"),
        "nextflow_run": os.environ.get("NXF_UUID", "unknown"),
    },
}, indent=2) + "\\n")
PY
    """

    stub:
    """
    printf 'GENBANK_REFERENCE,CATALOGUE_NAME,CATALOGUE_VERSION,CATALOGUE_GRAMMAR,PREDICTION_VALUES,DRUG,MUTATION,PREDICTION,SOURCE,EVIDENCE,OTHER\n' > catalogue_${drug}.csv
    printf 'NC_000962.3,stub,1,GARC1,RUS,${drug},rpoB@S450L,R,{},{},{}\n' >> catalogue_${drug}.csv
    echo '{"stub":true}' > catalogue_${drug}.json
    echo '{"drug":"${drug}","stub":true}' > build_${drug}.json
    """
}
