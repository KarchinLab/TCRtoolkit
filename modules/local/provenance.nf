// Run provenance: everything a methods section needs and nothing a run can reconstruct
// afterwards. Writes three files to <outdir>/pipeline_info/:
//
//   run_metadata.yml      pipeline version, git commit, container, Nextflow version,
//                         the exact command line, start time, work dir, profile
//   run_params.yml        every resolved parameter, including the defaults the user
//                         never typed - the thresholds a reader has to be told
//   software_versions.yml the version of every tool actually present in the container
//
// Without these a reader cannot say which code produced a figure: the container tag
// (:main) is mutable and the parameter defaults live only in nextflow.config.

process PIPELINE_PROVENANCE {
    tag "provenance"
    label 'process_single'

    input:
    val meta_json

    output:
    path "run_metadata.yml",      emit: metadata
    path "run_params.yml",        emit: params_file
    path "software_versions.yml", emit: versions

    script:
    def params_json = groovy.json.JsonOutput.toJson(params)
    """
    cat > _meta.json <<'TCRTK_META_EOF'
${meta_json}
TCRTK_META_EOF

    cat > _params.json <<'TCRTK_PARAMS_EOF'
${params_json}
TCRTK_PARAMS_EOF

    collect_provenance.py _meta.json _params.json
    """
}
