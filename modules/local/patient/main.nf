process PATIENT_CONCATENATE {
    tag "${patient}"
    label "process_single"

    input:
    tuple val(patient), path(files)

    output:
    tuple val(patient), path("${patient}_cdr3.tsv"), emit: patient_cdr3

    script:
    """
    # Build in a temp file, then mv: when the patient ID equals the sample ID (one sample per
    # patient) the output name equals the staged input name, and writing straight to it would
    # truncate the input (a symlink into the upstream work dir) before it is read.
    head -n 1 ${files[0]} > ${patient}_cdr3.tmp
    tail -n +2 -q ${files.join(' ')} >> ${patient}_cdr3.tmp
    mv -f ${patient}_cdr3.tmp ${patient}_cdr3.tsv
    """
}
