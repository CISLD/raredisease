process PAD_SALTSHAKER_SAMPLES {
    tag "$meta.id"
    label 'process_single'

    // same image as SVDB_MERGE (svdb is python, so python3 is present)
    conda "${moduleDir}/../../../nf-core/svdb/merge/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/f5/f59712ead354411dd8bea4918d777737ca4ef2ad1360289507fe35acb688e74f/data':
        'community.wave.seqera.io/library/bcftools_svdb:12db401acbacc624' }"

    input:
    tuple val(meta), path(vcf), path(ref_vcf)   // ref_vcf: any caller VCF of the case; defines sample columns and order

    output:
    tuple val(meta), path("*_padded.vcf.gz"), emit: vcf

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # Make the (merged) saltshaker VCF carry exactly the sample columns of ref_vcf, in the
    # same order. Missing samples get ./. . svdb --same_order writes records that only one
    # input has with that input's own columns, so a 1-sample mitosalt VCF breaks bcftools view.
    bcftools query -l ${ref_vcf} > samples.txt

    bcftools view ${vcf} | python3 -c '
import sys
order = [l.strip() for l in open("samples.txt") if l.strip()]
idx = None
for line in sys.stdin:
    if line.startswith("##"):
        sys.stdout.write(line); continue
    f = line.rstrip("\\n").split("\\t")
    if line.startswith("#CHROM"):
        have = f[9:]
        extra = [s for s in have if s not in order]
        if extra:
            sys.exit("saltshaker VCF has samples not in the case: %s" % ",".join(extra))
        idx = {s: 9 + i for i, s in enumerate(have)}
        sys.stdout.write("\\t".join(f[:9] + order) + "\\n"); continue
    sys.stdout.write("\\t".join(f[:9] + [f[idx[s]] if s in idx else "./." for s in order]) + "\\n")
' | bcftools view --output-type z --output ${prefix}_padded.vcf.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo '' | gzip > ${prefix}_padded.vcf.gz
    """
}
