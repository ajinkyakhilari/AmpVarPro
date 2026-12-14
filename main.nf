#!/usr/bin/env nextflow
/*
 * AmpVarPro (Nextflow DSL2)
 * ONT P. falciparum amplicon panel variant calling, one parallel branch per barcode.
 *
 *   chopper -> minimap2 -> [samtools -L] -> [iVar trim] -> per-amplicon downsampling
 *   -> samtools coverage -> Clair3 -> snpEff, plus a run-level amplicon depth summary.
 */

nextflow.enable.dsl = 2

def ploidyFlag(String p) {
    switch (p) {
        case 'haploid_sensitive': return '--haploid_sensitive'
        case 'haploid_precise':   return '--haploid_precise'
        case 'diploid':           return ''
        default: error "--clair3_ploidy must be haploid_sensitive, haploid_precise or diploid (got '${p}')"
    }
}

def optFile(p) { p ? file(p, checkIfExists: true) : [] }

// Output folder: --out_dir (EPI2ME convention) or --outdir
def outDir() { params.out_dir ?: (params.outdir ?: 'results') }

/* ------------------------------------------------------------------ processes */

process FAIDX {
    label 'small'
    input:  path fasta
    output: path "${fasta}.fai"
    script: "samtools faidx ${fasta}"
    stub:   "touch ${fasta}.fai"
}

process MM2_INDEX {
    label 'heavy'
    input:  path fasta
    output: path 'reference.mmi'
    script: "minimap2 -x map-ont -t ${task.cpus} -d reference.mmi ${fasta}"
    stub:   "touch reference.mmi"
}

process CHOPPER {
    tag "${bc}"
    label 'heavy'
    publishDir "${outDir()}/${bc}", mode: params.publish_mode, pattern: '*.{tsv,log}'

    input:
    tuple val(bc), path(fastqs, stageAs: 'in/*')

    output:
    tuple val(bc), path("${bc}.filt.fastq.gz"), emit: reads
    path "${bc}.chopper.counts.tsv",            emit: counts
    path "${bc}.chopper.log"

    script:
    def maxlen = params.max_len ? "--maxlength ${params.max_len}" : ''
    def head   = params.headcrop ? "--headcrop ${params.headcrop}" : ''
    def tail   = params.tailcrop ? "--tailcrop ${params.tailcrop}" : ''
    """
    cat in/* | gzip -dc \\
      | chopper -q ${params.min_qual} -l ${params.min_len} ${maxlen} ${head} ${tail} -t ${task.cpus} \\
          2> ${bc}.chopper.log \\
      | gzip > ${bc}.filt.fastq.gz

    n_in=\$(cat in/* | gzip -dc | awk 'END{print NR/4}')
    n_out=\$(gzip -dc ${bc}.filt.fastq.gz | awk 'END{print NR/4}')
    printf "sample\\treads_in\\treads_out\\n${bc}\\t%s\\t%s\\n" "\$n_in" "\$n_out" > ${bc}.chopper.counts.tsv
    """

    stub:
    """
    touch ${bc}.filt.fastq.gz ${bc}.chopper.log
    printf "sample\\treads_in\\treads_out\\n${bc}\\t0\\t0\\n" > ${bc}.chopper.counts.tsv
    """
}

process ALIGN {
    tag "${bc}"
    label 'heavy'
    publishDir "${outDir()}/${bc}", mode: params.publish_mode, enabled: params.publish_intermediate

    input:
    tuple val(bc), path(reads)
    path mmi

    output:
    tuple val(bc), path("${bc}.aln.bam"), path("${bc}.aln.bam.bai")

    script:
    """
    minimap2 -ax map-ont --secondary=no -t ${task.cpus} ${mmi} ${reads} \\
      | samtools view -b -F 0x904 -@ ${task.cpus} - \\
      | samtools sort -@ ${task.cpus} -o ${bc}.aln.bam -
    samtools index ${bc}.aln.bam
    """
    stub: "touch ${bc}.aln.bam ${bc}.aln.bam.bai"
}

process REGION_FILTER {
    tag "${bc}"
    label 'medium'
    publishDir "${outDir()}/${bc}", mode: params.publish_mode, enabled: params.publish_intermediate

    input:
    tuple val(bc), path(bam), path(bai)
    path regions

    output:
    tuple val(bc), path("${bc}.region.bam"), path("${bc}.region.bam.bai")

    script:
    """
    samtools view -@ ${task.cpus} -b -L ${regions} -o ${bc}.region.bam ${bam}
    samtools index ${bc}.region.bam
    """
    stub: "touch ${bc}.region.bam ${bc}.region.bam.bai"
}

process IVAR_TRIM {
    tag "${bc}"
    label 'medium'
    publishDir "${outDir()}/${bc}", mode: params.publish_mode, enabled: params.publish_intermediate,
               pattern: '*.{bam,bai,log}'

    input:
    tuple val(bc), path(bam), path(bai)
    path primers

    output:
    tuple val(bc), path("${bc}.primerclipped.sorted.bam"), path("${bc}.primerclipped.sorted.bam.bai"), emit: bam
    path "${bc}.ivar_trim.log"

    script:
    """
    ivar trim -i ${bam} -b ${primers} -e -m ${params.ivar_min_len} -s 4 -q 0 -p ${bc}.primerclipped \\
      > ${bc}.ivar_trim.log 2>&1
    samtools sort -@ ${task.cpus} -o ${bc}.primerclipped.sorted.bam ${bc}.primerclipped.bam
    samtools index ${bc}.primerclipped.sorted.bam
    rm -f ${bc}.primerclipped.bam
    """
    stub: "touch ${bc}.primerclipped.sorted.bam ${bc}.primerclipped.sorted.bam.bai ${bc}.ivar_trim.log"
}

process DEFINE_AMPLICONS {
    label 'small'
    publishDir "${outDir()}/summary", mode: params.publish_mode

    input:
    path amplicon_bed, stageAs: 'in_amplicons.bed'
    path primers,      stageAs: 'in_primers.bed'
    path regions,      stageAs: 'in_regions.bed'

    output:
    path 'amplicons.bed'

    script:
    def a = amplicon_bed ? "--amplicon-bed in_amplicons.bed" :
            primers      ? "--primer-bed in_primers.bed"     :
                           "--regions in_regions.bed"
    "amplicon_tools.py define ${a} --out amplicons.bed"
    stub: "printf 'chr\\t0\\t100\\tamp1\\n' > amplicons.bed"
}

process DOWNSAMPLE {
    tag "${bc}"
    label 'small'
    publishDir "${outDir()}/${bc}", mode: params.publish_mode

    input:
    tuple val(bc), path(bam), path(bai)
    path amplicons

    output:
    tuple val(bc), path("${bc}.calls.bam"), path("${bc}.calls.bam.bai"), emit: bam
    path "${bc}.amplicon_downsample.tsv",                                emit: stats

    script:
    def sb = params.strand_balance ? '' : '--no-strand-balance'
    """
    amplicon_tools.py downsample \\
      --input ${bam} --output ${bc}.calls.bam --amplicons ${amplicons} \\
      --stats ${bc}.amplicon_downsample.tsv --sample ${bc} \\
      --cap ${params.cap_depth} --seed ${params.cap_seed} \\
      --min-amplicon-frac ${params.min_amplicon_frac} ${sb}
    """
    stub:
    """
    touch ${bc}.calls.bam ${bc}.calls.bam.bai
    printf "sample\\tamplicon\\tchrom\\tstart\\tend\\treads_fwd\\treads_rev\\tkept_fwd\\tkept_rev\\tkept_total\\n" > ${bc}.amplicon_downsample.tsv
    """
}

process COVERAGE {
    tag "${bc}"
    label 'small'
    publishDir "${outDir()}/${bc}", mode: params.publish_mode

    input:  tuple val(bc), path(bam), path(bai)
    output: path "${bc}.coverage.txt"
    script: "samtools coverage ${bam} > ${bc}.coverage.txt"
    stub:   "touch ${bc}.coverage.txt"
}

process CLAIR3 {
    tag "${bc}"
    label 'heavy'
    publishDir "${outDir()}/${bc}", mode: params.publish_mode,
               saveAs: { f -> f.startsWith('clair3_run') ? null : f }

    input:
    tuple val(bc), path(bam), path(bai)
    tuple path(fasta), path(fai)
    path bed, stageAs: 'clair3_regions.bed'
    path model_dir, stageAs: 'clair3_model'
    val model_name

    output:
    tuple val(bc), path("${bc}.clair3.vcf.gz"), path("${bc}.clair3.vcf.gz.tbi"), emit: vcf
    path "${bc}.clair3.log"

    script:
    def bed_arg = bed ? '--bed_fn=clair3_regions.bed' : ''
    def ploidy  = ploidyFlag(params.clair3_ploidy)
    """
    # Model: the staged folder, or a model name looked up next to run_clair3.sh
    SPEC='${model_name}'
    MODEL=''
    if [ -d clair3_model ]; then
        MODEL="\$(readlink -f clair3_model)"
    else
        BIN=\$(dirname "\$(readlink -f "\$(command -v run_clair3.sh)")")
        for d in "\$BIN/models/\$SPEC" "\$BIN/../models/\$SPEC" "\${CONDA_PREFIX:-/nonexistent}/bin/models/\$SPEC"; do
            if [ -d "\$d" ]; then MODEL="\$d"; break; fi
        done
    fi
    if [ -z "\$MODEL" ]; then
        echo "Clair3 model '\$SPEC' not found. Models available next to run_clair3.sh:" >&2
        ls "\$BIN/models" "\$BIN/../models" 2>/dev/null >&2 || true
        exit 1
    fi
    echo "Clair3 model: \$MODEL" > ${bc}.clair3.log

    run_clair3.sh \\
      --bam_fn=${bam} \\
      --ref_fn=${fasta} \\
      --model_path="\$MODEL" \\
      --platform=${params.clair3_platform} \\
      --threads=${task.cpus} \\
      --output=clair3_run \\
      --sample_name=${bc} \\
      --include_all_ctgs \\
      ${bed_arg} ${ploidy} ${params.clair3_extra} >> ${bc}.clair3.log 2>&1

    cp clair3_run/merge_output.vcf.gz     ${bc}.clair3.vcf.gz
    cp clair3_run/merge_output.vcf.gz.tbi ${bc}.clair3.vcf.gz.tbi
    """
    stub: "touch ${bc}.clair3.vcf.gz ${bc}.clair3.vcf.gz.tbi ${bc}.clair3.log"
}

process SNPEFF {
    tag "${bc}"
    label 'medium'
    publishDir "${outDir()}/${bc}", mode: params.publish_mode

    input:
    tuple val(bc), path(vcf), path(tbi)
    path config,  stageAs: 'snpeff_cfg/snpEff.config'
    path datadir, stageAs: 'snpeff_data'

    output:
    path "${bc}.ann.vcf"
    path "${bc}.snpEff_summary.html"
    path "${bc}.snpEff_summary.genes.txt", optional: true

    script:
    def cfg  = config  ? '-c snpeff_cfg/snpEff.config' : ''
    def data = datadir ? '-dataDir "\$PWD/snpeff_data"' : ''
    """
    snpEff -Xmx${params.snpeff_mem} ${cfg} ${data} \\
      -stats ${bc}.snpEff_summary.html \\
      ${params.snpeff_db} ${vcf} > ${bc}.ann.vcf
    """
    stub: "touch ${bc}.ann.vcf ${bc}.snpEff_summary.html"
}

process SUMMARY {
    label 'small'
    publishDir "${outDir()}/summary", mode: params.publish_mode

    input:
    path ds_stats, stageAs: 'ds/*'
    path counts,   stageAs: 'counts/*'

    output:
    path 'amplicon_depth_summary.tsv'
    path 'read_filter_summary.tsv'

    script:
    """
    if ls ds/* >/dev/null 2>&1; then
        awk 'FNR==1 && NR!=1 {next} {print}' ds/* > amplicon_depth_summary.tsv
    else
        echo "downsampling disabled" > amplicon_depth_summary.tsv
    fi
    awk 'FNR==1 && NR!=1 {next} {print}' counts/* > read_filter_summary.tsv
    """
    stub: "touch amplicon_depth_summary.tsv read_filter_summary.tsv"
}

/* ------------------------------------------------------------------ workflow */

workflow {
    // ---- checks
    if (!params.input_dir || !params.reference || !params.snpeff_db)
        error "Required: --input_dir, --reference, --snpeff_db"
    if (params.do_ivar_trim && !params.primer_bed)
        error "--primer_bed is required with --do_ivar_trim"
    if (params.cap_depth > 0 && !(params.amplicon_bed || params.primer_bed || params.regions))
        error "--cap_depth needs --amplicon_bed, --primer_bed or --regions to define amplicons"
    if (params.clair3_model_dir && params.clair3_model)
        error "Use either --clair3_model or --clair3_model_dir, not both"
    if (!params.clair3_model_dir && !params.clair3_model)
        error "Choose a Clair3 model with --clair3_model <name> or --clair3_model_dir <path>"
    ploidyFlag(params.clair3_ploidy)  // validates the value

    // Clair3 model: a host folder is staged into the task (visible in containers);
    // a bare name is looked up next to run_clair3.sh (conda env, local install or Clair3 image)
    def model_dir  = []
    def model_name = params.clair3_model ?: ''
    if (params.clair3_model_dir)
        model_dir = file(params.clair3_model_dir, checkIfExists: true)
    else if (params.clair3_models_root)
        model_dir = file("${params.clair3_models_root}/${params.clair3_model}", checkIfExists: true)
    def model_spec = model_dir ?: "${model_name} (looked up next to run_clair3.sh)"

    // snpEff: custom config and data folder (data defaults to <config folder>/data)
    def snpeff_cfg  = optFile(params.snpeff_config)
    def snpeff_data = []
    if (params.snpeff_datadir)
        snpeff_data = file(params.snpeff_datadir, checkIfExists: true)
    else if (snpeff_cfg && file("${snpeff_cfg.parent}/data").exists())
        snpeff_data = file("${snpeff_cfg.parent}/data")

    def ref      = file(params.reference, checkIfExists: true)
    def regions  = optFile(params.regions)
    def primers  = optFile(params.primer_bed)
    def ampbed   = optFile(params.amplicon_bed)

    log.info """
    AmpVarPro  |  input: ${params.input_dir}  |  outdir: ${outDir()}
    chopper    q>=${params.min_qual}  len ${params.min_len}-${params.max_len ?: 'no max'}
    iVar trim  ${params.do_ivar_trim}  |  cap ${params.cap_depth} reads/amplicon
    software   ${workflow.containerEngine ?: (workflow.profile.contains('conda') ? 'conda' : 'local PATH')}  (profile: ${workflow.profile})
    Clair3     model ${model_spec}  |  ploidy ${params.clair3_ploidy}  |  platform ${params.clair3_platform}
    """.stripIndent()

    // ---- barcodes
    reads_ch = Channel
        .fromPath("${params.input_dir}/${params.barcode_prefix}*", type: 'dir')
        .map { d -> tuple(d.name, d.listFiles().findAll { it.name ==~ /.*\.(fastq|fq)\.gz$/ }.sort()) }
        .filter { bc, fq -> fq }
        .ifEmpty { error "No '${params.barcode_prefix}*' folders with FASTQs in ${params.input_dir}" }

    // ---- reference
    fai = FAIDX(ref)
    mmi = MM2_INDEX(ref)

    // ---- per-barcode branch
    CHOPPER(reads_ch)
    bam = ALIGN(CHOPPER.out.reads, mmi)

    if (params.regions)      bam = REGION_FILTER(bam, regions)
    if (params.do_ivar_trim) bam = IVAR_TRIM(bam, primers).bam

    if (params.cap_depth > 0) {
        amplicons = DEFINE_AMPLICONS(ampbed, primers, regions)
        DOWNSAMPLE(bam, amplicons)
        calls     = DOWNSAMPLE.out.bam
        ds_stats  = DOWNSAMPLE.out.stats.collect()
        clair_bed = params.regions ? Channel.value(regions) : amplicons
    } else {
        calls     = bam
        ds_stats  = Channel.value([])
        clair_bed = params.regions ? Channel.value(regions)
                  : (params.amplicon_bed ? Channel.value(ampbed) : Channel.value([]))
    }

    COVERAGE(calls)
    ref_fai = fai.map { f -> tuple(ref, f) }   // value channel: reused by every barcode
    CLAIR3(calls, ref_fai, clair_bed, model_dir, model_name)
    SNPEFF(CLAIR3.out.vcf, snpeff_cfg, snpeff_data)
    SUMMARY(ds_stats, CHOPPER.out.counts.collect())
}

workflow.onComplete {
    log.info(workflow.success
        ? "[DONE] Results in ${outDir()}"
        : "[DONE] Finished with errors; see ${outDir()}/pipeline_info and .nextflow.log")
}
