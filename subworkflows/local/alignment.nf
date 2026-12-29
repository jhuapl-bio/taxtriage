//
// Check input samplesheet and get read channels
//

include { BWA_INDEX } from '../../modules/nf-core/bwa/index/main'
include { BWA_MEM } from '../../modules/nf-core/bwa/mem/main'
include { MINIMAP2_ALIGN } from '../../modules/nf-core/minimap2/align/main'
include { MINIMAP2_INDEX } from '../../modules/nf-core/minimap2/index/main'
include { HISAT2_ALIGN } from '../../modules/nf-core/hisat2/align/main'
include { SAMTOOLS_DEPTH } from '../../modules/nf-core/samtools/depth/main'
include { SAMTOOLS_FAIDX } from '../../modules/nf-core/samtools/faidx/main'
include { SAMTOOLS_INDEX } from '../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_MERGE } from '../../modules/nf-core/samtools/merge/main'
include { SAMTOOLS_COVERAGE } from '../../modules/nf-core/samtools/coverage/main'
include { SAMTOOLS_HIST_COVERAGE  }  from '../../modules/local/samtools_hist_coverage.nf'
include { BCFTOOLS_CONSENSUS } from '../../modules/nf-core/bcftools/consensus/main'
include { BCFTOOLS_MPILEUP } from '../../modules/nf-core/bcftools/mpileup/main'
include { BCFTOOLS_INDEX  } from '../../modules/nf-core/bcftools/index/main'
include { BCFTOOLS_STATS } from '../../modules/nf-core/bcftools/stats/main'
include { MERGE_FASTA } from '../../modules//local/merge_fasta'
include { SPLIT_VCF } from '../../modules/local/split_vcf'
include { BOWTIE2_ALIGN  } from '../../modules/nf-core/bowtie2/align/main'
include { RSEQC_BAMSTAT } from '../../modules/nf-core/rseqc/bamstat/main'
include { BEDTOOLS_DEPTHCOVERAGE } from '../../modules/local/bedtools_coverage'
include { BEDTOOLS_GENOMECOVERAGE } from '../../modules/local/bedtools_genomcov'
include { BEDTOOLS_BAMTOBED } from '../../modules/nf-core/bedtools/bamtobed/main'
include { BEDTOOLS_MASKFASTA } from '../../modules/nf-core/bedtools/maskfasta/main'


workflow ALIGNMENT {
    take:
    fastq_reads

    main:
    ch_bams = Channel.empty()
    ch_fasta = Channel.empty()
    ch_pileups = Channel.empty()
    ch_stats = Channel.empty()
    ch_depths = Channel.empty()
    ch_pafs = Channel.empty()
    ch_sams = Channel.empty()
    ch_aligners = Channel.empty()
    collected_bams  = Channel.empty()
    ch_bamstats = Channel.empty()
    ch_merged_fasta = Channel.empty()
    ch_merged_mpileup = Channel.empty()
    ch_bedgraphs = Channel.empty()
    ch_versions = Channel.empty()

    fastq_reads.set { ch_aligners }
    def idx = 0

    ch_aligners
        .flatMap { meta, fastq, fastas, _unused ->
            // Print 'fastas' for debugging purposes

            def outputs = []

            // Flatten 'fastas' by one level if it's nested
            def flattenedFastas = fastas.collectMany { it }
            def refCount = flattenedFastas.size()
            flattenedFastas.each { fastaItem ->
                // if fastaItem is a list
                if (fastaItem instanceof List) {
                    // If the item is a list of files, return each file separately
                    def fasta = fastaItem[0]
                    def id = "${meta.id}.${WorkflowTaxtriage.fastaStem(fasta.name)}"
                    def mm = meta.collectEntries{ k, v -> [k, v] }
                    mm.id = id
                    mm.oid = meta.id
                    mm.ref_count = refCount
                    outputs << [mm, fastq, fastaItem]
                } else {
                    // If the item is a single file, return it as is
                    def id = "${meta.id}.${WorkflowTaxtriage.fastaStem(fastaItem.name)}"
                    def mm = meta.collectEntries{ k, v -> [k, v] }
                    mm.id = id
                    mm.oid = meta.id
                    mm.ref_count = refCount
                    outputs.add([mm, fastq, fastaItem])
                }
            }
            // Return the collected outputs
            return  outputs
        }.set { ch_fasta_files_for_alignment }

    if (params.use_bt2){
        BOWTIE2_ALIGN(
            ch_fasta_files_for_alignment,
            true,
            true,
            params.minmapq ?: 0,
        )
        collected_bams = BOWTIE2_ALIGN.out.aligned
        ch_versions = ch_versions.mix(BOWTIE2_ALIGN.out.versions)
    } else if (params.use_hisat2) {
        // index = [fasta, hisat2/ index dir] built in REFERENCE_PREP; no splice sites
        HISAT2_ALIGN(
            ch_fasta_files_for_alignment.map{ m, fastq, fasta -> [m, fastq] },
            ch_fasta_files_for_alignment.map{ m, fastq, fasta -> [m, fasta] },
            ch_fasta_files_for_alignment.map{ m, fastq, fasta -> [m, [] ] },
            params.minmapq ?: 0,
        )
        ch_versions = ch_versions.mix(HISAT2_ALIGN.out.versions)

        collected_bams = HISAT2_ALIGN.out.bam
    } else {
        MINIMAP2_ALIGN(
            ch_fasta_files_for_alignment,
            true,
            true,
            true,
        )
        ch_versions = ch_versions.mix(MINIMAP2_ALIGN.out.versions)

        collected_bams = MINIMAP2_ALIGN.out.bam
    }

    sorted_bams = collected_bams

    sorted_bams
        .map { meta, file -> [groupKey(meta.oid, meta.ref_count), file] } // Emit each sample as soon as all its references complete
        .groupTuple(remainder: true) // Flush partial groups on close if any reference alignment was ignored
        .map { oid, files -> [[id: oid.toString()], files] } // Convert GroupKey back to plain String id
        .set{ merged_bams_channel }

    if (params.get_variants || params.reference_assembly){
        // With --use_bt2 / --use_hisat2 each reference travels as [fasta, index_dir];
        // bcftools / bedtools must only ever see the FASTA itself.
        ch_reference_only = ch_fasta_files_for_alignment.map { m, fastq, ref ->
            [m, ref instanceof List ? ref[0] : ref]
        }
        ch_bam_with_fasta = sorted_bams.join(ch_reference_only)

        BEDTOOLS_BAMTOBED(
            ch_bam_with_fasta.map{ m, bam, _unused -> [m, bam] },
        )
        // join ch_bam_With_fasta to BEDTOOLS_BAMTOBED
        ch_beds = ch_bam_with_fasta.join(BEDTOOLS_BAMTOBED.out.bed)
        // merge bamtobed output bed file into ch_fasta_files_for_alignment
        BCFTOOLS_MPILEUP(
            ch_beds.map{ m, bam, fasta, bed -> [m, bam, bed] },
            ch_beds.map{ m, bam, fasta, bed -> [m, fasta] },
            false
        ).set{ transposed_fastas }

        ch_merged_mpileup = BCFTOOLS_MPILEUP.out.vcf.join(BCFTOOLS_MPILEUP.out.tbi)
        ch_merged_mpileup = ch_merged_mpileup.join(ch_reference_only)


        if (params.reference_assembly){
            //
            // Mask regions in consensus with BEDTools
            //
            BEDTOOLS_MASKFASTA(
                ch_beds.map{ m, bam, fasta, bed -> [m, bed] },
                ch_beds.map{ m, bam, fasta, bed -> fasta },
            )
            //
            // Call consensus sequence with BCFTools
            //
            BCFTOOLS_CONSENSUS(
                ch_merged_mpileup.join(BEDTOOLS_MASKFASTA.out.fasta),
            )
            ch_fasta = BCFTOOLS_CONSENSUS.out.fasta
        }
    }
    // Split the channel based on the condition
    merged_bams_channel
        .branch {
            mergeNeeded: it[1].size() > 1
            noMergeNeeded: it[1].size() == 1
        }
        .set { branchedChannels }

    SAMTOOLS_MERGE(
        branchedChannels.mergeNeeded
    )
    //  // // Unified channel from both merged and non-merged BAMs
    SAMTOOLS_MERGE.out.bam.mix( branchedChannels.noMergeNeeded ).set { collected_bams }
    ch_versions = ch_versions.mix(SAMTOOLS_MERGE.out.versions)

    // // Join the channels on 'id' and append the BAM files to the fastq_reads entries
    fastq_reads.map { item -> [item[0].id, item] } // Map to [id, originalItem]
        .join(collected_bams.map { item -> [item[0].id, item] }, by: 0)
        .map { joinedItems ->
            def item1 = joinedItems[1] // Original item from Channel1
            def item2 = joinedItems[2] // Original item from Channel2
            // Now you can merge item1 and item2 as needed
            return [item1[0], item2[1]] // Adjust based on how you need the merged items
        }.set{ collected_bams }

    // // // Example to view the output
    // SAMTOOLS_DEPTH(
    //     collected_bams
    // )
    SAMTOOLS_INDEX(
        collected_bams
    )
    ch_versions = ch_versions.mix(SAMTOOLS_INDEX.out.versions)
    collected_bams.join(SAMTOOLS_INDEX.out.csi).set{ sorted_bams_with_index }

    SAMTOOLS_COVERAGE(
        sorted_bams_with_index
    )
    ch_versions = ch_versions.mix(SAMTOOLS_COVERAGE.out.versions)
    // Run the bedtools genomecoverage for downstream stats
    // When compare_references is active (params.fast == false), the bedgraph
    // is never consumed by conflict_regions.py — it uses sourmash shared-window
    // sketches instead. Skip to save wallclock + I/O.
    if (params.fast) {
        BEDTOOLS_GENOMECOVERAGE(
            sorted_bams_with_index.map{
                m, bam, csi -> return [m, bam]
            }
        )
        ch_versions = ch_versions.mix(BEDTOOLS_GENOMECOVERAGE.out.versions)
        BEDTOOLS_GENOMECOVERAGE.out.bedgraph.set{ ch_bedgraphs }
    } else {
        // Emit a placeholder NO_FILE bedgraph so downstream channel joins still work
        sorted_bams_with_index.map{
            m, bam, csi -> return [m, file("$projectDir/assets/NO_FILE_bedgraph")]
        }.set{ ch_bedgraphs }
    }

    ch_stats = SAMTOOLS_COVERAGE.out.coverage

    gcf_with_bam = collected_bams.join(fastq_reads.map{ m, fastq, fasta, map -> return [m, map] })

    SAMTOOLS_HIST_COVERAGE(
        gcf_with_bam
    )
    ch_versions = ch_versions.mix(SAMTOOLS_HIST_COVERAGE.out.versions)

    sorted_bams_with_index.join(fastq_reads.map{ m, fastq, fasta, map -> return [m, fasta] }).set{ sorted_bams_with_index_fasta }


    ch_bams =  sorted_bams_with_index
    // ch_depths = SAMTOOLS_DEPTH.out.tsv

    emit:
        mpileup = ch_merged_mpileup
        bams = ch_bams
        stats = ch_stats
        bedgraphs = ch_bedgraphs
        versions = ch_versions
}
