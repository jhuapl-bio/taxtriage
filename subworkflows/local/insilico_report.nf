//
// INSILICO_REPORT: summary page + samplesheet of the in-silico datasets a run made.
//
// Runs where the datasets are injected into the pipeline (workflows/taxtriage.nf), so it works
// whether or not the run goes on to align them: --mode insilico stops before alignment and this
// page is its report. Output only (<outdir>/simulation/summary).
//
include { INSILICO_SUMMARY } from '../../modules/local/insilico_summary'

workflow INSILICO_REPORT {
    take:
    ch_insilico_reads      // tuple(meta, reads): every simulated / subsampled / spiked dataset
    ch_insilico_manifests  // subsample / spike-in manifests
    ch_insilico_truth      // <sample>.sim_truth.tsv
    ch_preppedfiles        // tuple(meta, fastas, merged_map, gcfids) from REFERENCE_PREP

    main:
    // One row per dataset. The header row is the seed; insilico_summary.py finds it wherever it lands.
    ch_datasets = ch_insilico_reads
        .map { meta, reads ->
            def fl = (reads instanceof List) ? reads : [reads]
            [meta.id, meta.parent_id ?: '', meta.platform ?: '', meta.single_end ? 'single' : 'paired',
             meta.read_count ?: '', fl.collect { f -> f.getName() }.join(';')].join('\t')
        }
        .collectFile(name: 'insilico_datasets.tsv', newLine: true, sort: true,
                     seed: ['dataset_id', 'parent_id', 'platform', 'layout', 'read_count', 'files'].join('\t'))

    ch_reads = ch_insilico_reads
        .flatMap { meta, reads -> (reads instanceof List) ? reads : [reads] }
        .collect()
        .ifEmpty([])

    // Merged accession maps of the source samples: organism names and taxids for the communities
    ch_maps = ch_preppedfiles
        .filter { meta, fastas, mergedmap, gcfids -> !meta.control && !meta.insilico }
        .map { meta, fastas, mergedmap, gcfids -> mergedmap }
        .flatten()
        .filter { f -> f != null && !f.getName().startsWith('NO_FILE') }
        .unique { f -> f.toString() }
        .collect()
        .ifEmpty([])

    ch_settings = Channel.value(
        groovy.json.JsonOutput.toJson([
            mode                     : params.mode,
            generate_iss             : params.generate_iss,
            generate_nanosim         : params.generate_nanosim,
            sim_nreads               : params.sim_nreads,
            sim_nsamples             : params.sim_nsamples,
            sim_ont_divisor          : params.sim_ont_divisor,
            iss_model                : params.iss_model,
            iss_mode                 : params.iss_mode,
            abundance_source         : params.sim_abundance ? "custom (${params.sim_abundance})"
                                       : (params.sim_random_abundance ? 'random (Dirichlet)' : 'kraken2 report'),
            sim_subsample            : params.sim_subsample,
            sim_subsample_mode       : params.sim_subsample_mode,
            sim_series_counts        : params.sim_series_counts,
            sim_series_replicates    : params.sim_series_replicates,
            sim_subsample_seed       : params.sim_subsample_seed,
            sim_keep_subsampled_fastq: params.sim_keep_subsampled_fastq,
            background_reads         : params.background_reads,
            spikein_sheet            : params.spikein_sheet,
            db                       : params.db,
        ])
    ).collectFile(name: 'insilico_settings.json')

    INSILICO_SUMMARY(
        ch_datasets,
        ch_reads,
        ch_insilico_manifests.collect().ifEmpty([]),
        ch_insilico_truth.collect().ifEmpty([]),
        ch_maps,
        ch_settings
    )

    emit:
    html        = INSILICO_SUMMARY.out.html
    samplesheet = INSILICO_SUMMARY.out.samplesheet
    versions    = INSILICO_SUMMARY.out.versions
}
