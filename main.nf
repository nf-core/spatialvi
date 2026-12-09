#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/spatialvi
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/nf-core/spatialvi
    Website: https://nf-co.re/spatialvi
    Slack  : https://nfcore.slack.com/channels/spatialvi
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { SPATIALVI               } from "./workflows/spatialvi"
include { PIPELINE_INITIALISATION } from "./subworkflows/local/utils_nfcore_spatialvi_pipeline"
include { PIPELINE_COMPLETION     } from "./subworkflows/local/utils_nfcore_spatialvi_pipeline"
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow NFCORE_SPATIALVI {

    take:
    samplesheet                    //    file: samplesheet read in from --input
    spaceranger_reference          //     dir: /path/to/reference
    spaceranger_probeset           //    file: /path/to/csv
    hd_bin_size                    // integer: Bin size for Visium HD
    segmentation_method            //  string: Cell segmentation method (Visium HD)
    segmentation_downscale         // integer: Downscale factor of the image for segmentation
    skip_downstream                // boolean: Whether to skip downstream steps or not
    qc_min_counts                  // integer: Minimum UMIs per spot
    qc_min_genes                   // integer: Minimum genes per spot
    qc_min_spots                   // integer: Minimum spots per gene
    qc_mito_threshold              //   float: Maximum mito. content per spot
    qc_ribo_threshold              //   float: Minimum ribo. content per spot
    qc_hb_threshold                //   float: Maximum haem. content per spot
    normalize_target_sum           //  string: Target sum of total count normalization
    n_highly_variable_genes        // integer: Number of HVGs to use
    hvg_flavor                     //  string: Flavor for HVG calculations
    n_principal_components         // integer: Number of principal components to compute
    pca_use_highly_variable        // boolean: Whether to only use highly variable genes for PCA
    n_neighbors                    // integer: Number of nearest neighbors to compute
    neighbors_n_pcs                // integer: Number of PCs to use for nearest neighbors
    umap_min_dist                  //   float: Minimum distance between embedded points
    umap_spread                    //   float: Scale of embedded points
    cluster_resolution             //   float: Spot clustering resolution
    rank_genes_method              //  string: Method to use for differential expression testing
    spatial_coord_type             //  string: Type of spatial coordinate system
    spatial_n_neighbors            // integer: Number of spatial neighborhoods
    svg_autocorr_method            // string : Autocorrelation method
    n_top_svgs                     // integer: Number of variable genes to plot
    skip_integration               // boolean: Whether to integrate sdata or not
    integration_method             //  string: Integration method to use
    integration_cluster_resolution //   float: Integration cluster resolution
    multiqc_config                 //    file: /path/to/multiqc/config
    multiqc_logo                   //    file: /path/to/multiqc/logo
    multiqc_methods_description    //    file: /path/to/multiqc/description

    main:
    //
    // WORKFLOW: Run pipeline
    //
    SPATIALVI (
        samplesheet,
        spaceranger_reference,
        spaceranger_probeset,
        hd_bin_size,
        segmentation_method,
        segmentation_downscale,
        skip_downstream,
        qc_min_counts,
        qc_min_genes,
        qc_min_spots,
        qc_mito_threshold,
        qc_ribo_threshold,
        qc_hb_threshold,
        normalize_target_sum,
        n_highly_variable_genes,
        hvg_flavor,
        n_principal_components,
        pca_use_highly_variable,
        n_neighbors,
        neighbors_n_pcs,
        umap_min_dist,
        umap_spread,
        cluster_resolution,
        rank_genes_method,
        spatial_coord_type,
        spatial_n_neighbors,
        svg_autocorr_method,
        n_top_svgs,
        skip_integration,
        integration_method,
        integration_cluster_resolution,
        multiqc_config,
        multiqc_logo,
        multiqc_methods_description,
    )

    emit:
    // Input and reference outputs
    untar                   = SPATIALVI.out.untar                   // channel: [ meta, dir ]
    reference_dir           = SPATIALVI.out.reference_dir           // channel: [ meta, dir ]

    // Pre-processing outputs
    fastqc                  = SPATIALVI.out.fastqc                  // channel: [ meta, html, zip ]
    spaceranger_dir         = SPATIALVI.out.spaceranger_dir         // channel: [ meta, dir ]
    segmentation_mask       = SPATIALVI.out.segmentation_mask       // channel: [ meta, tif ]
    segmentation_geojson    = SPATIALVI.out.segmentation_geojson    // channel: [ meta, geojson ]

    // SpatialData and AnnData outputs
    sdata_merged            = SPATIALVI.out.sdata_merged            // channel: [ zarr ]
    sdata_integrated        = SPATIALVI.out.sdata_integrated        // channel: [ meta, zarr ]
    adata_raw               = SPATIALVI.out.adata_raw               // channel: [ meta, h5ad ]
    adata                   = SPATIALVI.out.adata                   // channel: [ meta, h5ad ]
    adata_integrated        = SPATIALVI.out.adata_integrated        // channel: [ h5ad ]
    svg_csv                 = SPATIALVI.out.svg_csv                 // channel: [ meta, csv ]

    // Per-sample report outputs
    report_html             = SPATIALVI.out.report_html             // channel: [ meta, html ]
    report_notebook         = SPATIALVI.out.report_notebook         // channel: [ meta, qmd ]
    report_params_yaml      = SPATIALVI.out.report_params_yaml      // channel: [ meta, yml ]
    report_artifacts        = SPATIALVI.out.report_artifacts        // channel: [ meta, [ files ] ]
    report_extensions       = SPATIALVI.out.report_extensions       // channel: [ meta, dir ]

    // Integration report outputs
    integration_html        = SPATIALVI.out.integration_html        // channel: [ meta, html ]
    integration_notebook    = SPATIALVI.out.integration_notebook    // channel: [ meta, qmd ]
    integration_params_yaml = SPATIALVI.out.integration_params_yaml // channel: [ meta, yml ]
    integration_artifacts   = SPATIALVI.out.integration_artifacts   // channel: [ meta, [ files ] ]
    integration_extensions  = SPATIALVI.out.integration_extensions  // channel: [ meta, dir ]

    // Software versions and MultiQC
    versions                = SPATIALVI.out.versions                // channel: [ yml ]
    multiqc_files           = SPATIALVI.out.multiqc_files           // channel: [ html | dir ]
    multiqc_report          = SPATIALVI.out.multiqc_report          // channel: [ html ]
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        args,
        params.outdir,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main workflow
    //
    NFCORE_SPATIALVI (
        params.input,
        params.spaceranger_reference,
        params.spaceranger_probeset,
        params.hd_bin_size,
        params.segmentation_method,
        params.segmentation_downscale,
        params.skip_downstream,
        params.qc_min_counts,
        params.qc_min_genes,
        params.qc_min_spots,
        params.qc_mito_threshold,
        params.qc_ribo_threshold,
        params.qc_hb_threshold,
        params.normalize_target_sum,
        params.n_highly_variable_genes,
        params.hvg_flavor,
        params.n_principal_components,
        params.pca_use_highly_variable,
        params.n_neighbors,
        params.neighbors_n_pcs,
        params.umap_min_dist,
        params.umap_spread,
        params.cluster_resolution,
        params.rank_genes_method,
        params.spatial_coord_type,
        params.spatial_n_neighbors,
        params.svg_autocorr_method,
        params.n_top_svgs,
        params.skip_integration,
        params.integration_method,
        params.integration_cluster_resolution,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
    )

    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NFCORE_SPATIALVI.out.multiqc_report
    )

    //
    // Workflow outputs
    //
    ch_untar   = params.save_untar_output ? NFCORE_SPATIALVI.out.untar : channel.empty()
    ch_ref_dir = params.spaceranger_save_reference ? NFCORE_SPATIALVI.out.reference_dir : channel.empty()
    ch_report_params = NFCORE_SPATIALVI.out.report_params_yaml
        .join(NFCORE_SPATIALVI.out.report_notebook)
    ch_integration_params = NFCORE_SPATIALVI.out.integration_params_yaml
        .join(NFCORE_SPATIALVI.out.integration_notebook)
    ch_report_plots = NFCORE_SPATIALVI.out.report_artifacts
        .flatMap { meta, files -> to_plots(meta, files) }
    ch_integration_plots = NFCORE_SPATIALVI.out.integration_artifacts
        .flatMap { meta, files -> to_plots(meta, files) }

    publish:
    reference              = ch_ref_dir
    untar                  = ch_untar
    fastqc                 = NFCORE_SPATIALVI.out.fastqc
    spaceranger            = NFCORE_SPATIALVI.out.spaceranger_dir
    segmentation_mask      = NFCORE_SPATIALVI.out.segmentation_mask
    segmentation_geojson   = NFCORE_SPATIALVI.out.segmentation_geojson
    adata_raw              = NFCORE_SPATIALVI.out.adata_raw
    adata                  = NFCORE_SPATIALVI.out.adata
    svg_csv                = NFCORE_SPATIALVI.out.svg_csv
    report_html            = NFCORE_SPATIALVI.out.report_html
    report_notebook        = NFCORE_SPATIALVI.out.report_notebook
    report_params          = ch_report_params
    report_plots           = ch_report_plots
    report_extensions      = NFCORE_SPATIALVI.out.report_extensions
    sdata_merged           = NFCORE_SPATIALVI.out.sdata_merged
    adata_integrated       = NFCORE_SPATIALVI.out.adata_integrated
    sdata_integrated       = NFCORE_SPATIALVI.out.sdata_integrated
    integration_html       = NFCORE_SPATIALVI.out.integration_html
    integration_notebook   = NFCORE_SPATIALVI.out.integration_notebook
    integration_params     = ch_integration_params
    integration_plots      = ch_integration_plots
    integration_extensions = NFCORE_SPATIALVI.out.integration_extensions
    versions               = NFCORE_SPATIALVI.out.versions
    multiqc                = NFCORE_SPATIALVI.out.multiqc_files
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW OUTPUTS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

output {

    // Optionally saved reference and extracted input archives
    reference {
        path { _meta, dir -> dir >> 'reference/' }
    }
    untar {
        path { meta, dir -> dir >> "${meta.id}/data/untar/" }
    }

    // Pre-processing outputs
    fastqc {
        path { meta, html, zip ->
            html >> "${meta.id}/fastqc/"
            zip >> "${meta.id}/fastqc/"
        }
    }
    spaceranger {
        path { meta, dir -> dir >> "${meta.id}/spaceranger/" }
    }
    segmentation_mask {
        path { meta, mask -> mask >> "${meta.id}/segmentation/${mask.name}" }
    }
    segmentation_geojson {
        path { meta, geojson -> geojson >> "${meta.id}/segmentation/" }
    }

    // Per-sample AnnData objects and results
    adata_raw {
        path { meta, h5ad -> h5ad >> "${meta.id}/data/${h5ad.baseName}-raw.h5ad" }
    }
    adata {
        path { meta, h5ad -> h5ad >> "${meta.id}/data/" }
    }
    svg_csv {
        path { meta, csv -> csv >> "${meta.id}/data/" }
    }

    // Per-sample reports and plots
    report_html {
        path { meta, html -> html >> "${meta.id}/reports/" }
    }
    report_notebook {
        path { meta, qmd -> qmd >> "${meta.id}/reports/" }
    }
    report_params {
        path { meta, yml, qmd -> yml >> "${meta.id}/reports/${qmd.baseName}.yml" }
    }
    report_plots {
        path { meta, png -> png >> "${meta.id}/plots/${png.name}" }
    }
    report_extensions {
        path { meta, dir -> dir >> "${meta.id}/reports/" }
    }

    // Merged and integrated data
    sdata_merged {
        path 'integration/data'
    }
    adata_integrated {
        path 'integration/data'
    }
    sdata_integrated {
        path { _meta, zarr -> zarr >> 'integration/data/' }
    }

    // Integration reports and plots
    integration_html {
        path { _meta, html -> html >> 'integration/reports/' }
    }
    integration_notebook {
        path { _meta, qmd -> qmd >> 'integration/reports/' }
    }
    integration_params {
        path { _meta, yml, qmd -> yml >> "integration/reports/${qmd.baseName}.yml" }
    }
    integration_plots {
        path { _meta, png -> png >> "integration/plots/${png.name}" }
    }
    integration_extensions {
        path { _meta, dir -> dir >> 'integration/reports/' }
    }

    // Software versions and MultiQC report
    versions {
        path 'pipeline_info'
    }
    multiqc {
        path 'multiqc'
    }
}

// Function to convert a single [ meta, artifacts ] to multiple [ meta, png ] to
// be able to use `>>` in outputs declaration for report artifact channels
def to_plots(meta, files) {
    return (files instanceof List ? files : [files])
        .findAll { artifact -> artifact.name.endsWith(".png") }
        .collect { png -> [meta, png] }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
