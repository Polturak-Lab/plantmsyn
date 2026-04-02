#!/usr/bin/env nextflow
/*
 * ╔════════════════════════════════════════════════════════════════════════════╗
 * ║           Filter LAST by i1.blocks - Nextflow Pipeline                      ║
 * ╠════════════════════════════════════════════════════════════════════════════╣
 * ║                                                                             ║
 * ║  This pipeline filters .last.filtered files to keep only alignments where  ║
 * ║  both genes appear as connected pairs in the corresponding .i1.blocks      ║
 * ║  files. Each pair is processed independently for parallelization.          ║
 * ║                                                                             ║
 * ╠════════════════════════════════════════════════════════════════════════════╣
 * ║  USAGE:                                                                     ║
 * ║    # Run on existing MCscan results                                         ║
 * ║    nextflow run filter_last.nf --mcscan_results /path/to/results            ║
 * ║                                                                             ║
 * ║    # Run after mcscan_pairwise.nf pipeline                                  ║
 * ║    nextflow run filter_last.nf \\                                           ║
 * ║        --mcscan_results ../Mcscan_results/nextflow_results                  ║
 * ║                                                                             ║
 * ╚════════════════════════════════════════════════════════════════════════════╝
 */

nextflow.enable.dsl = 2

// ══════════════════════════════════════════════════════════════════════════════
// PARAMETERS
// ══════════════════════════════════════════════════════════════════════════════

params.mcscan_results = '../Mcscan_results/nextflow_results'
params.output_dir     = null  // Default: ${mcscan_results}/last_filtered_by_i1

// Pipeline scripts directory
params.scripts_dir = "${workflow.projectDir}/scripts"

// Help message
params.help = false

if (params.help) {
    log.info """
    ╔═══════════════════════════════════════════════════════════════╗
    ║  Filter LAST by i1.blocks - Nextflow Pipeline                 ║
    ╚═══════════════════════════════════════════════════════════════╝
    
    Usage:
        nextflow run filter_last.nf [options]
    
    Required:
        --mcscan_results    Directory with MCscan results (containing
                            i1_blocks/ and last_filtered/ subdirectories)
    
    Optional:
        --output_dir        Output directory (default: mcscan_results/last_filtered_by_i1)
    
    Examples:
        # Filter existing results
        nextflow run filter_last.nf \\
            --mcscan_results ../Mcscan_results/protein_pairwise
        
        # Resume after interruption
        nextflow run filter_last.nf --mcscan_results results -resume
    """.stripIndent()
    exit 0
}

// Set default output directory
def output_dir = params.output_dir ?: "${params.mcscan_results}/last_filtered_by_i1"

// Validate directories
i1_blocks_dir = file("${params.mcscan_results}/i1_blocks")
last_filtered_dir = file("${params.mcscan_results}/last_filtered")

if (!i1_blocks_dir.exists()) {
    error "i1_blocks directory not found: ${i1_blocks_dir}"
}
if (!last_filtered_dir.exists()) {
    error "last_filtered directory not found: ${last_filtered_dir}"
}

// Log pipeline info
log.info """
╔═══════════════════════════════════════════════════════════════╗
║  Filter LAST by i1.blocks - Nextflow Pipeline                 ║
╚═══════════════════════════════════════════════════════════════╝

MCscan results:  ${params.mcscan_results}
i1_blocks dir:   ${i1_blocks_dir}
last_filtered:   ${last_filtered_dir}
Output dir:      ${output_dir}
Scripts dir:     ${params.scripts_dir}

"""

// ══════════════════════════════════════════════════════════════════════════════
// PROCESSES
// ══════════════════════════════════════════════════════════════════════════════

/*
 * Filter a single .last.filtered file by its i1.blocks.
 * Each pair is processed independently for parallelization.
 */
process FILTER_PAIR {
    tag "${last_file.baseName}"
    
    // Retry on failure
    errorStrategy { task.attempt <= 3 ? 'retry' : 'finish' }
    maxRetries 3
    
    // Resource allocation (filtering is fast)
    cpus 2
    memory '4 GB'
    time '30m'
    
    input:
    path last_file
    path i1_blocks_dir
    path scripts_dir
    
    output:
    path "*.filtered_by_i1.tsv"
    
    script:
    """
    python ${scripts_dir}/filter_single_pair.py \
        --last-file ${last_file} \
        --i1-blocks-dir ${i1_blocks_dir} \
        --output-dir .
    """
}

/*
 * Collect all filtered files and generate summary.
 */
process COLLECT_RESULTS {
    publishDir output_dir, mode: 'copy'
    
    input:
    path filtered_files
    
    output:
    path filtered_files  // Pass through input files to output
    path "filter_summary.txt"
    
    script:
    """
    # Generate summary
    echo "Filter LAST by i1.blocks - Summary" > filter_summary.txt
    echo "===================================" >> filter_summary.txt
    echo "" >> filter_summary.txt
    echo "Run date: \$(date)" >> filter_summary.txt
    echo "Filtered files: \$(ls -1 *.filtered_by_i1.tsv 2>/dev/null | wc -l)" >> filter_summary.txt
    echo "" >> filter_summary.txt
    echo "File sizes:" >> filter_summary.txt
    ls -lh *.filtered_by_i1.tsv 2>/dev/null | awk '{print "  " \$9 ": " \$5}' >> filter_summary.txt
    """
}

// ══════════════════════════════════════════════════════════════════════════════
// WORKFLOW
// ══════════════════════════════════════════════════════════════════════════════

workflow {
    // Find all .last.filtered files
    last_files_ch = Channel.fromPath("${last_filtered_dir}/*.last.filtered")
    
    // Paths
    i1_dir = file(i1_blocks_dir)
    scripts_dir = file(params.scripts_dir)
    
    // Filter each file (parallel)
    FILTER_PAIR(last_files_ch, i1_dir, scripts_dir)
    
    // Collect results
    COLLECT_RESULTS(FILTER_PAIR.out.collect())
}

// ══════════════════════════════════════════════════════════════════════════════
// COMPLETION HANDLERS
// ══════════════════════════════════════════════════════════════════════════════

workflow.onComplete {
    log.info """
    ╔═══════════════════════════════════════════════════════════════╗
    ║  Pipeline Complete                                            ║
    ╚═══════════════════════════════════════════════════════════════╝
    
    Status:     ${workflow.success ? 'SUCCESS' : 'FAILED'}
    Duration:   ${workflow.duration}
    Output:     ${output_dir}
    
    ${workflow.success ? 'All files filtered successfully!' : 'Some filtering failed. Use -resume to retry.'}
    """.stripIndent()
}

workflow.onError {
    log.error """
    Pipeline execution stopped with error: ${workflow.errorMessage}
    
    To retry failed processes, run:
        nextflow run filter_last.nf -resume
    """.stripIndent()
}
