#!/usr/bin/env nextflow
/*
 * ╔════════════════════════════════════════════════════════════════════════════╗
 * ║           MCscan Pairwise Analysis - Nextflow Pipeline                      ║
 * ╠════════════════════════════════════════════════════════════════════════════╣
 * ║                                                                             ║
 * ║  This pipeline runs protein-based MCscan synteny analysis for all pairwise ║
 * ║  combinations of genomes. Each comparison runs as an independent process,  ║
 * ║  enabling:                                                                  ║
 * ║    - Fault tolerance: failed comparisons can be re-run individually        ║
 * ║    - Parallelization: run many comparisons simultaneously                  ║
 * ║    - Resume: skip completed comparisons on restart                         ║
 * ║                                                                             ║
 * ╠════════════════════════════════════════════════════════════════════════════╣
 * ║  USAGE:                                                                     ║
 * ║    # Local execution (default)                                              ║
 * ║    nextflow run mcscan_pairwise.nf --manifest pairs.csv                     ║
 * ║                                                                             ║
 * ║    # Resume after interruption                                              ║
 * ║    nextflow run mcscan_pairwise.nf --manifest pairs.csv -resume             ║
 * ║                                                                             ║
 * ║    # AWS Batch execution (future)                                           ║
 * ║    nextflow run mcscan_pairwise.nf --manifest pairs.csv -profile aws        ║
 * ║                                                                             ║
 * ╠════════════════════════════════════════════════════════════════════════════╣
 * ║  INPUTS:                                                                    ║
 * ║    --manifest      CSV file with genome pairs (genome1,genome2 per line)   ║
 * ║    --genomes_dir   Directory containing genome folders with .bed/.pep      ║
 * ║    --output_dir    Output directory for results                            ║
 * ║                                                                             ║
 * ╚════════════════════════════════════════════════════════════════════════════╝
 */

nextflow.enable.dsl = 2

// ══════════════════════════════════════════════════════════════════════════════
// PARAMETERS
// ══════════════════════════════════════════════════════════════════════════════

// Input parameters
params.manifest     = 'genome_pairs.csv'
params.genomes_dir  = '../Genomes'
params.output_dir   = '../Mcscan_results/nextflow_results'
params.threads      = 16

// Pipeline scripts directory (relative to this file)
params.scripts_dir  = "${workflow.projectDir}/scripts"

// Help message
params.help = false

if (params.help) {
    log.info """
    ╔═══════════════════════════════════════════════════════════════╗
    ║  MCscan Pairwise Nextflow Pipeline                            ║
    ╚═══════════════════════════════════════════════════════════════╝
    
    Usage:
        nextflow run mcscan_pairwise.nf [options]
    
    Required:
        --manifest      CSV file with genome pairs (genome1,genome2)
    
    Optional:
        --genomes_dir   Directory containing genome folders (default: ../Genomes)
        --output_dir    Output directory (default: ../Mcscan_results/nextflow_results)
        --threads       Threads per comparison (default: 4)
    
    Examples:
        # Run with default settings
        nextflow run mcscan_pairwise.nf --manifest pairs.csv
        
        # Custom directories
        nextflow run mcscan_pairwise.nf \\
            --manifest pairs.csv \\
            --genomes_dir /data/genomes \\
            --output_dir /data/results
        
        # Resume after interruption
        nextflow run mcscan_pairwise.nf --manifest pairs.csv -resume
    """.stripIndent()
    exit 0
}

// Validate manifest file exists
manifest_file = file(params.manifest)
if (!manifest_file.exists()) {
    error "Manifest file not found: ${params.manifest}"
}

// Log pipeline info
log.info """
╔═══════════════════════════════════════════════════════════════╗
║  MCscan Pairwise Nextflow Pipeline                            ║
╚═══════════════════════════════════════════════════════════════╝

Manifest:      ${params.manifest}
Genomes dir:   ${params.genomes_dir}
Output dir:    ${params.output_dir}
Threads:       ${params.threads}
Scripts dir:   ${params.scripts_dir}

"""

// ══════════════════════════════════════════════════════════════════════════════
// PROCESSES
// ══════════════════════════════════════════════════════════════════════════════

/*
 * Run MCscan analysis for a single genome pair.
 * This is the main computation unit - each pair runs independently.
 * The helper script handles LAST database building internally.
 */
process MCSCAN_PAIR {
    tag "${genome1} vs ${genome2}"
    
    // Publish results immediately per pair (enables progress visibility)
    publishDir "${params.output_dir}/i1_blocks", pattern: "*.i1.blocks", mode: 'copy'
    publishDir "${params.output_dir}/last_filtered", pattern: "*.last.filtered", mode: 'copy'
    publishDir "${params.output_dir}/lifted_anchors", pattern: "*.lifted.anchors", mode: 'copy'
    
    // Retry on failure (spot instance termination, etc.)
    errorStrategy { task.attempt <= 3 ? 'retry' : 'finish' }
    maxRetries 3
    
    // Resource allocation
    cpus params.threads
    memory '16 GB'
    time '1h'
    
    input:
    tuple val(genome1), val(genome2)
    val genomes_dir
    val last_db_dir
    val scripts_dir
    
    output:
    path "*.i1.blocks", emit: blocks
    path "*.last.filtered", emit: last_filtered
    path "*.lifted.anchors", emit: anchors
    val "${genome1}.${genome2}", emit: pair_id
    
    script:
    """
    python "${scripts_dir}/run_single_mcscan_pair.py" \
        --genome1 ${genome1} \
        --genome2 ${genome2} \
        --genomes-dir "${genomes_dir}" \
        --output-dir . \
        --last-db-dir "${last_db_dir}" \
        --threads ${task.cpus}
    """
}

/*
 * Collect and organize all results.
 */
process COLLECT_RESULTS {
    publishDir params.output_dir, mode: 'copy'
    
    input:
    path blocks_files
    path last_filtered_files
    path anchors_files
    
    output:
    path "i1_blocks/*", emit: i1_blocks
    path "last_filtered/*", emit: last_filtered
    path "lifted_anchors/*", emit: lifted_anchors
    path "summary.txt", emit: summary
    
    script:
    """
    mkdir -p i1_blocks last_filtered lifted_anchors
    
    # Move files to organized directories
    mv *.i1.blocks i1_blocks/ 2>/dev/null || true
    mv *.last.filtered last_filtered/ 2>/dev/null || true
    mv *.lifted.anchors lifted_anchors/ 2>/dev/null || true
    
    # Generate summary
    echo "MCscan Nextflow Pipeline Results" > summary.txt
    echo "================================" >> summary.txt
    echo "" >> summary.txt
    echo "Run date: \$(date)" >> summary.txt
    echo "i1.blocks files: \$(ls -1 i1_blocks/*.i1.blocks 2>/dev/null | wc -l)" >> summary.txt
    echo "last.filtered files: \$(ls -1 last_filtered/*.last.filtered 2>/dev/null | wc -l)" >> summary.txt
    echo "lifted.anchors files: \$(ls -1 lifted_anchors/*.lifted.anchors 2>/dev/null | wc -l)" >> summary.txt
    """
}

// ══════════════════════════════════════════════════════════════════════════════
// WORKFLOW
// ══════════════════════════════════════════════════════════════════════════════

workflow {
    // Read genome pairs from manifest CSV
    pairs_ch = Channel
        .fromPath(params.manifest)
        .splitCsv(header: false)
        .map { row -> tuple(row[0].trim(), row[1].trim()) }
    
    // Paths
    genomes_dir = file(params.genomes_dir)
    last_db_dir = file("${params.output_dir}/last_databases")
    scripts_dir = file(params.scripts_dir)
    
    // Ensure directories exist
    last_db_dir.mkdirs()
    
    // Run MCscan for each pair (parallel)
    // The helper script handles LAST database building internally
    MCSCAN_PAIR(
        pairs_ch,
        genomes_dir,
        last_db_dir,
        scripts_dir
    )
    
    // NOTE: COLLECT_RESULTS commented out - results now publish progressively per pair
    // Run manually after all pairs complete if you need a summary:
    //   nextflow run mcscan_pairwise.nf -entry COLLECT_ONLY --output_dir <path>
    //
    // COLLECT_RESULTS(
    //     MCSCAN_PAIR.out.blocks.collect(),
    //     MCSCAN_PAIR.out.last_filtered.collect(),
    //     MCSCAN_PAIR.out.anchors.collect()
    // )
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
    Output:     ${params.output_dir}
    
    ${workflow.success ? 'All comparisons completed successfully!' : 'Some comparisons failed. Use -resume to retry.'}
    """.stripIndent()
}

workflow.onError {
    log.error """
    Pipeline execution stopped with error: ${workflow.errorMessage}
    
    To retry failed processes, run:
        nextflow run mcscan_pairwise.nf -resume
    """.stripIndent()
}
