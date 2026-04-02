#!/usr/bin/env python3
"""
Run MCscan analysis for a SINGLE genome pair.
Designed for Nextflow parallel execution.

This script is extracted from run_mcscan_protein_pairwise.py to allow
each pairwise comparison to run as an independent process.

Usage:
    python run_single_mcscan_pair.py \
        --genome1 triticum_aestivum \
        --genome2 hordeum_vulgare \
        --genomes-dir /path/to/genomes \
        --output-dir /path/to/output \
        --last-db-dir /path/to/last_databases

Outputs (all in output_dir):
    - {genome1}.{genome2}.i1.blocks
    - {genome2}.{genome1}.i1.blocks
    - {genome1}.{genome2}.last.filtered
    - {genome1}.{genome2}.lifted.anchors
"""

import argparse
import os
import sys
import shutil
import subprocess
from pathlib import Path
from dataclasses import dataclass


# ══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION
# ══════════════════════════════════════════════════════════════════════════════

@dataclass
class Config:
    """Configuration for single-pair MCscan analysis."""
    genome1: str
    genome2: str
    genomes_dir: Path
    output_dir: Path
    last_db_dir: Path
    threads: int = 4
    
    # MCscan parameters (matching main script)
    cscore: float = 0.99
    dbtype: str = "prot"
    dist: int = 20
    min_size: int = 4
    tandem_nmax: int = 10


# ══════════════════════════════════════════════════════════════════════════════
# LOGGING FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

def log_step(msg: str):
    """Print a step message."""
    print(f"  ✓ {msg}")

def log_error(msg: str):
    """Print error message to stderr."""
    print(f"  ✗ ERROR: {msg}", file=sys.stderr)

def log_warning(msg: str):
    """Print warning message."""
    print(f"  ⚠ WARNING: {msg}")


# ══════════════════════════════════════════════════════════════════════════════
# UTILITY FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

def count_lines(filepath: Path) -> int:
    """Count non-empty lines in a file."""
    return sum(1 for line in filepath.open() if line.strip())

def count_fasta_sequences(filepath: Path) -> int:
    """Count FASTA headers (sequences) in a file."""
    return sum(1 for line in filepath.open() if line.startswith(">"))

def run_command(cmd: list, cwd: Path = None) -> bool:
    """Run a shell command and return True if successful."""
    try:
        subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=True)
        return True
    except subprocess.CalledProcessError as e:
        log_error(f"Command failed: {' '.join(cmd)}")
        if e.stderr:
            print(f"    stderr: {e.stderr[:500]}", file=sys.stderr)
        return False


# ══════════════════════════════════════════════════════════════════════════════
# CORE FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

def verify_input_files(cfg: Config) -> bool:
    """Verify that all required input files exist."""
    genome_dir1 = cfg.genomes_dir / cfg.genome1
    genome_dir2 = cfg.genomes_dir / cfg.genome2
    
    required_files = [
        genome_dir1 / f"{cfg.genome1}.bed",
        genome_dir1 / f"{cfg.genome1}.pep",
        genome_dir2 / f"{cfg.genome2}.bed",
        genome_dir2 / f"{cfg.genome2}.pep",
    ]
    
    for f in required_files:
        if not f.is_file():
            log_error(f"Missing required file: {f}")
            return False
        if f.stat().st_size == 0:
            log_error(f"Empty file: {f}")
            return False
    
    return True


def build_last_database(genome_id: str, cfg: Config) -> bool:
    """
    Build LAST protein database for a genome if not already built.
    Uses file locking to prevent race conditions when multiple processes
    try to build the same database simultaneously.
    """
    import fcntl
    import time
    
    pep_file = cfg.genomes_dir / genome_id / f"{genome_id}.pep"
    db_marker = cfg.last_db_dir / f"{genome_id}.prj"
    lock_file = cfg.last_db_dir / f"{genome_id}.lock"
    
    # If database already exists, skip
    if db_marker.exists():
        log_step(f"LAST database for {genome_id} already exists, skipping")
        return True
    
    # Use file locking to prevent race conditions
    lock_file.parent.mkdir(parents=True, exist_ok=True)
    with open(lock_file, 'w') as lf:
        try:
            # Try to acquire exclusive lock (non-blocking first)
            try:
                fcntl.flock(lf, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                log_step(f"Another process is building LAST database for {genome_id}, waiting...")
                fcntl.flock(lf, fcntl.LOCK_EX)  # Blocking wait
            
            # Check again after acquiring lock (another process may have built it)
            if db_marker.exists():
                log_step(f"LAST database for {genome_id} already exists (built by another process), skipping")
                return True
            
            log_step(f"Building LAST database for {genome_id}...")
            
            # Symlink PEP file to database directory
            pep_link = cfg.last_db_dir / f"{genome_id}.pep"
            if not pep_link.exists():
                try:
                    pep_link.symlink_to(pep_file)
                except FileExistsError:
                    pass  # Another process created it
            
            # Build LAST database
            if not run_command(["lastdb", "-p", genome_id, f"{genome_id}.pep"], cwd=cfg.last_db_dir):
                log_error(f"Failed to build LAST database for {genome_id}")
                return False
            
            log_step(f"LAST database for {genome_id} built successfully")
            return True
        finally:
            fcntl.flock(lf, fcntl.LOCK_UN)


def filter_anchors(genome1: str, genome2: str, work_dir: Path) -> bool:
    """
    Filter lifted anchors to remove organelle genes.
    Creates {genome1}.{genome2}.lifted.filtered.anchors
    """
    prefix = f"{genome1}.{genome2}"
    lifted_file = work_dir / f"{prefix}.lifted.anchors"
    filtered_file = work_dir / f"{prefix}.lifted.filtered.anchors"
    bed1 = work_dir / f"{genome1}.bed"
    bed2 = work_dir / f"{genome2}.bed"
    
    if filtered_file.exists() and filtered_file.stat().st_size > 0:
        log_step("Filtered anchors already exist, skipping filtering")
        return True
    
    log_step("Filtering anchors to remove organelle genes...")
    
    # Load genes from BED files into sets
    genes1 = {line.split()[3] for line in bed1.open() if line.strip()}
    genes2 = {line.split()[3] for line in bed2.open() if line.strip()}
    
    # Filter anchors
    with lifted_file.open() as fin, filtered_file.open("w") as fout:
        for line in fin:
            if line.startswith("###") or line.startswith("#"):
                fout.write(line)
            elif line.strip():
                parts = line.split()
                if len(parts) >= 2 and parts[0] in genes1 and parts[1] in genes2:
                    fout.write(line)
    
    filtered_count = sum(1 for line in filtered_file.open() 
                        if line.strip() and not line.startswith("#"))
    log_step(f"Filtered anchors: {filtered_count} gene pairs retained")
    return True


def run_pairwise_mcscan(cfg: Config) -> bool:
    """
    Run complete MCscan analysis between two genomes.
    
    Returns True on success, False on failure.
    """
    genome1, genome2 = cfg.genome1, cfg.genome2
    print(f"\n▶ Running MCscan (PROTEIN): {genome1} vs {genome2}")
    print("─" * 55)
    
    # Source file paths
    dir1 = cfg.genomes_dir / genome1
    dir2 = cfg.genomes_dir / genome2
    bed1, bed2 = dir1 / f"{genome1}.bed", dir2 / f"{genome2}.bed"
    pep1, pep2 = dir1 / f"{genome1}.pep", dir2 / f"{genome2}.pep"
    
    # Create work directory
    work_dir = cfg.output_dir / "work"
    work_dir.mkdir(parents=True, exist_ok=True)
    
    prefix = f"{genome1}.{genome2}"
    rev_prefix = f"{genome2}.{genome1}"
    
    # Check if already completed (all output files exist in output_dir)
    final_outputs = [
        cfg.output_dir / f"{prefix}.i1.blocks",
        cfg.output_dir / f"{rev_prefix}.i1.blocks",
        cfg.output_dir / f"{prefix}.last.filtered",
        cfg.output_dir / f"{prefix}.lifted.anchors",
    ]
    if all(f.is_file() and f.stat().st_size > 0 for f in final_outputs):
        log_step("All output files already exist, skipping comparison")
        return True
    
    # Create symlinks to genome files in work directory
    for src, name in [(bed1, f"{genome1}.bed"), (bed2, f"{genome2}.bed"),
                      (pep1, f"{genome1}.pep"), (pep2, f"{genome2}.pep")]:
        link = work_dir / name
        if not link.exists():
            link.symlink_to(src)
    
    # Symlink pre-built LAST database files for genome2 (subject)
    for ext in ["bck", "des", "prj", "sds", "ssp", "suf", "tis"]:
        db_file = cfg.last_db_dir / f"{genome2}.{ext}"
        link = work_dir / f"{genome2}.{ext}"
        if db_file.exists() and not link.exists():
            link.symlink_to(db_file)
    
    # Step 1: Compute orthologs using JCVI with PROTEIN sequences
    anchors_file = work_dir / f"{prefix}.anchors"
    if not anchors_file.is_file() or anchors_file.stat().st_size == 0:
        log_step("Computing protein orthologs (LAST aligner)...")
        cmd = ["python", "-m", "jcvi.compara.catalog", "ortholog",
               genome1, genome2,
               f"--dbtype={cfg.dbtype}", f"--cscore={cfg.cscore}",
               f"--dist={cfg.dist}", f"--cpus={cfg.threads}"]
        if not run_command(cmd, cwd=work_dir):
            log_error("Ortholog computation failed")
            return False
    else:
        log_step("Anchors file exists, skipping ortholog computation")
    
    # Verify anchors file was created
    if not anchors_file.is_file() or anchors_file.stat().st_size == 0:
        log_error(f"Anchors file not generated or empty: {anchors_file}")
        return False
    
    anchor_count = sum(1 for line in anchors_file.open() if line.strip() and not line.startswith("#"))
    log_step(f"Found {anchor_count} anchor pairs")
    
    # Verify lifted.anchors exists
    lifted_file = work_dir / f"{prefix}.lifted.anchors"
    if not lifted_file.is_file() or lifted_file.stat().st_size == 0:
        log_error(f"{prefix}.lifted.anchors not found!")
        return False
    log_step(f"Lifted anchors ready: {count_lines(lifted_file)} lines")
    
    # Filter anchors
    if not filter_anchors(genome1, genome2, work_dir):
        return False
    
    # Step 2: Run MCscan (A → B direction)
    blocks_ab = work_dir / f"{prefix}.i1.blocks"
    if not blocks_ab.is_file() or blocks_ab.stat().st_size == 0:
        log_step("Identifying synteny blocks with mcscan (A → B, iter=1)...")
        cmd = ["python", "-m", "jcvi.compara.synteny", "mcscan",
               f"{genome1}.bed", f"{prefix}.lifted.filtered.anchors",
               "--iter=1", "-o", f"{prefix}.i1.blocks"]
        if not run_command(cmd, cwd=work_dir):
            log_error("MCscan (A→B) failed")
            return False
        if not blocks_ab.is_file() or blocks_ab.stat().st_size == 0:
            log_error(f"Failed to create {prefix}.i1.blocks!")
            return False
    else:
        log_step("Blocks file exists, skipping MCscan (A → B)")
    log_step(f"Generated {count_lines(blocks_ab)} lines in blocks file (A → B)")
    
    # Step 2b: Run MCscan (B → A direction)
    blocks_ba = work_dir / f"{rev_prefix}.i1.blocks"
    if not blocks_ba.is_file() or blocks_ba.stat().st_size == 0:
        log_step("Identifying synteny blocks with mcscan (B → A, iter=1)...")
        cmd = ["python", "-m", "jcvi.compara.synteny", "mcscan",
               f"{genome2}.bed", f"{prefix}.lifted.filtered.anchors",
               "--iter=1", "-o", f"{rev_prefix}.i1.blocks"]
        if not run_command(cmd, cwd=work_dir):
            log_error("MCscan (B→A) failed")
            return False
        if not blocks_ba.is_file() or blocks_ba.stat().st_size == 0:
            log_error(f"Failed to create {rev_prefix}.i1.blocks!")
            return False
    else:
        log_step("Blocks file exists, skipping MCscan (B → A)")
    log_step(f"Generated {count_lines(blocks_ba)} lines in blocks file (B → A)")
    
    # Verify all required files
    last_filtered = work_dir / f"{prefix}.last.filtered"
    filtered_anchors = work_dir / f"{prefix}.lifted.filtered.anchors"
    for req_file in [blocks_ab, blocks_ba, last_filtered, filtered_anchors]:
        if not req_file.is_file() or req_file.stat().st_size == 0:
            log_error(f"Required file missing or empty: {req_file}")
            return False
    
    # Move final outputs to output directory
    log_step("Moving output files to final location...")
    shutil.move(str(blocks_ab), cfg.output_dir / f"{prefix}.i1.blocks")
    shutil.move(str(blocks_ba), cfg.output_dir / f"{rev_prefix}.i1.blocks")
    shutil.move(str(last_filtered), cfg.output_dir / f"{prefix}.last.filtered")
    # Rename .lifted.filtered.anchors to .lifted.anchors (standardized name)
    shutil.move(str(filtered_anchors), cfg.output_dir / f"{prefix}.lifted.anchors")
    
    # Clean up work directory
    log_step("Cleaning up work directory...")
    shutil.rmtree(work_dir)
    
    log_step("Comparison complete!")
    return True


# ══════════════════════════════════════════════════════════════════════════════
# MAIN EXECUTION
# ══════════════════════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(
        description='Run MCscan analysis for a single genome pair',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Example:
    python run_single_mcscan_pair.py \\
        --genome1 triticum_aestivum \\
        --genome2 hordeum_vulgare \\
        --genomes-dir ../Genomes \\
        --output-dir ./output \\
        --last-db-dir ./last_databases
        '''
    )
    parser.add_argument('--genome1', required=True, help='First genome ID')
    parser.add_argument('--genome2', required=True, help='Second genome ID')
    parser.add_argument('--genomes-dir', required=True, type=Path,
                       help='Directory containing genome folders with .bed and .pep files')
    parser.add_argument('--output-dir', required=True, type=Path,
                       help='Output directory for results')
    parser.add_argument('--last-db-dir', required=True, type=Path,
                       help='Directory with pre-built LAST databases')
    parser.add_argument('--threads', default=4, type=int,
                       help='Number of CPU threads (default: 4)')
    
    args = parser.parse_args()
    
    # Resolve paths
    cfg = Config(
        genome1=args.genome1,
        genome2=args.genome2,
        genomes_dir=args.genomes_dir.resolve(),
        output_dir=args.output_dir.resolve(),
        last_db_dir=args.last_db_dir.resolve(),
        threads=args.threads
    )
    
    # Set thread environment variables
    for var in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"]:
        os.environ[var] = str(cfg.threads)
    
    # Create output directory
    cfg.output_dir.mkdir(parents=True, exist_ok=True)
    cfg.last_db_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"╔═══════════════════════════════════════════════════════════╗")
    print(f"║  MCscan Single Pair Analysis                              ║")
    print(f"╚═══════════════════════════════════════════════════════════╝")
    print(f"Genome 1:     {cfg.genome1}")
    print(f"Genome 2:     {cfg.genome2}")
    print(f"Genomes dir:  {cfg.genomes_dir}")
    print(f"Output dir:   {cfg.output_dir}")
    print(f"LAST DB dir:  {cfg.last_db_dir}")
    print(f"Threads:      {cfg.threads}")
    
    # Verify input files
    if not verify_input_files(cfg):
        sys.exit(1)
    
    # Build LAST databases if needed
    if not build_last_database(cfg.genome2, cfg):
        sys.exit(1)
    
    # Run the comparison
    if run_pairwise_mcscan(cfg):
        print(f"\n✓ Success! Results saved to: {cfg.output_dir}")
        sys.exit(0)
    else:
        print(f"\n✗ Failed! Check error messages above.", file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    main()
