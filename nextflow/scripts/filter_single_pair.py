#!/usr/bin/env python3
"""
Filter LAST alignments by i1.blocks connections for a SINGLE genome pair.
Designed for Nextflow parallel execution.

This script is extracted from filter_last_by_i1_blocks.py to allow
each pair to be filtered independently.

Usage:
    python filter_single_pair.py \
        --last-file genome1.genome2.last.filtered \
        --i1-blocks-dir /path/to/i1_blocks \
        --output-dir /path/to/output

Output:
    - {genome1}.{genome2}.filtered_by_i1.tsv
"""

import argparse
import sys
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    print("ERROR: pandas is required. Install with: pip install pandas", file=sys.stderr)
    sys.exit(1)


# ══════════════════════════════════════════════════════════════════════════════
# LOGGING FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

def log_step(msg: str):
    """Print a step message."""
    print(f"  ✓ {msg}")

def log_error(msg: str):
    """Print error message to stderr."""
    print(f"  ✗ ERROR: {msg}", file=sys.stderr)


# ══════════════════════════════════════════════════════════════════════════════
# CORE FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

def load_blocks_file(filepath: Path, skip_dots: bool = True) -> pd.DataFrame:
    """
    Load a blocks file (gene1 <tab> gene2).
    
    Args:
        filepath: Path to .i1.blocks file
        skip_dots: If True, skip lines where gene2 is "."
    
    Returns:
        DataFrame with columns ['gene1', 'gene2']
    """
    genes1, genes2 = [], []
    with filepath.open() as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                g1, g2 = parts[0], parts[1]
                if skip_dots and g2 == ".":
                    continue
                genes1.append(g1)
                genes2.append(g2)
    
    return pd.DataFrame({"gene1": genes1, "gene2": genes2})


def extract_valid_pairs_df(i1_file: Path, reverse: bool = False) -> pd.DataFrame:
    """
    Extract valid gene pairs from an i1.blocks file as a DataFrame.
    
    Args:
        i1_file: Path to .i1.blocks file
        reverse: If True, swap columns (for reverse direction file)
    
    Returns:
        DataFrame with columns ['query', 'subject'] for merge
    """
    df = load_blocks_file(i1_file, skip_dots=True)
    
    if reverse:
        # Swap columns for reverse direction
        df = df.rename(columns={'gene1': 'subject', 'gene2': 'query'})
    else:
        df = df.rename(columns={'gene1': 'query', 'gene2': 'subject'})
    
    return df[['query', 'subject']]


def filter_last_by_pairs(last_file: Path, valid_pairs_df: pd.DataFrame) -> list[str]:
    """
    Filter LAST alignments using pandas merge to keep only valid pairs.
    Preserves original line format without numeric conversion.
    
    Args:
        last_file: Path to .last.filtered file
        valid_pairs_df: DataFrame with columns ['query', 'subject']
    
    Returns:
        List of filtered lines in original format
    """
    # Read lines and extract keys for filtering
    lines = []
    keys = []
    with open(last_file) as f:
        for line in f:
            cols = line.rstrip('\n').split('\t')
            if len(cols) >= 2:
                lines.append(line)
                keys.append((cols[0], cols[1]))
    
    if not lines:
        return []
    
    # Create DataFrame with just the keys and line indices
    last_df = pd.DataFrame(keys, columns=['query', 'subject'])
    last_df['_line_idx'] = range(len(lines))
    
    # Inner merge to find matching indices
    matched = last_df.merge(valid_pairs_df, on=['query', 'subject'], how='inner')
    
    # Return original lines for matched indices
    return [lines[i] for i in matched['_line_idx']]


def process_single_pair(last_file: Path, i1_blocks_dir: Path, output_dir: Path) -> bool:
    """
    Filter a single .last.filtered file by its corresponding i1.blocks files.
    
    Args:
        last_file: Path to .last.filtered file
        i1_blocks_dir: Directory containing .i1.blocks files
        output_dir: Directory for output files
    
    Returns:
        True on success, False on failure
    """
    # Extract genome pair from filename: genome1.genome2.last.filtered
    basename = last_file.name.removesuffix('.last.filtered')
    parts = basename.split('.')
    if len(parts) < 2:
        log_error(f"Cannot parse genome names from: {last_file.name}")
        return False
    
    genome1, genome2 = parts[0], parts[1]
    print(f"\n▶ Filtering: {genome1} vs {genome2}")
    print("─" * 55)
    
    # Locate corresponding i1.blocks files
    i1_forward = i1_blocks_dir / f"{genome1}.{genome2}.i1.blocks"
    i1_reverse = i1_blocks_dir / f"{genome2}.{genome1}.i1.blocks"
    
    # Check if both i1.blocks files exist
    if not i1_forward.is_file():
        log_error(f"Forward i1.blocks not found: {i1_forward}")
        return False
    if not i1_reverse.is_file():
        log_error(f"Reverse i1.blocks not found: {i1_reverse}")
        return False
    
    # Extract valid gene pairs from both directions
    log_step("Extracting valid pairs from i1.blocks files...")
    valid_forward = extract_valid_pairs_df(i1_forward, reverse=False)
    valid_reverse = extract_valid_pairs_df(i1_reverse, reverse=True)
    valid_pairs_df = pd.concat([valid_forward, valid_reverse]).drop_duplicates()
    
    log_step(f"Found {len(valid_pairs_df)} unique valid gene pairs")
    
    # Filter the last.filtered file
    log_step("Filtering LAST alignments...")
    filtered_lines = filter_last_by_pairs(last_file, valid_pairs_df)
    
    # Write output
    output_file = output_dir / f"{basename}.filtered_by_i1.tsv"
    with open(output_file, 'w') as f:
        f.writelines(filtered_lines)
    
    # Report statistics
    original_count = sum(1 for _ in open(last_file))
    filtered_count = len(filtered_lines)
    retention = (filtered_count / original_count * 100) if original_count > 0 else 0
    
    log_step(f"Original: {original_count}, Filtered: {filtered_count}, Retention: {retention:.2f}%")
    log_step(f"Output: {output_file}")
    
    return True


# ══════════════════════════════════════════════════════════════════════════════
# MAIN EXECUTION
# ══════════════════════════════════════════════════════════════════════════════

def main():
    parser = argparse.ArgumentParser(
        description='Filter LAST alignments by i1.blocks for a single genome pair',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Example:
    python filter_single_pair.py \\
        --last-file genome1.genome2.last.filtered \\
        --i1-blocks-dir ./i1_blocks \\
        --output-dir ./last_filtered_by_i1
        '''
    )
    parser.add_argument('--last-file', required=True, type=Path,
                       help='Path to .last.filtered file')
    parser.add_argument('--i1-blocks-dir', required=True, type=Path,
                       help='Directory containing .i1.blocks files')
    parser.add_argument('--output-dir', required=True, type=Path,
                       help='Output directory for filtered results')
    
    args = parser.parse_args()
    
    # Resolve paths
    last_file = args.last_file.resolve()
    i1_blocks_dir = args.i1_blocks_dir.resolve()
    output_dir = args.output_dir.resolve()
    
    # Validate inputs
    if not last_file.is_file():
        log_error(f"LAST file not found: {last_file}")
        sys.exit(1)
    if not i1_blocks_dir.is_dir():
        log_error(f"i1_blocks directory not found: {i1_blocks_dir}")
        sys.exit(1)
    
    # Create output directory
    output_dir.mkdir(parents=True, exist_ok=True)
    
    print(f"╔═══════════════════════════════════════════════════════════╗")
    print(f"║  Filter LAST by i1.blocks - Single Pair                   ║")
    print(f"╚═══════════════════════════════════════════════════════════╝")
    print(f"LAST file:     {last_file}")
    print(f"i1_blocks dir: {i1_blocks_dir}")
    print(f"Output dir:    {output_dir}")
    
    # Process the file
    if process_single_pair(last_file, i1_blocks_dir, output_dir):
        print(f"\n✓ Success!")
        sys.exit(0)
    else:
        print(f"\n✗ Failed! Check error messages above.", file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    main()
