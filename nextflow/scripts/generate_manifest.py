#!/usr/bin/env python3
"""
Generate genome pairs manifest for Nextflow pipeline.

This script generates a CSV file containing all pairwise combinations
of genomes for the MCscan Nextflow pipeline.

Usage:
    # Generate pairs for all genomes in a directory
    python generate_manifest.py --genomes-dir ../Genomes --output pairs.csv
    
    # Generate pairs for specific genomes
    python generate_manifest.py --genomes genome1,genome2,genome3 --output pairs.csv
    
    # Generate pairs from a text file (one genome per line)
    python generate_manifest.py --genomes-file genomes.txt --output pairs.csv
"""

import argparse
import csv
import sys
from itertools import combinations
from pathlib import Path


def get_genomes_from_directory(genomes_dir: Path) -> list[str]:
    """
    Discover genomes from a directory structure.
    A genome is a subdirectory containing both .bed and .pep files.
    
    Args:
        genomes_dir: Directory containing genome subdirectories
    
    Returns:
        List of genome IDs (subdirectory names)
    """
    genomes = []
    for subdir in sorted(genomes_dir.iterdir()):
        if not subdir.is_dir():
            continue
        genome_id = subdir.name
        bed_file = subdir / f"{genome_id}.bed"
        pep_file = subdir / f"{genome_id}.pep"
        
        if bed_file.is_file() and pep_file.is_file():
            genomes.append(genome_id)
    
    return genomes


def get_genomes_from_file(genomes_file: Path) -> list[str]:
    """
    Read genome list from a text file (one genome per line).
    
    Args:
        genomes_file: Path to file with genome IDs
    
    Returns:
        List of genome IDs
    """
    genomes = []
    with genomes_file.open() as f:
        for line in f:
            genome_id = line.strip()
            if genome_id and not genome_id.startswith("#"):
                genomes.append(genome_id)
    return genomes


def main():
    parser = argparse.ArgumentParser(
        description='Generate genome pairs manifest for Nextflow pipeline',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog='''
Examples:
    # Generate pairs for all genomes in Genomes directory
    python generate_manifest.py --genomes-dir ../Genomes --output pairs.csv
    
    # Generate pairs for specific genomes
    python generate_manifest.py --genomes wheat,barley,rice --output pairs.csv
    
    # Generate from a text file
    python generate_manifest.py --genomes-file my_genomes.txt --output pairs.csv
        '''
    )
    
    source_group = parser.add_mutually_exclusive_group(required=True)
    source_group.add_argument('--genomes-dir', type=Path,
                             help='Directory containing genome subdirectories')
    source_group.add_argument('--genomes', type=str,
                             help='Comma-separated list of genome IDs')
    source_group.add_argument('--genomes-file', type=Path,
                             help='File with genome IDs (one per line)')
    
    parser.add_argument('--output', '-o', type=Path, default=Path('genome_pairs.csv'),
                       help='Output CSV file (default: genome_pairs.csv)')
    parser.add_argument('--skip-existing', type=Path, default=None,
                       help='Skip pairs that already have results in this directory')
    parser.add_argument('--validate', action='store_true',
                       help='Validate that all genomes have required .bed and .pep files')
    
    args = parser.parse_args()
    
    # Get genome list
    if args.genomes_dir:
        if not args.genomes_dir.is_dir():
            print(f"ERROR: Directory not found: {args.genomes_dir}", file=sys.stderr)
            sys.exit(1)
        genomes = get_genomes_from_directory(args.genomes_dir)
        print(f"Discovered {len(genomes)} genomes in {args.genomes_dir}")
    elif args.genomes:
        genomes = [g.strip() for g in args.genomes.split(',')]
        print(f"Using {len(genomes)} specified genomes")
    else:
        if not args.genomes_file.is_file():
            print(f"ERROR: File not found: {args.genomes_file}", file=sys.stderr)
            sys.exit(1)
        genomes = get_genomes_from_file(args.genomes_file)
        print(f"Read {len(genomes)} genomes from {args.genomes_file}")
    
    if len(genomes) < 2:
        print("ERROR: Need at least 2 genomes to generate pairs", file=sys.stderr)
        sys.exit(1)
    
    # Validate genomes if requested and genomes-dir is available
    if args.validate and args.genomes_dir:
        valid_genomes = []
        for genome_id in genomes:
            genome_dir = args.genomes_dir / genome_id
            bed_file = genome_dir / f"{genome_id}.bed"
            pep_file = genome_dir / f"{genome_id}.pep"
            
            if not genome_dir.is_dir():
                print(f"  WARNING: Directory not found: {genome_dir}")
                continue
            if not bed_file.is_file():
                print(f"  WARNING: .bed file not found for {genome_id}")
                continue
            if not pep_file.is_file():
                print(f"  WARNING: .pep file not found for {genome_id}")
                continue
            valid_genomes.append(genome_id)
        
        if len(valid_genomes) < len(genomes):
            print(f"\nValidation: {len(valid_genomes)}/{len(genomes)} genomes are valid")
            genomes = valid_genomes
    
    # Generate all pairs
    pairs = list(combinations(genomes, 2))
    print(f"Generated {len(pairs)} pairs from {len(genomes)} genomes")
    
    # Skip existing pairs if requested
    skipped = 0
    if args.skip_existing and args.skip_existing.is_dir():
        filtered_pairs = []
        for g1, g2 in pairs:
            # Check if i1.blocks files exist
            blocks_ab = args.skip_existing / f"{g1}.{g2}.i1.blocks"
            blocks_ba = args.skip_existing / f"{g2}.{g1}.i1.blocks"
            if blocks_ab.is_file() and blocks_ba.is_file():
                skipped += 1
            else:
                filtered_pairs.append((g1, g2))
        pairs = filtered_pairs
        print(f"Skipped {skipped} pairs with existing results")
        print(f"Remaining pairs to process: {len(pairs)}")
    
    # Write manifest
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('w', newline='') as f:
        writer = csv.writer(f)
        for g1, g2 in pairs:
            writer.writerow([g1, g2])
    
    print(f"\nManifest written to: {args.output}")
    print(f"Total pairs: {len(pairs)}")
    
    # Summary statistics
    if len(genomes) > 10:
        print(f"\nGenomes included (showing first 10):")
        for g in genomes[:10]:
            print(f"  - {g}")
        print(f"  ... and {len(genomes) - 10} more")
    else:
        print(f"\nGenomes included:")
        for g in genomes:
            print(f"  - {g}")


if __name__ == '__main__':
    main()
