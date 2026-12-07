#!/usr/bin/env python3
"""
Variant annotation for the gene-based tests, from the AoU Variant Annotation Table (VAT; dsub job, notebook 06).
Keeps canonical transcripts and variants with gnomAD and AoU maximum allele frequency < 2%, and assigns one label per
variant-gene pair (see assign_consequence). Inputs and outputs are given as environment variables.
"""

import pandas as pd
import gzip
import os
import sys
import logging

# Environment variables for file paths
INPUT_FILE = os.getenv('INPUT_FILE', 'input.tsv.gz')
OUTPUT_FILE = os.getenv('OUTPUT_FILE', 'output.tsv.gz')
COUNT_OUTPUT_FILE = os.getenv('COUNT_OUTPUT_FILE', 'count_output.tsv')
VARIANT_LIST_OUTPUT_FILE = os.getenv('VARIANT_LIST_OUTPUT_FILE', 'variant_list.tsv.gz')

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')


# Masks are built from one label per (variant, gene). Order of precedence:
#   1. pLoF consequence  -> its own label (never relabelled by SpliceAI/REVEL)
#   2. any SpliceAI > 0.5 -> splice_ai_<type>_score_mtt (acceptor/donor gain/loss)
#   3. missense with REVEL > 0.5 -> revel_mtt
#   4. otherwise the most severe of the other consequences below
LOF = ['stop_gained', 'frameshift_variant', 'splice_acceptor_variant', 'splice_donor_variant',
       'start_lost', 'stop_lost']                                   # most severe first
OTHER = ['missense_variant', 'inframe_deletion', 'inframe_insertion', 'synonymous_variant']
SPLICE_AI = ['splice_ai_acceptor_gain_score', 'splice_ai_acceptor_loss_score',
             'splice_ai_donor_gain_score', 'splice_ai_donor_loss_score']


def parse_consequences(value):
    """VAT consequence -> list of terms; accepts 'a,b', '["a","b"]' or 'a&b'."""
    if not isinstance(value, str):
        return []
    v = value.strip().strip('[]')
    for sep in ['&', ';', '|']:
        v = v.replace(sep, ',')
    return [x.strip().strip('"').strip("'").lower() for x in v.split(',') if x.strip()]


def score(row, label):
    try:
        return float(row.get(label))
    except (ValueError, TypeError):
        return float('nan')  # missing score: comparisons below are False


def get_rare_variants(maf, threshold=0.02):
    try:
        val = float(maf)
        return val < threshold
    except Exception:
        # missing frequency: kept
        return True


def assign_consequence(row, threshold=0.5):
    csq = parse_consequences(row.get('consequence'))
    for c in LOF:
        if c in csq:
            return c
    for label in SPLICE_AI:
        if score(row, label) > threshold:
            return label + '_mtt'
    if 'missense_variant' in csq and score(row, 'revel') > threshold:
        return 'revel_mtt'
    for c in OTHER:
        if c in csq:
            return c
    return None


def read_and_write_tsv_in_chunks(input_path, 
                                 output_path, 
                                 count_output_path, 
                                 variant_list_output,
                                 columns, 
                                 chunk_size=200_000):
    """
    Reads a gzipped TSV file in chunks, selects specified columns, 
    writes each chunk to a gzipped TSV file, and aggregates counts.
    """
    counts = {}  # Dictionary to store aggregated counts
    out_started = False  # the annotation file gets its header with the first non-empty chunk
    
    for i, chunk in enumerate(pd.read_csv(input_path, 
                                          sep='\t', 
                                          usecols=columns, 
                                          dtype=str, 
                                          chunksize=chunk_size)): 
        
        # Write the header for the first chunk, append for others
        write_mode = 'w' if i == 0 else 'a'
        header = True if i == 0 else False
        
        logging.info(f"Reading chunk number {i}...")
        
        ###################################################
        ########## Filtering section      #################
        ###################################################

        # Get only Canonical transcripts and skip the others
        chunk = chunk[chunk['is_canonical_transcript'] == 'true']

        # Filter common variants. Keep only rare variants
        chunk['gnomad_max_af'] = chunk['gnomad_max_af'].apply(get_rare_variants)
        chunk['gvs_max_af'] = chunk['gvs_max_af'].apply(get_rare_variants)

        # keep variants with frequency < 2% in gnomAD and in AoU
        chunk = chunk[chunk['gnomad_max_af'] & chunk['gvs_max_af']]
        
        chunk = chunk.copy()
        

        # VID as in the PLINK .bim (chr:pos:ref:alt)
        chunk['vid'] = chunk['vid'].str.replace("-", ":")
        
        vid_df = chunk[['vid']]
        
        vid_df.to_csv(variant_list_output, 
                         sep='\t', 
                         index=False, 
                         mode=write_mode, 
                         header=header, 
                         compression='gzip')
        
        # One label per (variant, gene): see assign_consequence above
        consequence_df = chunk.copy()
        consequence_df['consequence'] = consequence_df.apply(assign_consequence, axis=1)

        # Drop variants that fall in no mask category
        consequence_df = consequence_df.dropna(subset=['consequence'])

        # Remove extra columns
        final_df = consequence_df[['vid', 'gene_id', 'consequence']].drop_duplicates(subset=['vid', 'gene_id'])
                

        ###################################################
        ########## Filtering section ends #################
        ###################################################
        
        if not final_df.empty:
            final_df.to_csv(output_path, 
                         sep='\t', 
                         index=False, 
                         mode='a' if out_started else 'w', 
                         header=not out_started, 
                         compression='gzip')
            out_started = True

            # Count values in the 'consequence' column
            chunk_counts = final_df['consequence'].value_counts()
            for value, count in chunk_counts.items():
                counts[value] = counts.get(value, 0) + count
    
    # Convert counts dictionary to a DataFrame
    logging.info(f"Converting counts to DataFrame...")
    counts_df = pd.DataFrame(list(counts.items()), columns=['consequence', 'count'])

    # Write counts to the output file
    logging.info(f"Writing aggregated counts to {count_output_path}...")
    counts_df.to_csv(count_output_path, sep='\t', index=False)

# Run the function
read_and_write_tsv_in_chunks(
    input_path=INPUT_FILE,
    output_path=OUTPUT_FILE,
    count_output_path=COUNT_OUTPUT_FILE,
    variant_list_output=VARIANT_LIST_OUTPUT_FILE,
    columns=['vid', 'gene_id', 'consequence', 
            'is_canonical_transcript', 
            'gnomad_max_af', 'gvs_max_af',
            'revel',
            'splice_ai_acceptor_gain_score',
            'splice_ai_acceptor_loss_score',
            'splice_ai_donor_gain_score',
            'splice_ai_donor_loss_score']
)
