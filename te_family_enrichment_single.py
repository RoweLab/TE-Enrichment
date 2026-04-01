import sys
import subprocess
import pandas as pd
import numpy as np
from scipy import stats
import tempfile
import os

def run_bedtools_intersect(bed1, bed2):
    intersect_cmd = f"bedtools intersect -a {bed1} -b {bed2} -wa"
    result = subprocess.run(intersect_cmd, shell=True, capture_output=True, text=True)
    return result.stdout

def parse_bedtools_output(output):
    lines = output.strip().split("\n")
    if not lines or lines == [""]:
        return pd.DataFrame()

    data = [line.split() for line in lines]

    if len(data[0]) >= 7:
        df = pd.DataFrame(data, columns=["chr", "start", "end", "strand", "dot", "TE_subfamily", "TE_family"] + [f"col_{i}" for i in range(8, len(data[0]) + 1)])
    else:
        df = pd.DataFrame(data)

    return df

def count_family_occurrences(df, family):
    if 'TE_family' not in df.columns:
        return 0
    return df[df['TE_family'].str.contains(family, case=False, na=False)].shape[0]

def prepare_gene_bed(gene_bed):
    with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.bed') as temp_file:
        with open(gene_bed, 'r') as f:
            for line in f:
                fields = line.strip().split('\t')
                if len(fields) >= 4:
                    temp_file.write('\t'.join(fields[:4]) + '\n')
    return temp_file.name

def perform_permutations(bed1, gene_bed, num_permutations, family, num_bed2_lines):
    perm_results = []

    simplified_gene_bed = prepare_gene_bed(gene_bed)

    for i in range(num_permutations):
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.bed') as temp_shuffled:
            subprocess.run(f"shuf -n {num_bed2_lines} {simplified_gene_bed} > {temp_shuffled.name}", shell=True)
            random_overlap = run_bedtools_intersect(bed1, temp_shuffled.name)
        os.unlink(temp_shuffled.name)

        random_df = parse_bedtools_output(random_overlap)

        if not random_df.empty:
            count = count_family_occurrences(random_df, family)
            perm_results.append(count)

        if (i+1) % 100 == 0:
            print(f"Completed {i+1} permutations. Current count: {count}")

    os.unlink(simplified_gene_bed)
    return perm_results

def calculate_enrichment(family, actual_count, perm_results, num_permutations):
    mean_perm = np.mean(perm_results)
    std_perm = np.std(perm_results)
    p_value = (np.sum(np.array(perm_results) >= actual_count) + 1) / (num_permutations + 1)
    enrichment = actual_count / mean_perm if mean_perm > 0 else np.inf

    return pd.DataFrame([{
        "Family": family,
        "Actual_Count": actual_count,
        "Mean_Perm_Count": mean_perm,
        "SD_Perm_Count": std_perm,
        "Enrichment": enrichment,
        "P_Value": p_value
    }])

def main(bed1, bed2, gene_bed, family, num_permutations):
    print(f"Starting TE family enrichment analysis for {family} with {num_permutations} permutations")
    print(f"Input files: TE bed: {bed1}, Gene bed: {bed2}, All genes: {gene_bed}")

    actual_overlap = run_bedtools_intersect(bed1, bed2)
    actual_df = parse_bedtools_output(actual_overlap)

    if actual_df.empty:
        print("Error: No overlap found between input files")
        sys.exit(1)

    actual_count = count_family_occurrences(actual_df, family)
    print(f"Actual count for {family}: {actual_count}")

    num_bed2_lines = sum(1 for line in open(bed2))

    print(f"Performing {num_permutations} permutations...")
    perm_results = perform_permutations(bed1, gene_bed, num_permutations, family, num_bed2_lines)

    pd.DataFrame({family: perm_results}).to_csv(f"{family}_permutation_results.tsv", sep="\t", index=False)
    print(f"Permutation results saved to {family}_permutation_results.tsv")

    family_stats_df = calculate_enrichment(family, actual_count, perm_results, num_permutations)

    family_stats_df.to_csv(f"{family}_enrichment_results.tsv", sep="\t", index=False)
    print("Final results:")
    print(family_stats_df)

if __name__ == "__main__":
    if len(sys.argv) != 6:
        print("Usage: python scriptname.py bed1 bed2 genebed family iters")
        sys.exit(1)

    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]))
