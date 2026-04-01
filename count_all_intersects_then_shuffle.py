import sys
import subprocess
import pandas as pd
import numpy as np
from scipy import stats
import tempfile
import os
import time

def run_bedtools_intersect(bed1, bed2):
    intersect_cmd = f"bedtools intersect -a {bed1} -b {bed2} -wa"
    result = subprocess.run(intersect_cmd, shell=True, capture_output=True, text=True)
    return result.stdout

def count_intersections(bedtools_output):
    return len(bedtools_output.strip().split('\n'))

def prepare_gene_bed(gene_bed):
    with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.bed') as temp_file:
        with open(gene_bed, 'r') as f:
            for line in f:
                fields = line.strip().split('\t')
                if len(fields) >= 4:
                    temp_file.write('\t'.join(fields[:4]) + '\n')
    return temp_file.name

def perform_permutations(bed1, gene_bed, num_permutations, num_bed2_lines):
    perm_results = []

    simplified_gene_bed = prepare_gene_bed(gene_bed)

    start_time = time.time()
    for i in range(num_permutations):
        with tempfile.NamedTemporaryFile(mode='w', delete=False, suffix='.bed') as temp_shuffled:
            subprocess.run(f"shuf -n {num_bed2_lines} {simplified_gene_bed} > {temp_shuffled.name}", shell=True)
            random_overlap = run_bedtools_intersect(bed1, temp_shuffled.name)
        os.unlink(temp_shuffled.name)

        count = count_intersections(random_overlap)
        perm_results.append(count)

        if (i+1) % 10 == 0:
            elapsed_time = time.time() - start_time
            avg_time_per_iter = elapsed_time / (i+1)
            estimated_total_time = avg_time_per_iter * num_permutations
            estimated_remaining_time = estimated_total_time - elapsed_time
            print(f"Completed {i+1} permutations. Current count: {count}")
            print(f"Elapsed time: {elapsed_time:.2f} seconds")
            print(f"Estimated total time: {estimated_total_time:.2f} seconds")
            print(f"Estimated time remaining: {estimated_remaining_time:.2f} seconds")
            print("--------------------")

    os.unlink(simplified_gene_bed)
    return perm_results

def calculate_enrichment(actual_count, perm_results, num_permutations):
    mean_perm = np.mean(perm_results)
    std_perm = np.std(perm_results)
    p_value = (np.sum(np.array(perm_results) >= actual_count) + 1) / (num_permutations + 1)
    enrichment = actual_count / mean_perm if mean_perm > 0 else np.inf

    return pd.DataFrame([{
        "Actual_Count": actual_count,
        "Mean_Perm_Count": mean_perm,
        "SD_Perm_Count": std_perm,
        "Enrichment": enrichment,
        "P_Value": p_value
    }])

def main(bed1, bed2, gene_bed, num_permutations):
    print(f"Starting TE intersection enrichment analysis with {num_permutations} permutations")
    print(f"Input files: TE bed: {bed1}, Gene bed: {bed2}, All genes: {gene_bed}")

    actual_overlap = run_bedtools_intersect(bed1, bed2)
    actual_count = count_intersections(actual_overlap)

    print(f"Actual intersection count: {actual_count}")

    num_bed2_lines = sum(1 for line in open(bed2))

    print(f"Performing {num_permutations} permutations...")
    perm_results = perform_permutations(bed1, gene_bed, num_permutations, num_bed2_lines)

    pd.DataFrame({"Intersection_Counts": perm_results}).to_csv("permutation_results.tsv", sep="\t", index=False)
    print(f"Permutation results saved to permutation_results.tsv")

    stats_df = calculate_enrichment(actual_count, perm_results, num_permutations)

    stats_df.to_csv("enrichment_results.tsv", sep="\t", index=False)
    print("Final results:")
    print(stats_df)

if __name__ == "__main__":
    if len(sys.argv) != 5:
        print("Usage: python scriptname.py bed1 bed2 genebed iters")
        sys.exit(1)

    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]))
