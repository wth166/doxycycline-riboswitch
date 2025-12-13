import csv
from collections import defaultdict
import math
from Bio import pairwise2
from Bio.pairwise2 import format_alignment
import re
import matplotlib.pyplot as plt
import numpy as np

def reverse_complement(seq):
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
    return ''.join(complement[base] for base in reversed(seq))

def extract_aptamer(sequence, is_forward, reference_aptamer):
    aptamer = None
    if is_forward:
        start_index = sequence.find("TACCGGTCAA")
        end_index = sequence.find("AAAAATG", start_index)
        if start_index != -1 and end_index != -1:
            aptamer = sequence[start_index + 7:end_index]
    else:
        start_index = sequence.find("CATTTT")
        end_index = sequence.find("ACCGGT", start_index)
        if start_index != -1 and end_index != -1:
            aptamer = sequence[start_index + 6:end_index]
            aptamer = reverse_complement(aptamer)
    
    if aptamer and len(aptamer) == 55:
        alignments = pairwise2.align.globalms(aptamer, reference_aptamer, 2, -1, -2, -1)
        best_alignment = alignments[0]
        aligned_seq, aligned_ref = best_alignment[0], best_alignment[1]
        
        aptamer_aligned = ''.join(['N' if base == '-' else base for base in aligned_seq])
        
        matching_count = sum(1 for a, b in zip(aptamer_aligned, reference_aptamer) if a == b)
        
        if (matching_count / len(aptamer_aligned) > 0.98 and
            'N' not in aptamer_aligned[:5] and
            'N' not in aptamer_aligned[-5:]):
            return aptamer_aligned
    
    return None

def extract_aptamer_by_alignment(sequence, full_reference_sequence, reference_aptamer):
    alignments = pairwise2.align.globalms(sequence, full_reference_sequence, 2, -1, -2, -1)
    best_alignment = alignments[0]
    aligned_seq, aligned_ref = best_alignment[0], best_alignment[1]

    start_marker = "GCTAGATCTACCGGT"
    end_marker = "AAAAATGGCTAGCAA"

    start_marker_pos = aligned_ref.find(start_marker)
    end_marker_pos = aligned_ref.find(end_marker, start_marker_pos + len(start_marker))

    if start_marker_pos == -1 or end_marker_pos == -1:
        return None

    start_pos = start_marker_pos + len(start_marker)
    end_pos = end_marker_pos

    aptamer_region = aligned_seq[start_pos:end_pos]
    aptamer_aligned = ''.join(['N' if base == '-' else base for base in aptamer_region])

    first_27 = aptamer_aligned[:27]
    last_34 = aptamer_aligned[-34:]

    matching_count_first = sum(1 for a, b in zip(first_27, reference_aptamer[:27]) if a == b)
    matching_count_last = sum(1 for a, b in zip(last_34, reference_aptamer[-34:]) if a == b)

    if (matching_count_first / len(first_27) > 0.75 and
        matching_count_last / len(last_34) > 0.75):
        
        matching_count_total = sum(1 for a, b in zip(aptamer_aligned, reference_aptamer) if a == b)
        
        if (matching_count_total / len(aptamer_aligned) > 0.98 and
            'N' not in aptamer_aligned[:5] and
            'N' not in aptamer_aligned[-5:]):
            return aptamer_aligned

    return None

def analyze_mutations(sequence, reference_aptamer):
    alignments = pairwise2.align.globalms(sequence, reference_aptamer, 2, -1, -2, -1)
    best_alignment = alignments[0]
    aligned_seq, aligned_ref = best_alignment[0], best_alignment[1]

    mutations = defaultdict(lambda: defaultdict(int))
    for i, (base_seq, base_ref) in enumerate(zip(aligned_seq, aligned_ref)):
        if base_seq != base_ref:
            if base_seq == '-':
                mutations[i]['N'] += 1
            else:
                mutations[i][base_seq] += 1

    return mutations

def process_sequences_with_mutations(file_path, reference_aptamer, full_reference_sequence):
    mutation_counts = defaultdict(lambda: defaultdict(int))
    
    with open(file_path, 'r') as file:
        reader = csv.reader(file)
        next(reader)  # skip title
        for row in reader:
            if len(row) < 2:
                print(f"Skipping invalid row: {row}")
                continue
            
            sequence = row[0]
            try:
                count = float(row[1])
            except ValueError:
                print(f"Invalid count value in row: {row}")
                continue

            aptamers = set()

            if sequence.startswith("GGGCAACTCC"):
                is_forward = True
                aptamer = extract_aptamer(sequence, is_forward, reference_aptamer)
                if aptamer:
                    aptamers.add(aptamer)
            elif sequence.startswith("AGTGAAAAGT"):
                is_forward = False
                aptamer = extract_aptamer(sequence, is_forward, reference_aptamer)
                if aptamer:
                    aptamers.add(aptamer)
            
            aptamer_by_alignment = extract_aptamer_by_alignment(sequence, full_reference_sequence, reference_aptamer)
            if aptamer_by_alignment:
                aptamers.add(aptamer_by_alignment)

            for aptamer in aptamers:
                mutations = analyze_mutations(aptamer, reference_aptamer)
                for pos, base_counts in mutations.items():
                    for base, base_count in base_counts.items():
                        mutation_counts[pos][base] += count * base_count

    return mutation_counts

def calculate_mutation_ratios(mutations1, mutations2, reference_aptamer):
    """
    Calculate mutation ratios excluding 'N' mutations
    """
    detailed_ratios = defaultdict(lambda: defaultdict(float))
    total_ratios = {}
    total_reads1 = defaultdict(float)
    total_reads2 = defaultdict(float)
    significant_positions = set()
    
    # Calculate total mutations and reads per position
    mutations1_total = defaultdict(float)
    mutations2_total = defaultdict(float)
    
    valid_bases = 'ATCG'  # Only consider these bases, excluding 'N'
    
    for pos in range(55):
        ref_base = reference_aptamer[pos]
        # Calculate the total mutations and total reads for each position
        for base in valid_bases:
            if base != ref_base:
                mutations1_total[pos] += mutations1[pos][base]
                mutations2_total[pos] += mutations2[pos][base]
                total_reads1[pos] += mutations1[pos][base]
                total_reads2[pos] += mutations2[pos][base]
        
        # Calculate total mutation_ratios
        if mutations2_total[pos] > 0:
            total_ratios[pos] = mutations1_total[pos] / mutations2_total[pos]
        else:
            total_ratios[pos] = 0
            
        # Calculate detailed_ratios for each base
        for base in valid_bases:
            if base != ref_base:
                count1 = mutations1[pos][base]
                count2 = mutations2[pos][base]
                
                freq1 = (count1 + 1) / (total_reads1[pos] + 1)
                freq2 = (count2 + 1) / (total_reads2[pos] + 1)
                
                if freq2 > 0:
                    ratio = math.log2(freq1 / freq2)
                    detailed_ratios[pos][base] = ratio
                    
                    if abs(ratio) > 1 and max(freq1, freq2) > 0.05:
                        significant_positions.add(pos)
                else:
                    detailed_ratios[pos][base] = 0
                    
    return detailed_ratios, total_ratios, total_reads1, total_reads2, significant_positions

def plot_mutation_analysis(detailed_ratios, total_ratios, total_reads1, total_reads2, significant_positions, reference_aptamer):
    """
    Plot mutation analysis excluding 'N' mutations
    """
    positions = list(range(55))
    valid_bases = 'ATCG'  # Only plot these bases
    colors = {'A': 'red', 'C': 'blue', 'G': 'green', 'T': 'yellow'}
    
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(20, 20), height_ratios=[2, 2, 1])
    
    # Plot 1: Total mutation ratios
    ax1.bar(positions, [total_ratios[p] for p in positions], color='gray', alpha=0.6)
    ax1.set_ylabel('Total Mutation Ratio (Maintain/Loss)')
    ax1.set_title('Total Mutation Ratios by Position (Excluding N)')
    
    # Plot 2: Detailed mutation ratios
    for pos in positions:
        ref_base = reference_aptamer[pos]
        bottom = 0
        for base in valid_bases:
            if base != ref_base:
                value = detailed_ratios[pos][base]
                bar = ax2.bar(pos, value, bottom=bottom, color=colors[base], width=0.8)
                if abs(value) > 0.5:
                    ax2.text(pos, bottom + value/2, base, ha='center', va='center')
                bottom += value
        if pos in significant_positions:
            ax2.axvline(x=pos, color='red', alpha=0.2)
    ax2.set_ylabel('Log2(Mutation Ratio)')
    ax2.set_title('Detailed Mutation Analysis (Excluding N)')
    
    # Plot 3: Coverage
    ax3.plot(positions, [total_reads1[p] for p in positions], 'b-', label='Sample 1')
    ax3.plot(positions, [total_reads2[p] for p in positions], 'r-', label='Sample 2')
    ax3.set_yscale('log')
    ax3.legend()
    ax3.set_ylabel('Read Coverage (log scale)')
    
    # Set common x-axis properties
    for ax in [ax1, ax2, ax3]:
        ax.set_xlabel('Position in Aptamer')
        ref_labels = [f"{pos}\n{base}" for pos, base in enumerate(reference_aptamer)]
        ax.set_xticks(positions)
        ax.set_xticklabels(ref_labels, rotation=90)
    
    plt.tight_layout()
    plt.savefig('comprehensive_mutation_analysis_no_N.png', dpi=300, bbox_inches='tight')
    plt.show()

def write_mutation_counts_to_csv(mutations1, mutations2, reference_aptamer, output_csv_file):
    with open(output_csv_file, 'w', newline='') as outfile:
        writer = csv.writer(outfile)
        
        # Add columns of total mutation ratio
        header = ["Position", "Reference Base", "Total Mutations Sample 1", 
                 "Total Mutations Sample 2", "Total Mutation Ratio",
                 "Mutant Base", "Counts Sample 1", "Counts Sample 2"]
        writer.writerow(header)
        
        # Calculate total mutation for each position
        total_mutations1 = defaultdict(float)
        total_mutations2 = defaultdict(float)
        
        for pos in range(len(reference_aptamer)):
            ref_base = reference_aptamer[pos]
            for base in 'ACGTN':
                if base != ref_base:
                    total_mutations1[pos] += mutations1[pos][base]
                    total_mutations2[pos] += mutations2[pos][base]
        
        # Calculate total_ratio
        for pos in range(len(reference_aptamer)):
            ref_base = reference_aptamer[pos]
            total_ratio = (total_mutations1[pos] / total_mutations2[pos] 
                         if total_mutations2[pos] > 0 else 0)
            
            # Write each mutant bases
            first_row = True
            for mutant_base in 'ACGTN':
                if mutant_base != ref_base:
                    count1 = mutations1[pos][mutant_base]
                    count2 = mutations2[pos][mutant_base]
                    
                    if count1 > 0 or count2 > 0:
                        if first_row:
                            writer.writerow([
                                pos + 1, ref_base, 
                                total_mutations1[pos], total_mutations2[pos], total_ratio,
                                mutant_base, count1, count2
                            ])
                            first_row = False
                        else:
                            writer.writerow([
                                '', '', '', '', '',
                                mutant_base, count1, count2
                            ])

def main():
    input_file1 = "results_12.csv"
    input_file2 = "results_34.csv"
    full_reference_sequence = "GGGCAACTCCAAGCTAGATCTACCGGTCAATAGGTCATTGAGTGAACAGACGTCAAGCTAGTTGGGCTACTGGCTTCTATTGAAAAATGGCTAGCAAAGGAGAAGAACTTTTCACT"
    
    reference_aptamer = "CAATAGGTCATTGAGTGAACAGACGTCAAGCTAGTTGGGCTACTGGCTTCTATTG"

    mutations1 = process_sequences_with_mutations(input_file1, reference_aptamer, full_reference_sequence)
    mutations2 = process_sequences_with_mutations(input_file2, reference_aptamer, full_reference_sequence)

    detailed_ratios, total_ratios, total_reads1, total_reads2, significant_positions = calculate_mutation_ratios(mutations1, mutations2, reference_aptamer)
    plot_mutation_analysis(detailed_ratios, total_ratios, total_reads1, total_reads2, significant_positions, reference_aptamer)
    
    output_csv_file = "mutation_counts_2.csv"
    write_mutation_counts_to_csv(mutations1, mutations2, reference_aptamer, output_csv_file)

if __name__ == "__main__":
    main()
