import argparse
import pysam
import sys
import os
import subprocess
import threading
from collections import defaultdict
from datetime import datetime
import bisect

def log(msg, feature=None):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    prefix = f"[{timestamp}]"
    if feature:
        prefix += f" [{feature}]"
    print(f"{prefix} {msg}", flush=True)

# =============================================================================
# Original functions (unchanged)
# =============================================================================

def res_0(bam_file,threads,map_bam_file0,min_mapq):
    with pysam.AlignmentFile(bam_file, "rb",threads=threads) as samfile:
        with pysam.AlignmentFile(map_bam_file0, "wb", header=samfile.header) as out_file:
            for read in samfile:
                if (read.flag == 0) and (read.mapping_quality >= min_mapq):
                    out_file.write(read)
def res_16(bam_file,threads,map_bam_file16,min_mapq):
    with pysam.AlignmentFile(bam_file, "rb",threads=threads) as samfile:
        with pysam.AlignmentFile(map_bam_file16, "wb", header=samfile.header) as out_file:
            for read in samfile:
                if (read.flag == 16) and (read.mapping_quality >= min_mapq):
                    out_file.write(read)
def res_all(bam_file,threads,map_bam_file,min_mapq):
    with pysam.AlignmentFile(bam_file, "rb",threads=threads) as samfile:
        with pysam.AlignmentFile(map_bam_file, "wb", header=samfile.header) as out_file:
            for read in samfile:
                if (read.flag == 0 or read.flag == 16) and (read.mapping_quality >= min_mapq):
                    out_file.write(read)

# =============================================================================
# Utility: Sort and index BAM using samtools
# =============================================================================

def sort_and_index_bam(bam_path, threads):
    """Sort and index a BAM file using samtools, remove unsorted file."""
    sorted_path = bam_path.replace(".bam", ".sorted.bam")
    subprocess.run(["samtools", "sort", "-@", str(threads), "-o", sorted_path, bam_path],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run(["samtools", "index", "-@", str(threads), sorted_path],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    os.remove(bam_path)

# =============================================================================
# Feature 2: RNA classification using bedtools intersect
# =============================================================================

def prepare_gtf_for_bedtools(gtf_file, output_bed):
    cmd = (
        f"grep -v '^#' {gtf_file} | awk '$3==\"gene\" {{"
        f'OFS="\\t"; start=$4-1; end=$5; strand=$7; biotype="unknown"; '
        f'n=split($0, fields, "gene_biotype \\""); '
        f'if (n>1) {{ split(fields[2], b, "\\""); biotype=b[1] }} '
        f'else {{ n=split($0, fields, "gene_type \\""); if (n>1) {{ split(fields[2], b, "\\""); biotype=b[1] }} }} '
        f'print $1, start, end, biotype, 0, strand}}\' > {output_bed}'
    )
    subprocess.run(cmd, shell=True, check=True)


def parse_bedtools_output(intersect_file):
    """
    Parse bedtools intersect output. Handle multi-gene overlaps.
    BED12 (read, cols 0-11) + BED6 (gene, cols 12-17) + overlap (col 18)
    Returns: dict { read_id: (category, rna_type) }, conflict_count
    """
    protein_coding_types = {"protein_coding", "mRNA"}
    read_best = {}
    read_all_biotypes = defaultdict(set)

    with open(intersect_file, "r") as f:
        for line in f:
            fields = line.strip().split("\t")
            if len(fields) < 19:
                continue
            read_id = fields[3]
            biotype = fields[15]
            overlap = int(fields[18])

            read_all_biotypes[read_id].add(biotype)

            if read_id not in read_best or overlap > read_best[read_id][0]:
                read_best[read_id] = (overlap, biotype)

    result = {}
    conflict_count = 0
    for read_id, (overlap, biotype) in read_best.items():
        cat = "mRNA" if biotype in protein_coding_types else "ncRNA"
        result[read_id] = (cat, biotype)

        all_bt = read_all_biotypes[read_id]
        if len(all_bt) > 1:
            cats = set()
            for bt in all_bt:
                cats.add("mRNA" if bt in protein_coding_types else "ncRNA")
            if len(cats) > 1:
                conflict_count += 1

    return result, conflict_count


def split_bam_by_classification(bam_sorted, classification_dict, ncRNA_biotype_map, pre, strand_label, threads):
    """
    Single-pass split of a sorted BAM into mRNA/ncRNA/unknown.
    ncRNA gets RT tag added inline.
    strand_label: "map0" or "map16"
    """
    mRNA_bam = f"{pre}_mRNA_{strand_label}.bam"
    ncRNA_bam = f"{pre}_ncRNA_{strand_label}.bam"
    unknown_bam = f"{pre}_unknown_{strand_label}.bam"

    with pysam.AlignmentFile(bam_sorted, "rb", threads=threads, require_index=False) as sin:
        header = sin.header
        with pysam.AlignmentFile(mRNA_bam, "wb", header=header) as out_m, \
             pysam.AlignmentFile(ncRNA_bam, "wb", header=header) as out_nc, \
             pysam.AlignmentFile(unknown_bam, "wb", header=header) as out_unk:
            for read in sin:
                rid = read.query_name
                if rid in classification_dict:
                    cat, rna_type = classification_dict[rid]
                    if cat == "mRNA":
                        out_m.write(read)
                    else:
                        read.set_tag("RT", rna_type, value_type="Z")
                        out_nc.write(read)
                else:
                    out_unk.write(read)

    log(f"  Split {strand_label} complete.", "Feature 2")


# =============================================================================
# Feature 3: Degradation detection - peak calling and read labeling
# =============================================================================

def get_five_prime_pos(read):
    """
    Get the 5' end position of a read based on its strand.
    flag == 0 (forward): 5' end = reference_start
    flag == 16 (reverse): 5' end = reference_end
    """
    if read.flag == 0:
        return read.reference_start
    else:
        return read.reference_end


def call_peaks(positions, window, min_count):
    """
    Call peaks from a list of 5' end positions using a sliding window approach.

    Args:
        positions: sorted list of 5' positions
        window: window size (default 50)
        min_count: minimum read count to call a peak

    Returns: list of (peak_start, peak_end, peak_center, read_count)
    """
    if not positions:
        return []

    peaks = []
    n = len(positions)
    i = 0

    while i < n:
        win_start = positions[i]
        win_end = win_start + window

        j = i
        while j < n and positions[j] < win_end:
            j += 1
        count = j - i

        if count >= min_count:
            peak_start = win_start
            peak_end = win_end

            # Merge overlapping high-density windows
            k = j
            while k < n:
                ext_start = positions[k]
                if ext_start > peak_end:
                    break
                ext_end = ext_start + window
                m = k
                while m < n and positions[m] < ext_end:
                    m += 1
                ext_count = m - k
                if ext_count >= min_count:
                    peak_end = ext_end
                    k = m
                else:
                    break

            # Collect all positions within the final peak region
            peak_positions = []
            for idx in range(i, n):
                if positions[idx] >= peak_end:
                    break
                peak_positions.append(positions[idx])

            read_count = len(peak_positions)
            peak_center = int(sum(peak_positions) / read_count)

            peaks.append((peak_start, peak_end, peak_center, read_count))
            i = i + read_count
        else:
            i += 1

    return peaks


def compute_dynamic_min_count(positions, total_span, window, fixed_min):
    """
    Compute dynamic min_count based on average density.
    min_count = max(fixed_min, mean_density_per_window * 3)
    """
    if total_span <= 0 or not positions:
        return fixed_min
    mean_density_per_bp = len(positions) / total_span
    dynamic = int(mean_density_per_bp * window * 3)
    return max(fixed_min, dynamic)


def label_reads(read_info_list, peaks, window):
    """
    Label each read based on its distance to the nearest peak.
    Uses binary search for O(n log k) performance.

    Returns: list of (read_id, five_prime_pos, nearest_peak_center, distance, label)
    """
    results = []

    if not peaks:
        for read_id, pos in read_info_list:
            results.append((read_id, pos, "NA", "NA", "undetermined"))
        return results

    # Build sorted list of peak centers for binary search
    peak_centers = [p[2] for p in peaks]

    # Build interval lookup: (start, end, center) sorted by start
    peak_intervals = [(p[0], p[1], p[2]) for p in peaks]

    for read_id, pos in read_info_list:
        # Step 1: Check if pos falls inside any peak interval
        # Use bisect to find candidate peaks near pos
        idx = bisect.bisect_right([p[0] for p in peak_intervals], pos) - 1
        in_peak = False
        nearest_center = None

        # Check idx and idx+1 for interval containment
        for check_idx in (idx, idx + 1):
            if 0 <= check_idx < len(peak_intervals):
                p_start, p_end, p_center = peak_intervals[check_idx]
                if p_start <= pos < p_end:
                    in_peak = True
                    nearest_center = p_center
                    break

        if in_peak:
            label = "intact"
            distance = abs(pos - nearest_center)
        else:
            # Step 2: Binary search for nearest peak center
            idx_c = bisect.bisect_left(peak_centers, pos)
            best_dist = float("inf")
            for check_idx in (idx_c - 1, idx_c):
                if 0 <= check_idx < len(peak_centers):
                    d = abs(pos - peak_centers[check_idx])
                    if d < best_dist:
                        best_dist = d
                        nearest_center = peak_centers[check_idx]
            distance = best_dist
            label = "ambiguous" if distance <= window else "truncated"

        results.append((read_id, pos, nearest_center, distance, label))

    return results


def run_degradation_analysis(degradation_data, chrom_lengths, pre, tss_window, tss_min_count):
    """
    Feature 3: Peak calling and read labeling for degradation detection.
    Runs independently in a thread.
    """
    log(" [Degradation Analysis] Running ...")

    detail_file = f"{pre}_degradation_detail.tsv"
    peak_file = f"{pre}_degradation_peaks.tsv"
    degraded_list_file = f"{pre}_degraded_read_list.txt"

    all_results = []
    all_peaks = []

    for (chrom, strand), read_list in degradation_data.items():
        positions = sorted([pos for _, pos in read_list])

        total_span = chrom_lengths.get(chrom, 0)
        dyn_min_count = compute_dynamic_min_count(
            positions, total_span, tss_window, tss_min_count
        )

        peaks = call_peaks(positions, tss_window, dyn_min_count)

        for p_start, p_end, p_center, p_count in peaks:
            all_peaks.append((chrom, strand, p_start, p_end, p_center, p_count))

        labeled = label_reads(read_list, peaks, tss_window)
        for read_id, pos, nearest_center, distance, label in labeled:
            all_results.append((read_id, chrom, strand, pos, nearest_center, distance, label))

    # Write detail TSV
    with open(detail_file, "w") as f:
        f.write("read_id\tchromosome\tstrand\tfive_prime_position\t"
                "nearest_peak_center\tdistance_to_peak\tlabel\n")
        for row in all_results:
            f.write("\t".join(str(x) for x in row) + "\n")

    # Write peak summary TSV
    with open(peak_file, "w") as f:
        f.write("chromosome\tstrand\tpeak_start\tpeak_end\tpeak_center\tread_count\n")
        for row in all_peaks:
            f.write("\t".join(str(x) for x in row) + "\n")

    # Write degraded read list (non-intact reads)
    degraded_count = 0
    with open(degraded_list_file, "w") as f:
        for row in all_results:
            label = row[6]
            if label not in {"intact", "ambiguous"}:
                f.write(row[0] + "\n")
                degraded_count += 1

    log(f" [Degradation Analysis] Complete.")
    log(f"   Total labeled reads: {len(all_results)}")
    log(f"   Potentially degraded reads: {degraded_count}")
    log(f"   Detail file: {detail_file}")
    log(f"   Peak file: {peak_file}")
    log(f"   Degraded read list: {degraded_list_file}")


# =============================================================================
# Main
# =============================================================================

def main(args=None):
    parser = argparse.ArgumentParser(
        description="Filter mapped reads from Dorado basecall BAM file.\n"
                    "Base output: 3 BAM files (map0, map16, mapall).\n"
                    "With --RNA_classification: 7 additional BAM files.\n"
                    "With --filter_degraded: 3 TSV files for 5' end analysis.",
        formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("-b", "--basecall_bam", type=str, required=True,
                        help="Dorado basecall bam file")
    parser.add_argument("-p", "--dir_pre", type=str, required=True,
                        help="Result dir prefix")
    parser.add_argument("-t", "--threads", type=int, default=4,
                        help="Threads (default 4)")
    parser.add_argument("-q", "--min_mapq", type=int, default=0,
                        help="Minimum mapping quality (MAPQ) score (default 0)")
    parser.add_argument("--min_qscore", type=float, default=0,
                        help="Minimum read-level sequencing quality score\n"
                             "from Dorado 'qs' tag (default 0)")
    parser.add_argument("-l", "--min_read_length", type=int, default=0,
                        help="Minimum read length (default 0)")

    # Feature 2: RNA classification
    parser.add_argument("--RNA_classification", action="store_true",
                        help="Enable RNA type classification (requires -g/--gtf).")
    parser.add_argument("-g", "--gtf", type=str, default=None,
                        help="Gene annotation file (GTF/GFF) for RNA type classification.")

    # Feature 3: Degradation filter
    parser.add_argument("--filter_degraded", action="store_true",
                        help="[BETA] Enable 5' end degradation analysis.\n"
                             "Outputs 3 TSV files for read integrity assessment.")
    parser.add_argument("--tss_window", type=int, default=50,
                        help="Window size for peak detection (default 50)")
    parser.add_argument("--tss_min_count", type=int, default=3,
                        help="Minimum fixed read count for peak calling (default 3)")

    args = parser.parse_args(args)

    # --- Validation ---
    if args.RNA_classification and not args.gtf:
        parser.error("--RNA_classification requires -g/--gtf annotation file.")

    pre = args.dir_pre

    # =========================================================================
    # Step 1: Single-pass BAM traversal
    #   - Output base 3 BAM files
    #   - Generate BED file for Feature 2 (if enabled)
    #   - Collect 5' end data for Feature 3 (if enabled)
    # =========================================================================
    base_files = {
        "map0":   f"{pre}_map0.bam",
        "map16":  f"{pre}_map16.bam",
        "mapall": f"{pre}_map.bam",
    }

    # Feature 3: Collect 5' end data in memory
    degradation_data = defaultdict(list) if args.filter_degraded else None
    chrom_lengths = {}

    # Feature 2: BED file paths
    gene_bed_file = f"{pre}_tmp_genes.bed" if args.RNA_classification else None

    log(f" Reading BAM file: {args.basecall_bam}")

    with pysam.AlignmentFile(args.basecall_bam, "rb", threads=args.threads,
                             require_index=False) as samfile:
        header = samfile.header

        # Get chromosome lengths for Feature 3
        if args.filter_degraded:
            for sq in header["SQ"]:
                chrom_lengths[sq["SN"]] = sq["LN"]

        # Open output BAM handles
        out_handles = {}
        for key, path in base_files.items():
            out_handles[key] = pysam.AlignmentFile(path, "wb", header=header)

        # Open BED file for Feature 2
        total_reads = 0
        passed_reads = 0
        qscore_filtered = 0

        for read in samfile:
            total_reads += 1

            # --- Basic filters ---
            if read.flag != 0 and read.flag != 16:
                continue
            if read.mapping_quality < args.min_mapq:
                continue
            if read.query_length is not None and read.query_length < args.min_read_length:
                continue

            # --- Sequencing quality filter (qs tag) ---
            if args.min_qscore > 0:
                try:
                    qs = read.get_tag("qs")
                    if qs < args.min_qscore:
                        qscore_filtered += 1
                        continue
                except KeyError:
                    pass

            passed_reads += 1

            # --- Determine strand ---
            is_forward = (read.flag == 0)
            strand_key = "map0" if is_forward else "map16"
            strand_char = "+" if is_forward else "-"

            # --- Base output ---
            out_handles[strand_key].write(read)
            out_handles["mapall"].write(read)

            # --- Feature 3: Collect 5' end position ---
            if degradation_data is not None:
                five_prime = get_five_prime_pos(read)
                degradation_data[(read.reference_name, strand_char)].append(
                    (read.query_name, five_prime)
                )

        # Close handles
        for handle in out_handles.values():
            handle.close()

    log(f" Total reads scanned: {total_reads}")
    log(f" Reads passed all filters: {passed_reads}")
    if args.min_qscore > 0:
        log(f" Reads filtered by qscore: {qscore_filtered}")

    # =========================================================================
    # Sort and index base 3 BAM files
    # =========================================================================
    log(" Sorting and indexing base BAM files...")
    for key, path in base_files.items():
        log(f"   Processing {path}")
        sort_and_index_bam(path, args.threads)

    # =========================================================================
    # Step 2 & 3: Feature 2 (RNA classification) & Feature 3 (degradation)
    # =========================================================================

    map0_sorted = f"{pre}_map0.sorted.bam"
    map16_sorted = f"{pre}_map16.sorted.bam"
    map_sorted = f"{pre}_map.sorted.bam"

    classification_dict = None
    gene_bed_file = f"{pre}_tmp_genes.bed" if args.RNA_classification else None

    threads_list = []

    # Launch Feature 3 immediately (data already in memory)
    if args.filter_degraded and degradation_data is not None:
        t3 = threading.Thread(
            target=run_degradation_analysis,
            args=(degradation_data, chrom_lengths, pre, args.tss_window, args.tss_min_count)
        )
        t3.start()
        threads_list.append(t3)

    if args.RNA_classification:
        # GTF preprocessing (serial, fast)
        log("[RNA Classification] Preparing annotation BED...", "Feature 2")
        gene_bed_file = f"{pre}_tmp_genes.bed"
        prepare_gtf_for_bedtools(args.gtf, gene_bed_file)

        # Chr naming check
        bam_chroms = set()
        with pysam.AlignmentFile(map0_sorted, "rb", threads=args.threads) as sf:
            for sq in sf.header["SQ"]:
                bam_chroms.add(sq["SN"])
        gtf_chroms = set()
        with open(gene_bed_file, "r") as f:
            for line in f:
                gtf_chroms.add(line.split("\t")[0])

        bam_has_chr = any(c.startswith("chr") for c in bam_chroms)
        gtf_has_chr = any(c.startswith("chr") for c in gtf_chroms)

        if bam_has_chr != gtf_has_chr:
            log("Chromosome naming mismatch, converting...", "Feature 2")
            converted = gene_bed_file + ".tmp"
            with open(gene_bed_file, "r") as fin, open(converted, "w") as fout:
                for line in fin:
                    if bam_has_chr and not gtf_has_chr:
                        fout.write("chr" + line)
                    else:
                        fout.write(line[3:] if line.startswith("chr") else line)
            subprocess.run(f"sort -k1,1 -k2,2n {converted} > {gene_bed_file}",
                           shell=True, check=True)
            os.remove(converted)

        # Parallel bedtools intersect on map0 and map16
        log("[RNA Classification] Running bedtools intersect (parallel)...", "Feature 2")
        intersect_map0 = f"{pre}_tmp_intersect_map0.txt"
        intersect_map16 = f"{pre}_tmp_intersect_map16.txt"

        def run_bedtools(bam_in, bed_ref, out_file):
            cmd = ["bedtools", "intersect", "-a", bam_in, "-b", bed_ref,
                   "-s", "-wo", "-bed"]
            with open(out_file, "w") as fout:
                subprocess.run(cmd, check=True, stdout=fout, stderr=subprocess.DEVNULL)

        bt0 = threading.Thread(target=run_bedtools,
                               args=(map0_sorted, gene_bed_file, intersect_map0))
        bt16 = threading.Thread(target=run_bedtools,
                                args=(map16_sorted, gene_bed_file, intersect_map16))
        bt0.start()
        bt16.start()
        bt0.join()
        bt16.join()

        # Merge intersect results
        log("[RNA Classification] Parsing results...", "Feature 2")
        merged_intersect = f"{pre}_tmp_intersect_merged.txt"
        subprocess.run(f"cat {intersect_map0} {intersect_map16} > {merged_intersect}",
                       shell=True, check=True)

        classification_dict, conflict_count = parse_bedtools_output(merged_intersect)
        log(f"  Annotated {len(classification_dict)} reads, {conflict_count} cross-type conflicts (kept best overlap).",
            "Feature 2")

        # Build ncRNA biotype map
        ncRNA_biotype_map = {}
        for rid, (cat, rna_type) in classification_dict.items():
            if cat == "ncRNA":
                ncRNA_biotype_map[rid] = rna_type

        # Parallel BAM splitting
        log("[RNA Classification] Splitting BAMs...", "Feature 2")
        sp0 = threading.Thread(target=split_bam_by_classification,
                               args=(map0_sorted, classification_dict, ncRNA_biotype_map,
                                     pre, "map0", max(1, args.threads // 2)))
        sp16 = threading.Thread(target=split_bam_by_classification,
                                args=(map16_sorted, classification_dict, ncRNA_biotype_map,
                                      pre, "map16", max(1, args.threads // 2)))
        sp0.start()
        sp16.start()
        sp0.join()
        sp16.join()

        # Merge unknown
        log("[RNA Classification] Merging unknown BAMs...", "Feature 2")
        unknown_merged = f"{pre}_unknown_map.bam"
        subprocess.run(["samtools", "merge", "-@", str(args.threads),
                        unknown_merged,
                        f"{pre}_unknown_map0.bam",
                        f"{pre}_unknown_map16.bam"], check=True)

        # Sort and index 5 BAMs
        log("[RNA Classification] Sorting and indexing RNA BAMs...", "Feature 2")
        rna_bams = [
            f"{pre}_mRNA_map0.bam", f"{pre}_mRNA_map16.bam",
            f"{pre}_ncRNA_map0.bam", f"{pre}_ncRNA_map16.bam",
            unknown_merged,
        ]
        for bam_path in rna_bams:
            sort_and_index_bam(bam_path, args.threads)
        
        # Merge mRNA and ncRNA map0+map16
        for rna_type in ["mRNA", "ncRNA"]:
            merged = f"{pre}_{rna_type}_map.bam"
            subprocess.run(["samtools", "merge", "-@", str(args.threads),
                            merged,
                            f"{pre}_{rna_type}_map0.bam",
                            f"{pre}_{rna_type}_map16.bam"], check=True)
            sort_and_index_bam(merged, args.threads)

        # Cleanup
        for tmp in [intersect_map0, intersect_map16, merged_intersect, gene_bed_file]:
            if os.path.exists(tmp):
                os.remove(tmp)

    # Wait for Feature 3
    for t in threads_list:
        t.join()

    log("All tasks complete.")


if __name__ == "__main__":
    main()