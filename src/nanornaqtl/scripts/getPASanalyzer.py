import argparse
import csv
import sys
from collections import defaultdict

import pysam


# ============================================================================
# Hard-coded parameters
# ============================================================================
MIN_POLYA_LENGTH = 15          # polyA≥15nt算真正的polyA尾
MIN_OLIGO_A_LENGTH = 3         # 3-14nt算短oligo(A)降解标记，<3nt算没有polyA
PAS_MERGE_WINDOW = 12          # 两个cleavage site相距≤24nt就合并成一个PAS cluster
HEXAMER_SEARCH_START = 0       # 从cleavage site往上游搜索起始
HEXAMER_SEARCH_END = 60        # 从cleavage site往上游搜索终止
UGUA_SEARCH_CENTER = 37        # 在cleavage site上游32-42nt（37±5）范围内找TGTA
UGUA_SEARCH_WINDOW = 5         # ±5 nt around UGUA_SEARCH_CENTER
URICH_SEARCH_CENTER = 15       # 在上游12-18nt（15±3）范围内用5nt滑动窗口扫
URICH_SEARCH_WINDOW = 3        # ±3 nt around URICH_SEARCH_CENTER
URICH_THRESHOLD = 0.6          # Minimum U fraction for U-rich element
INTERNAL_PRIMING_DOWNSTREAM = 20   # 检查下游20nt
INTERNAL_PRIMING_MIN_A = 6         # 连续A≥6判定为internal priming

# 18 known PAS hexamer motifs (DNA form, T instead of U)
PAS_HEXAMERS = [
    "AATAAA",  # Canonical (~35%)
    "ATTAAA",  # Most common variant (~15%)
    "AGTAAA",
    "TATAAA",
    "CATAAA",
    "GATAAA",
    "AATATA",
    "AATACA",
    "AATAGA",
    "ACTAAA",
    "AAGAAA",
    "AATGAA",
    "TTTAAA",
    "AATAAT",
    "AACAAA",
    "ATTACA",
    "ATTATA",
    "AACAAG",
]


# ============================================================================
# Helper functions
# ============================================================================

def reverse_complement(seq):
    """Return reverse complement of a DNA sequence."""
    comp = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return seq.translate(comp)[::-1]


def get_cleavage_site(read, strand):
    chrom = read.reference_name
    cigar = read.cigartuples

    try:
        pt = read.get_tag("pt")
    except KeyError:
        pt = 0

    if strand == "forward":
        sc_len = cigar[-1][1] if cigar[-1][0] == 4 else 0
        offset = max(pt - sc_len, 0)
        return (chrom, read.reference_end - offset)
    else:
        sc_len = cigar[0][1] if cigar[0][0] == 4 else 0
        offset = max(pt - sc_len, 0)
        return (chrom, read.reference_start + offset)


def get_upstream_sequence(fasta, chrom, cleavage_pos, strand, start_offset, end_offset):
    try:
        chrom_len = fasta.get_reference_length(chrom)
    except (KeyError, ValueError):
        return ""

    if strand == "forward":
        region_start = cleavage_pos - end_offset
        region_end = cleavage_pos - start_offset
    else:
        region_start = cleavage_pos + start_offset
        region_end = cleavage_pos + end_offset

    if region_start < 0 or region_end > chrom_len or region_start >= region_end:
        return ""

    seq = fasta.fetch(chrom, region_start, region_end).upper()

    if strand == "reverse":
        seq = reverse_complement(seq)

    return seq


def search_hexamer(upstream_seq):
    """Search for PAS hexamer in upstream sequence with distance weighting.

    upstream_seq: sequence from HEXAMER_SEARCH_START to HEXAMER_SEARCH_END upstream.
                  Index 0 = HEXAMER_SEARCH_END position (furthest upstream),
                  last index = HEXAMER_SEARCH_START position (closest to cleavage site).

    Scoring: priority_score (0=best) + distance_penalty.
    Distance penalty = abs(distance_to_cleavage - 20) * 0.5
    """
    if len(upstream_seq) < 6:
        return None, None

    IDEAL_DISTANCE = 20
    DISTANCE_WEIGHT = 0.5

    seq_len = len(upstream_seq)
    best_hexamer = None
    best_distance = None
    best_score = float('inf')

    for i in range(seq_len - 5):
        window = upstream_seq[i:i + 6]
        if window in PAS_HEXAMERS:
            priority = PAS_HEXAMERS.index(window)
            distance = HEXAMER_SEARCH_END - i
            distance_penalty = abs(distance - IDEAL_DISTANCE) * DISTANCE_WEIGHT
            score = priority + distance_penalty

            if score < best_score:
                best_hexamer = window
                best_distance = distance
                best_score = score

    return best_hexamer, best_distance


def check_ugua_motif(fasta, chrom, cleavage_pos, strand):
    center = UGUA_SEARCH_CENTER
    window = UGUA_SEARCH_WINDOW
    start_offset = center - window
    end_offset = center + window

    seq = get_upstream_sequence(fasta, chrom, cleavage_pos, strand,
                               start_offset, end_offset)
    if not seq:
        return False

    return "TGTA" in seq


def check_urich_element(fasta, chrom, cleavage_pos, strand):
    center = URICH_SEARCH_CENTER
    window = URICH_SEARCH_WINDOW
    start_offset = center - window
    end_offset = center + window + 1

    seq = get_upstream_sequence(fasta, chrom, cleavage_pos, strand,
                               start_offset, end_offset)
    if len(seq) < 5:
        return False

    for i in range(len(seq) - 4):
        subseq = seq[i:i + 5]
        t_count = subseq.count('T')
        if t_count / 5.0 >= URICH_THRESHOLD:
            return True

    return False


def merge_cleavage_sites(sites_list):
    if not sites_list:
        return {}, []

    sorted_sites = sorted(sites_list, key=lambda x: (x[0], x[1]))

    clusters = []
    current_chrom = sorted_sites[0][0]
    current_start = sorted_sites[0][1]
    current_end = sorted_sites[0][1]
    current_strand = sorted_sites[0][2]
    current_members = [(sorted_sites[0][0], sorted_sites[0][1])]

    for chrom, pos, strand_label in sorted_sites[1:]:
        if chrom == current_chrom and pos - current_end <= PAS_MERGE_WINDOW * 2:
            current_end = pos
            current_members.append((chrom, pos))
        else:
            clusters.append({
                "chrom": current_chrom,
                "start": current_start,
                "end": current_end,
                "strand": current_strand,
                "members": current_members,
                "count": len(current_members),
            })
            current_chrom = chrom
            current_start = pos
            current_end = pos
            current_strand = strand_label
            current_members = [(chrom, pos)]

    clusters.append({
        "chrom": current_chrom,
        "start": current_start,
        "end": current_end,
        "strand": current_strand,
        "members": current_members,
        "count": len(current_members),
    })

    site_to_cluster = {}
    for cluster in clusters:
        cluster_id = f"{cluster['chrom']}_{cluster['start']}_{cluster['end']}_{cluster['strand']}"
        cluster["id"] = cluster_id
        for chrom, pos in cluster["members"]:
            site_to_cluster[(chrom, pos)] = cluster_id

    return site_to_cluster, clusters


def analyze_clusters(clusters, fasta, strand):
    """Analyze PAS hexamers and auxiliary motifs at cluster level.

    Uses cluster midpoint as representative cleavage site,
    searches upstream 0-60nt on reference genome.
    """
    results = []
    for cluster in clusters:
        chrom = cluster["chrom"]
        start = cluster["start"]
        end = cluster["end"]
        read_count = cluster["count"]
        cluster_id = cluster["id"]

        # 用cluster中点作为代表cleavage site
        if strand == "forward":
            rep_pos = end
        else:
            rep_pos = start

        # 上游0-60nt搜索hexamer
        upstream_seq = get_upstream_sequence(
            fasta, chrom, rep_pos, strand,
            HEXAMER_SEARCH_START, HEXAMER_SEARCH_END
        )
        hexamer, hex_distance = search_hexamer(upstream_seq)

        # 辅助motif
        ugua_support = check_ugua_motif(fasta, chrom, rep_pos, strand)
        urich_support = check_urich_element(fasta, chrom, rep_pos, strand)

        # confidence
        if hexamer is not None and (ugua_support or urich_support):
            confidence = "high"
        elif hexamer is not None:
            confidence = "medium"
        else:
            confidence = "low"

        results.append({
            "PAS_cluster_id": cluster_id,
            "rep_position": f"{chrom}_{rep_pos}",
            "read_count": read_count,
            "hexamer_motif": hexamer if hexamer else "none",
            "hexamer_distance": hex_distance if hex_distance else "NA",
            "UGUA_support": ugua_support,
            "U_rich_support": urich_support,
            "confidence": confidence,
        })

    return results


def check_internal_priming(fasta, chrom, cleavage_pos, strand):
    """检查cleavage site下游是否有连续A（internal priming特征）。
    
    正链：下游是基因组坐标往右，检查原始序列中的连续A
    负链：下游是基因组坐标往左，检查反向互补后的连续A（即原始序列中的连续T）
    """
    try:
        chrom_len = fasta.get_reference_length(chrom)
    except (KeyError, ValueError):
        return False

    if strand == "forward":
        region_start = cleavage_pos
        region_end = cleavage_pos + INTERNAL_PRIMING_DOWNSTREAM
    else:
        region_start = cleavage_pos - INTERNAL_PRIMING_DOWNSTREAM
        region_end = cleavage_pos

    if region_start < 0 or region_end > chrom_len:
        return False

    seq = fasta.fetch(chrom, region_start, region_end).upper()

    if strand == "reverse":
        seq = reverse_complement(seq)

    # 检查是否有连续A≥6
    max_a = 0
    current_a = 0
    for base in seq:
        if base == 'A':
            current_a += 1
            max_a = max(max_a, current_a)
        else:
            current_a = 0

    return max_a >= INTERNAL_PRIMING_MIN_A


# ============================================================================
# Main analysis
# ============================================================================

def analyze_bam(bam_path, strand, fasta_path, output_prefix):
    strand_label = "+" if strand == "forward" else "-"

    bam = pysam.AlignmentFile(bam_path, "rb")
    fasta = pysam.FastaFile(fasta_path)

    # ---------- Pass 1: Extract polyA info and cleavage sites ----------
    print("[Pass 1] Extracting polyA tails and cleavage sites...")

    pass_reads = []
    fail_reads = []

    total_reads = 0
    for read in bam.fetch():
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue

        total_reads += 1
        read_id = read.query_name

        try:
            polya_len = read.get_tag("pt")
        except KeyError:
            polya_len = 0

        cleavage = get_cleavage_site(read, strand)

        if polya_len < MIN_OLIGO_A_LENGTH:
            fail_reads.append({
                "read_id": read_id,
                "fail_reason": "no_polyA",
                "polyA_length": polya_len,
                "cleavage_site": f"{cleavage[0]}_{cleavage[1]}",
            })
        elif polya_len < MIN_POLYA_LENGTH:
            fail_reads.append({
                "read_id": read_id,
                "fail_reason": "short_oligoA",
                "polyA_length": polya_len,
                "cleavage_site": f"{cleavage[0]}_{cleavage[1]}",
            })
        else:
            if check_internal_priming(fasta, cleavage[0], cleavage[1], strand):
                fail_reads.append({
                    "read_id": read_id,
                    "fail_reason": "internal_priming",
                    "polyA_length": polya_len,
                    "cleavage_site": f"{cleavage[0]}_{cleavage[1]}",
                })
            else:
                pass_reads.append({
                    "read_id": read_id,
                    "chrom": cleavage[0],
                    "cleavage_pos": cleavage[1],
                    "polyA_length": polya_len,
                })

    bam.close()

    print(f"  Total reads processed: {total_reads}")
    print(f"  Pass (polyA >= {MIN_POLYA_LENGTH} nt): {len(pass_reads)}")
    print(f"  Fail: {len(fail_reads)}")

    # ---------- Pass 2: PAS cluster merging ----------
    print("[Pass 2] Merging cleavage sites into PAS clusters...")

    cleavage_sites = [(r["chrom"], r["cleavage_pos"], strand_label) for r in pass_reads]
    site_to_cluster, clusters = merge_cleavage_sites(cleavage_sites)

    print(f"  PAS clusters formed: {len(clusters)}")

    # ---------- Pass 3: Cluster-level motif analysis ----------
    print("[Pass 3] Analyzing PAS hexamers and auxiliary motifs at cluster level...")

    cluster_results = analyze_clusters(clusters, fasta, strand)

    fasta.close()

    # ---------- Write output files ----------
    print("[Output] Writing results...")

    # 1. Per-read APA result
    read_csv_path = f"{output_prefix}_{strand}_APAread.csv"
    read_fields = ["read_id", "cleavage_site", "PAS_cluster_id", "polyA_length"]
    read_rows = [{
        "read_id": r["read_id"],
        "cleavage_site": f"{r['chrom']}_{r['cleavage_pos']}",
        "PAS_cluster_id": site_to_cluster.get((r["chrom"], r["cleavage_pos"]), "NA"),
        "polyA_length": r["polyA_length"],
    } for r in pass_reads]
    with open(read_csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=read_fields)
        writer.writeheader()
        writer.writerows(read_rows)
    print(f"  Per-read APA written to: {read_csv_path}")

    # 2. Cluster-level APA result
    cluster_csv_path = f"{output_prefix}_{strand}_APAres.csv"
    cluster_fields = [
        "PAS_cluster_id", "rep_position", "read_count", "hexamer_motif",
        "hexamer_distance", "UGUA_support", "U_rich_support", "confidence"
    ]
    with open(cluster_csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cluster_fields)
        writer.writeheader()
        writer.writerows(cluster_results)
    print(f"  Cluster APA written to: {cluster_csv_path}")

    # 3. Fail reads
    fail_csv_path = f"{output_prefix}_{strand}_APAfailed.csv"
    fail_fields = ["read_id", "fail_reason", "polyA_length", "cleavage_site"]
    with open(fail_csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fail_fields)
        writer.writeheader()
        writer.writerows(fail_reads)
    print(f"  Fail reads written to: {fail_csv_path}")

    # ---------- Summary ----------
    print("\n" + "=" * 60)
    print("SUMMARY")
    print("=" * 60)
    print(f"  Total reads:           {total_reads}")
    print(f"  Pass reads:            {len(pass_reads)} ({100*len(pass_reads)/max(total_reads,1):.1f}%)")
    print(f"  Fail reads:            {len(fail_reads)} ({100*len(fail_reads)/max(total_reads,1):.1f}%)")

    fail_reasons = defaultdict(int)
    for fr in fail_reads:
        fail_reasons[fr["fail_reason"]] += 1
    for reason, count in sorted(fail_reasons.items()):
        print(f"    - {reason}: {count}")

    print(f"  PAS clusters:          {len(clusters)}")

    confidence_counts = defaultdict(int)
    for cr in cluster_results:
        confidence_counts[cr["confidence"]] += 1
    print(f"  Cluster confidence (motif analysis on reference genome):")
    print(f"    - High confidence:   {confidence_counts['high']}")
    print(f"    - Medium confidence: {confidence_counts['medium']}")
    print(f"    - Low confidence:    {confidence_counts['low']}")
    print("=" * 60)


# ============================================================================
# CLI
# ============================================================================

def main(args=None):
    parser = argparse.ArgumentParser(
        description="Analyze polyA tail length and PAS sites from nanopore DRS BAM files."
    )
    parser.add_argument(
        "--bam", required=True,
        help="Input BAM file (pre-split by strand: flag=0 or flag=16)"
    )
    parser.add_argument(
        "--strand", required=True, choices=["forward", "reverse"],
        help="Strand of reads in the BAM: 'forward' (flag=0) or 'reverse' (flag=16)"
    )
    parser.add_argument(
        "--fasta", required=True,
        help="Reference genome FASTA file (must be indexed with .fai)"
    )
    parser.add_argument(
        "--output", required=True,
        help="Output path prefix (e.g., /path/to/results/sample1)"
    )

    args = parser.parse_args(args)

    try:
        pysam.AlignmentFile(args.bam, "rb").close()
    except Exception as e:
        sys.exit(f"Error opening BAM file: {e}")

    try:
        pysam.FastaFile(args.fasta).close()
    except Exception as e:
        sys.exit(f"Error opening FASTA file: {e}")

    analyze_bam(args.bam, args.strand, args.fasta, args.output)
    print("\nDone.")


if __name__ == "__main__":
    main()