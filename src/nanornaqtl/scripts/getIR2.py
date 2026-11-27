#!/usr/bin/env python3
import pandas as pd
import argparse
import os
import sys
import gzip
import re
from collections import defaultdict


# 保留的 assignment_type
VALID_ASSIGNMENT_TYPES = {
    "unique",
    "unique_minor_difference",
    "inconsistent",
    "inconsistent_non_intronic",
}

# 匹配所有含 intron 的事件名（兜底所有 IR 相关事件）
INTRON_EVENT_PATTERN = re.compile(r"intron", re.IGNORECASE)


def parse_blocks(exons_field):
    """解析 exons 字段为 block 列表: '14400-14829,14970-15038' -> [(14400,14829),(14970,15038)]"""
    blocks = []
    for seg in exons_field.split(","):
        seg = seg.strip()
        if not seg or "-" not in seg:
            continue
        s, e = seg.split("-")
        blocks.append((int(s), int(e)))
    return blocks


def parse_ir_events(events_field):
    """从 assignment_events 中提取所有事件名含 intron 的区间"""
    ir_intervals = []
    for ev in events_field.split(","):
        ev = ev.strip()
        if ":" not in ev:
            continue
        name, coord = ev.split(":", 1)
        if not INTRON_EVENT_PATTERN.search(name):
            continue
        # 坐标格式 start-end
        if "-" not in coord:
            continue
        try:
            s, e = coord.split("-")
            ir_intervals.append((int(s), int(e)))
        except ValueError:
            continue
    return ir_intervals


def merge_intervals(intervals):
    """合并重叠区间"""
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [intervals[0]]
    for s, e in intervals[1:]:
        last_s, last_e = merged[-1]
        if s <= last_e:
            merged[-1] = (last_s, max(last_e, e))
        else:
            merged.append((s, e))
    return merged


def overlap_length(blocks, intervals):
    """计算 read blocks 与 IR intervals 的交集总长"""
    total = 0
    for b_s, b_e in blocks:
        for ir_s, ir_e in intervals:
            ov = min(b_e, ir_e) - max(b_s, ir_s)
            if ov > 0:
                total += ov
    return total


def open_assignments(path):
    """支持 .gz 和普通文本"""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def calculate_intron_retention(assignments_file, output_dir, output_prefix):
    """
    解析 IsoQuant read_assignments.tsv(.gz)，按 read 计算 IR
    同一条 read 在多个保留行中出现时（罕见，主要在 ambiguous 中被滤掉），按 readID 聚合取并集
    """
    print("开始解析 IsoQuant read assignments...")

    # 用字典暂存每条 read 的信息
    # read_id -> {"blocks": set of (s,e), "ir": list of (s,e), "isoform": str, "gene": str, "atype": str}
    read_data = defaultdict(
        lambda: {"blocks": set(), "ir": [], "isoform": "", "gene": "", "atype": ""}
    )

    n_total = 0
    n_kept = 0
    with open_assignments(assignments_file) as f:
        for line in f:
            if line.startswith("#"):
                continue
            n_total += 1
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            read_id = fields[0]
            isoform_id = fields[3]
            gene_id = fields[4]
            atype = fields[5]
            events = fields[6]
            exons = fields[7]

            if atype not in VALID_ASSIGNMENT_TYPES:
                continue
            n_kept += 1

            blocks = parse_blocks(exons)
            ir_intervals = parse_ir_events(events)

            d = read_data[read_id]
            for b in blocks:
                d["blocks"].add(b)
            d["ir"].extend(ir_intervals)
            # 同一 read 多行时记录第一次出现的指派信息
            if not d["isoform"]:
                d["isoform"] = isoform_id
                d["gene"] = gene_id
                d["atype"] = atype

    print(f"总行数: {n_total}, 保留行数: {n_kept}, 唯一 read 数: {len(read_data)}")

    # 计算每条 read 的 IR
    print("计算每条 read 的内含子滞留率...")
    results = []
    for read_id, d in read_data.items():
        blocks = list(d["blocks"])
        exon_total = sum(e - s for s, e in blocks)
        if exon_total <= 0:
            continue

        ir_merged = merge_intervals(d["ir"])
        ir_len = overlap_length(blocks, ir_merged)
        # 保留下来的 intron 算在 read 覆盖范围内
        # 这里 total_len = read 在基因组上的总覆盖 = blocks 总和
        total_len = exon_total
        exon_len = total_len - ir_len

        results.append(
            {
                "readID": read_id,
                "isoform_id": d["isoform"],
                "exon_len": int(exon_len),
                "intron_len": int(ir_len),
                "len": int(total_len),
                "IntronRetentionRate": ir_len / total_len if total_len > 0 else 0,
            }
        )

    df = pd.DataFrame(results)
    print(f"最终结果包含 {len(df)} 个 reads")

    out_path = os.path.join(output_dir, f"{output_prefix}_intronRetention_result.csv")
    df.to_csv(out_path, index=False)
    print(f"结果已保存: {out_path}")


def main(args=None):
    parser = argparse.ArgumentParser(
        description="基于 IsoQuant read_assignments 计算每条 read 的内含子滞留率",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
使用示例:
  python getIntronRetention_isoquant.py \\
    --assignments OUT.read_assignments.tsv.gz \\
    --output ./results \\
    --output_prefix sample1
        """,
    )

    parser.add_argument(
        "-a",
        "--assignments",
        required=True,
        help="IsoQuant 输出的 read_assignments.tsv 或 .tsv.gz 文件路径",
    )
    parser.add_argument("-o", "--output", required=True, help="输出目录路径")
    parser.add_argument("-p", "--output_prefix", required=True, help="输出文件前缀")
    args = parser.parse_args(args)

    if not os.path.exists(args.assignments):
        print(f"输入文件不存在: {args.assignments}")
        sys.exit(1)

    os.makedirs(args.output, exist_ok=True)

    try:
        print("计算内含子滞留率...", flush=True)
        calculate_intron_retention(args.assignments, args.output, args.output_prefix)
        print("内含子滞留率计算完成!")
    except Exception as e:
        print(f"分析过程中出现错误: {str(e)}")
        sys.exit(1)


if __name__ == "__main__":
    main()