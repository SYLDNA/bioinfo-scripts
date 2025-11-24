#!/usr/bin/env python3

"""
bam2frag.py

This script converts BAM files into fragment files for downstream analysis.

Usage:
    python bam2frag.py <bam_path> <out_path>

Arguments:
    bam_path  : Path to input BAM file.
    out_path  : Path to output fragments TSV file.

Example:
    python bam2frag.py input.bam output_folder
"""

import pysam
import os
import sys
from pathlib import Path
import subprocess

if len(sys.argv) != 3:
    print("Usage: python bam2frag.py <bam_path> <out_path>")
    sys.exit(1)

bam_path = Path(sys.argv[1])
out_path = Path(sys.argv[2]) / f"{bam_path.stem}_fragments.tsv"


print(f"Input BAM: {bam_path}")
print(f"Output fragments: {out_path}")

bam = pysam.AlignmentFile(bam_path, "rb")
fragments = {}
count_total = count_passed = count_barcode = count_fragments = 0

with open(out_path, "w") as out:
    for i, read in enumerate(bam.fetch(until_eof=True)):
        if read.is_unmapped or read.mate_is_unmapped:
            continue
        if read.is_secondary or read.is_supplementary:
            continue
        if not read.is_proper_pair:
            continue
        count_passed += 1
        parts = read.query_name.split("_")
        if len(parts) < 3:
            continue
        barcode = parts[1]
        count_barcode += 1
        qname = read.query_name
        if qname not in fragments:
            fragments[qname] = (read, barcode)
        else:
            r1, barcode = fragments.pop(qname)
            r2 = read
            chrom = r1.reference_name
            start = min(r1.reference_start, r2.reference_start)
            end = max(r1.reference_end, r2.reference_end)
            out.write(f"{chrom}\t{start}\t{end}\t{barcode}\t1\n")
            count_fragments += 1

bam.close()

print("==== 测试报告 ====")
print(f"总 reads: {count_total}")
print(f"通过过滤 reads: {count_passed}")
print(f"成功解析 barcode: {count_barcode}")
print(f"生成 fragment 条数: {count_fragments}")

# 排序
sorted_path = Path(sys.argv[2]) / f"{bam_path.stem}_fragments.sort.tsv"
subprocess.run(f"sort -k1,1 -k2,2n {out_path} > {sorted_path}", shell=True, check=True)

if os.path.exists(sorted_path):
    os.remove(out_path)
    print(f"已删除原始文件: {out_path}")

print(f"已生成排序文件: {sorted_path}")

bgzip_path = Path(sys.argv[2]) / f"{bam_path.stem}_fragments.sort.tsv.gz"
subprocess.run(f"bgzip -c {sorted_path} > {bgzip_path}", shell=True, check=True)

if os.path.exists(bgzip_path):
    os.remove(sorted_path)
    print(f"已删除原始文件: {sorted_path}")

print(f"已生成压缩文件: {bgzip_path}")