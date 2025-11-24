#!/usr/bin/env python3
import os
import sys
import argparse
import pandas as pd
import pysam
import multiprocessing as mp
from pathlib import Path
from collections import defaultdict
import shutil


def load_mapping(metadata_file, groups, key_col="barcode"):
    """读取 metadata.tsv 并建立 barcode→target 映射
    
    Args:
        metadata_file: metadata文件路径
        key_col: 作为key的列索引或列名
        groups: 作为target的列索引列表或列名列表
    """
    df = pd.read_csv(metadata_file, sep="\t", header=0)
    
    key_series = df[key_col]
    target_series = df[groups].astype(str).apply('_'.join, axis=1)
    
    mapping = dict(zip(key_series, target_series))
    print(f"[INFO] Loaded {len(mapping)} unique mappings.")
    return mapping


def worker(ref_name, bam_file, mapping, outdir):
    """
    每个进程处理一个 reference（染色体）
    """
    tmp_subdir = Path(outdir) / f"chunk_{ref_name}"
    tmp_subdir.mkdir(parents=True, exist_ok=True)

    bam_in = pysam.AlignmentFile(bam_file, "rb")
    header = bam_in.header.to_dict()

    out_handles = {}

    for read in bam_in.fetch(ref_name):
        parts = read.query_name.split("_")
        if len(parts) < 2:
            continue
        sublib = parts[1]
        if sublib not in mapping:
            continue
        target = mapping[sublib]
        
        # 清理target名称，确保文件名安全
        safe_target = target.replace('/', '_').replace(' ', '_')

        out_path = tmp_subdir / f"{safe_target}.bam"
        if safe_target not in out_handles:
            out_handles[safe_target] = pysam.AlignmentFile(out_path, "wb", header=header)

        out_handles[safe_target].write(read)

    for h in out_handles.values():
        h.close()
    bam_in.close()

    print(f"[Worker {ref_name}] Finished {ref_name}, wrote {len(out_handles)} targets.")


def merge_outputs(outdir):
    """
    合并各个 chunk 目录下的 BAM（按染色体顺序）
    """
    chunk_dirs = sorted(Path(outdir).glob("chunk_*"))
    all_targets = defaultdict(list)

    # 收集 target → 所有 chunk 文件
    for chunk_dir in chunk_dirs:
        for bam_file in chunk_dir.glob("*.bam"):
            target = bam_file.stem
            all_targets[target].append(bam_file)

    merged_dir = Path(outdir) / "merged"
    merged_dir.mkdir(exist_ok=True)

    for target, files in all_targets.items():
        # 保持原 BAM 的染色体顺序合并
        files = sorted(files, key=lambda f: f.name)
        out_path = merged_dir / f"{target}.bam"

        with pysam.AlignmentFile(files[0], "rb") as first_bam:
            header = first_bam.header.to_dict()
            with pysam.AlignmentFile(out_path, "wb", header=header) as out_bam:
                for f in files:
                    with pysam.AlignmentFile(f, "rb") as bam_in:
                        for read in bam_in.fetch(until_eof=True):
                            out_bam.write(read)

        print(f"[Merge] {target}: merged {len(files)} chrom parts → {out_path}")

    print(f"[INFO] All targets merged into: {merged_dir}")


def main():
    parser = argparse.ArgumentParser(description="Split BAM by metadata target using multiprocessing (by chromosome).")
    parser.add_argument("--bam", required=True, help="Input BAM file path")
    parser.add_argument("--meta", required=True, help="Metadata TSV file (barcode-target mapping)")
    parser.add_argument("--keycol", default="barcode", help="Column name for barcode in metadata (default=barcode)")
    parser.add_argument("--group-by", help="Column names for target in metadata, comma-separated")
    parser.add_argument("--outdir", required=True, help="Output directory for split BAMs")
    parser.add_argument("--threads", type=int, default=4, help="Number of processes (default=4)")
    parser.add_argument("--merge", action="store_true", help="Merge all split BAM chunks after processing")

    args = parser.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    
    # 解析group-by参数，支持逗号分隔的多个列
    groups = [col.strip() for col in args.group_by.split(',')]
    
    mapping = load_mapping(args.meta, groups, args.keycol)

    with pysam.AlignmentFile(args.bam, "rb") as bam_in:
        references = bam_in.references

    print(f"[INFO] Found {len(references)} references (chromosomes).")
    print(f"[INFO] Launching up to {args.threads} workers...")

    pool = mp.Pool(args.threads)
    for ref in references:
        pool.apply_async(worker, args=(ref, args.bam, mapping, args.outdir))
    pool.close()
    pool.join()

    print("[INFO] All chromosomes processed.")
    if args.merge:
        merge_outputs(args.outdir)
        for d in Path(args.outdir).glob("chunk_*"):
            shutil.rmtree(d)
        src_dir = Path(args.outdir) / "merged"
        for item in src_dir.iterdir():
            shutil.move(str(item), Path(args.outdir) / item.name)
        os.rmdir(src_dir)
    print("Done.")

if __name__ == "__main__":
    main()
