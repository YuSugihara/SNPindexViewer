#!/usr/bin/env python3
"""Build compact real-data rice demo bundles for SNPindexViewer from v3 outputs."""

import gzip
import json
import os
import shutil

BENCH = "/Volumes/Samsung_T5/temp/26-11-28_benchmark"
GFF_PATH = os.path.join(BENCH, "ref", "Oryza_sativa.IRGSP-1.0.60.gff3.gz")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEMOS_DIR = os.path.join(ROOT, "data", "demos")


def scrub_paths(obj, out_name):
    if isinstance(obj, dict):
        return {k: scrub_paths(v, out_name) for k, v in obj.items()}
    if isinstance(obj, list):
        return [scrub_paths(v, out_name) for v in obj]
    if isinstance(obj, str):
        obj = obj.replace(BENCH + "/" + out_name + "/", "")
        obj = obj.replace(BENCH + "/" + out_name, out_name)
        obj = obj.replace(BENCH + "/ref/", "")
        obj = obj.replace(BENCH + "/", "")
        return obj
    return obj


def extract_gff_region(gff_gz, out_gff, target_chrom, start_bp, end_bp):
    kept_types = {"gene", "mRNA", "transcript", "exon", "CDS", "five_prime_UTR", "three_prime_UTR"}
    lines_out = ["##gff-version 3\n"]
    gene_count = 0
    with gzip.open(gff_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 9:
                continue
            if parts[0] != target_chrom or parts[2] not in kept_types:
                continue
            s = int(parts[3])
            e = int(parts[4])
            if e < start_bp or s > end_bp:
                continue
            lines_out.append(line if line.endswith("\n") else line + "\n")
            if parts[2] == "gene":
                gene_count += 1
    with gzip.open(out_gff, "wt", encoding="utf-8", compresslevel=6) as out:
        out.writelines(lines_out)
    os.chmod(out_gff, 0o644)
    return gene_count, os.path.getsize(out_gff)


def copy_scrubbed_json(src, dst, out_name):
    with open(src, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    data = scrub_paths(data, out_name)
    with open(dst, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2)


def build_mutmap_demo():
    src_name = "out_v3_mutmap_hit1917_pl1"
    src_dir = os.path.join(BENCH, src_name)
    dst_dir = os.path.join(DEMOS_DIR, "mutmap_hit1917_pl1")
    os.makedirs(dst_dir, exist_ok=True)

    copy_scrubbed_json(os.path.join(src_dir, "summary.json"), os.path.join(dst_dir, "summary.json"), src_name)
    copy_scrubbed_json(os.path.join(src_dir, "qc", "qc_metrics.json"), os.path.join(dst_dir, "qc_metrics.json"), src_name)
    shutil.copy2(os.path.join(src_dir, "tables", "sliding_window.tsv"), os.path.join(dst_dir, "sliding_window.tsv"))
    shutil.copy2(os.path.join(src_dir, "tables", "snp_index.tsv"), os.path.join(dst_dir, "snp_index.tsv"))
    shutil.copy2(os.path.join(src_dir, "candidates", "candidate_regions.tsv"), os.path.join(dst_dir, "candidate_regions.tsv"))
    shutil.copy2(os.path.join(src_dir, "candidates", "candidate_variants.tsv"), os.path.join(dst_dir, "candidate_variants.tsv"))
    n_genes, gff_bytes = extract_gff_region(GFF_PATH, os.path.join(dst_dir, "genes_peak.gff3.gz"), "10", 17_000_000, 23_500_000)
    for fn in os.listdir(dst_dir):
        os.chmod(os.path.join(dst_dir, fn), 0o644)
    print(f"mutmap_hit1917_pl1: extracted {n_genes} Chr 10 genes ({gff_bytes / 1024:.1f} KB)")


def build_qtlseq_demo():
    src_name = "out_v3_qtlseq_nor_hit_ril"
    src_dir = os.path.join(BENCH, src_name)
    dst_dir = os.path.join(DEMOS_DIR, "qtlseq_nor_hit_ril")
    os.makedirs(dst_dir, exist_ok=True)

    copy_scrubbed_json(os.path.join(src_dir, "summary.json"), os.path.join(dst_dir, "summary.json"), src_name)
    copy_scrubbed_json(os.path.join(src_dir, "qc", "qc_metrics.json"), os.path.join(dst_dir, "qc_metrics.json"), src_name)
    shutil.copy2(os.path.join(src_dir, "tables", "sliding_window.tsv"), os.path.join(dst_dir, "sliding_window.tsv"))
    shutil.copy2(os.path.join(src_dir, "candidates", "candidate_regions.tsv"), os.path.join(dst_dir, "candidate_regions.tsv"))

    # Keep all HIGH/MODERATE rows + top significant candidate variants up to 1500 rows
    cand_in = os.path.join(src_dir, "candidates", "candidate_variants.tsv")
    cand_out = os.path.join(dst_dir, "candidate_variants.tsv")
    kept_cand = []
    with open(cand_in, "r", encoding="utf-8") as fh:
        header = fh.readline()
        kept_cand.append(header)
        other_rows = 0
        for line in fh:
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 6:
                continue
            if cols[5] in ("HIGH", "MODERATE"):
                kept_cand.append(line)
            elif other_rows < 1200:
                kept_cand.append(line)
                other_rows += 1
    with open(cand_out, "w", encoding="utf-8") as fh:
        fh.writelines(kept_cand)

    # Stratified downsampling of snp_index.tsv:
    # Keep 100% of HIGH/MODERATE variants, every 3rd variant on Chr 6, every 12th elsewhere
    snp_in = os.path.join(src_dir, "tables", "snp_index.tsv")
    snp_out = os.path.join(dst_dir, "snp_index.tsv")
    kept_snp = []
    chr6_idx = 0
    other_idx = 0
    with open(snp_in, "r", encoding="utf-8") as fh:
        for line in fh:
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 10:
                continue
            impact = cols[3] if len(cols) >= 11 else ""
            if impact in ("HIGH", "MODERATE"):
                kept_snp.append(line)
            elif cols[0] == "6":
                chr6_idx += 1
                if chr6_idx % 3 == 0:
                    kept_snp.append(line)
            else:
                other_idx += 1
                if other_idx % 12 == 0:
                    kept_snp.append(line)
    with open(snp_out, "w", encoding="utf-8") as fh:
        fh.writelines(kept_snp)

    n_genes, gff_bytes = extract_gff_region(GFF_PATH, os.path.join(dst_dir, "genes_peak.gff3.gz"), "6", 1_400_000, 6_100_000)
    for fn in os.listdir(dst_dir):
        os.chmod(os.path.join(dst_dir, fn), 0o644)
    print(f"qtlseq_nor_hit_ril: kept {len(kept_snp)} variants, {len(kept_cand)-1} candidates, {n_genes} Chr 6 genes ({gff_bytes / 1024:.1f} KB)")


if __name__ == "__main__":
    build_mutmap_demo()
    build_qtlseq_demo()
