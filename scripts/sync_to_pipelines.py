#!/usr/bin/env python3
"""Sync minimal SNPindexViewer static bundle + report.py into MutMap and QTL-seq."""

import argparse
import os
import shutil
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
VIEWER_ROOT = os.path.dirname(SCRIPT_DIR)
sys.path.insert(0, SCRIPT_DIR)
from sync_static import sync as sync_static  # noqa: E402


def sync_target(target_pkg_dir):
    if not os.path.isdir(target_pkg_dir):
        raise FileNotFoundError(f"Target package directory not found: {target_pkg_dir}")
    dst = os.path.join(target_pkg_dir, "_viewer")
    if os.path.isdir(dst):
        shutil.rmtree(dst)
    os.makedirs(dst, exist_ok=True)

    with open(os.path.join(dst, "__init__.py"), "w", encoding="utf-8") as fh:
        fh.write(
            '"""Bundled minimal SNPindexViewer offline HTML report generator (synced from YuSugihara/SNPindexViewer)."""\n\n'
            "from .report import build_offline_html\n\n"
            '__all__ = ["build_offline_html"]\n'
        )
    shutil.copy2(
        os.path.join(VIEWER_ROOT, "snpindex_viewer", "report.py"),
        os.path.join(dst, "report.py"),
    )
    shutil.copytree(
        os.path.join(VIEWER_ROOT, "snpindex_viewer", "static"),
        os.path.join(dst, "static"),
    )
    print(f"Synced _viewer bundle into {dst}")


def main():
    parser = argparse.ArgumentParser(description="Sync SNPindexViewer _viewer bundle to MutMap and QTL-seq.")
    parser.add_argument(
        "--mutmap",
        default="/Users/sugihara/Documents/bioinformatics/software/MutMap/mutmap",
        help="Path to mutmap Python package directory.",
    )
    parser.add_argument(
        "--qtlseq",
        default="/Users/sugihara/Documents/bioinformatics/software/QTL-seq/qtlseq",
        help="Path to qtlseq Python package directory.",
    )
    args = parser.parse_args()

    sync_static()
    sync_target(args.mutmap)
    sync_target(args.qtlseq)


if __name__ == "__main__":
    main()
