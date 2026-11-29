#!/usr/bin/env python3
"""Sync static web assets into snpindex_viewer/static/ for self-contained wheel builds."""

import os
import shutil

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DST = os.path.join(ROOT, "snpindex_viewer", "static")

SINGLE_FILES = (
    "index.html",
    "favicon.svg",
)

DIR_ALLOWLIST = {
    "css": ("style.css",),
    "js": (
        "analysis.js",
        "app.js",
        "exporter.js",
        "gene_track.js",
        "genome_view.js",
        "parser.js",
        "qc_view.js",
        "table_view.js",
    ),
    "vendor": ("fflate.min.js", "fflate.LICENSE.txt"),
}


def sync():
    if os.path.isdir(DST):
        shutil.rmtree(DST)
    os.makedirs(DST, exist_ok=True)
    for rel in SINGLE_FILES:
        src = os.path.join(ROOT, rel)
        dst = os.path.join(DST, rel)
        shutil.copy2(src, dst)
    for subdir, names in DIR_ALLOWLIST.items():
        dst_sub = os.path.join(DST, subdir)
        os.makedirs(dst_sub, exist_ok=True)
        for name in names:
            shutil.copy2(os.path.join(ROOT, subdir, name), os.path.join(dst_sub, name))
    print(f"Synced static assets into {DST}")


if __name__ == "__main__":
    sync()
