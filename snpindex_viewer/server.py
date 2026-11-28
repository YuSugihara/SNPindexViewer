"""Pure-stdlib ThreadingHTTPServer serving SNPindexViewer UI, local output files, and GFF3 regions."""

import functools
import gzip
from http import HTTPStatus
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
import os
import re
import threading
import urllib.parse

WHITELIST_FILES = (
    "summary.json",
    "qc/qc_metrics.json",
    "qc_metrics.json",
    "tables/sliding_window.tsv",
    "tables/snp_index.tsv",
    "candidates/candidate_regions.tsv",
    "candidates/candidate_variants.tsv",
    "sliding_window.tsv",
    "snp_index.tsv",
)
MAX_GFF_RETURN = 500
_GTF_ATTR_RE = re.compile(r'(\w+)\s+"([^"]+)"')
_PREFIX_RE = re.compile(r"^(?:gene|transcript|mRNA|CDS|exon):", re.IGNORECASE)


def _clean_id(val):
    return _PREFIX_RE.sub("", val or "").strip()


def _parse_attrs(attr_str):
    out = {}
    if not attr_str:
        return out
    if "=" in attr_str:
        for part in attr_str.split(";"):
            if "=" in part:
                k, v = part.split("=", 1)
                out[k.strip()] = v.strip()
    else:
        for m in _GTF_ATTR_RE.finditer(attr_str):
            out[m.group(1)] = m.group(2)
    return out


class LazyGffIndex:
    """Thread-safe lazy parser and per-chromosome region index for GFF3/GTF files."""

    def __init__(self, gff_path):
        self.gff_path = gff_path
        self._lock = threading.Lock()
        self._genes_by_chr = None

    def _ensure_loaded(self):
        with self._lock:
            if self._genes_by_chr is not None:
                return
            genes_by_chr = {}
            gene_by_id = {}
            tx_to_gene = {}
            exons_pending = []

            opener = gzip.open if self.gff_path.endswith(".gz") else open
            with opener(self.gff_path, "rt", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if not line or line[0] == "#":
                        continue
                    cols = line.rstrip("\r\n").split("\t")
                    if len(cols) < 9:
                        continue
                    ftype = cols[2]
                    if ftype not in ("gene", "mRNA", "transcript", "exon", "CDS"):
                        continue
                    try:
                        start = int(cols[3])
                        end = int(cols[4])
                    except ValueError:
                        continue
                    chrom = cols[0]
                    strand = cols[6] if cols[6] in ("+", "-") else "."
                    attrs = _parse_attrs(cols[8])

                    if ftype == "gene":
                        raw_id = attrs.get("ID") or attrs.get("gene_id") or f"{chrom}:{start}-{end}"
                        cid = _clean_id(raw_id)
                        name = _clean_id(attrs.get("Name") or attrs.get("gene_name") or attrs.get("gene") or cid)
                        g = {
                            "id": cid,
                            "name": name,
                            "chrom": chrom,
                            "start": start,
                            "end": end,
                            "strand": strand,
                            "biotype": attrs.get("biotype") or attrs.get("gene_biotype") or "",
                            "exons": [],
                        }
                        gene_by_id[raw_id] = g
                        gene_by_id[cid] = g
                        genes_by_chr.setdefault(chrom, []).append(g)
                    elif ftype in ("mRNA", "transcript"):
                        tx_id = attrs.get("ID") or attrs.get("transcript_id")
                        parent_raw = (attrs.get("Parent") or attrs.get("gene_id") or "").split(",")[0]
                        if tx_id and parent_raw:
                            tx_to_gene[tx_id] = parent_raw
                            tx_to_gene[_clean_id(tx_id)] = _clean_id(parent_raw)
                    else:
                        exons_pending.append((chrom, ftype, start, end, strand, attrs))

            for chrom, ftype, start, end, strand, attrs in exons_pending:
                parents = (attrs.get("Parent") or attrs.get("transcript_id") or attrs.get("gene_id") or "").split(",")
                target = None
                for p_raw in parents:
                    p = p_raw.strip()
                    if not p:
                        continue
                    gid = tx_to_gene.get(p) or tx_to_gene.get(_clean_id(p)) or p
                    target = gene_by_id.get(gid) or gene_by_id.get(_clean_id(gid))
                    if target is not None:
                        break
                if target is None and attrs.get("gene_id"):
                    gid = _clean_id(attrs["gene_id"])
                    target = gene_by_id.get(gid)
                    if target is None:
                        target = {
                            "id": gid,
                            "name": _clean_id(attrs.get("gene_name") or gid),
                            "chrom": chrom,
                            "start": start,
                            "end": end,
                            "strand": strand,
                            "biotype": "",
                            "exons": [],
                        }
                        gene_by_id[gid] = target
                        genes_by_chr.setdefault(chrom, []).append(target)
                    else:
                        target["start"] = min(target["start"], start)
                        target["end"] = max(target["end"], end)
                if target is not None:
                    target["exons"].append({"start": start, "end": end, "type": ftype})

            for arr in genes_by_chr.values():
                arr.sort(key=lambda g: (g["start"], g["end"]))
                for g in arr:
                    g["exons"].sort(key=lambda e: (e["start"], e["end"]))
            self._genes_by_chr = genes_by_chr

    def query(self, chrom, start, end):
        self._ensure_loaded()
        matches = [g for g in self._genes_by_chr.get(chrom, []) if g["end"] >= start and g["start"] <= end]
        truncated = len(matches) > MAX_GFF_RETURN
        return {
            "chrom": chrom,
            "start": start,
            "end": end,
            "total": len(matches),
            "truncated": truncated,
            "genes": matches[:MAX_GFF_RETURN],
        }


def resolve_static_root():
    """Locate directory containing index.html and js/css/vendor static assets."""
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    repo_root = os.path.dirname(pkg_dir)
    if os.path.isfile(os.path.join(repo_root, "index.html")):
        return repo_root
    if os.path.isfile(os.path.join(pkg_dir, "static", "index.html")):
        return os.path.join(pkg_dir, "static")
    raise FileNotFoundError("Could not locate SNPindexViewer static web assets (index.html).")


def resolve_gff_path(out_dir, explicit_gff=None):
    """Return explicit GFF path or readable GFF path recorded inside summary.json."""
    if explicit_gff and os.path.isfile(explicit_gff):
        return os.path.abspath(explicit_gff)
    if out_dir:
        summary_path = os.path.join(out_dir, "summary.json")
        if os.path.isfile(summary_path):
            try:
                with open(summary_path, "r", encoding="utf-8") as fh:
                    summary = json.load(fh)
                cand = (summary.get("parameters") or {}).get("gff")
                if cand and os.path.isfile(cand):
                    return os.path.abspath(cand)
            except (OSError, ValueError):
                pass
    return None


def build_manifest(out_dir, gff_path=None):
    """Inspect out_dir and build /api/manifest JSON payload."""
    if not out_dir or not os.path.isdir(out_dir):
        return {"mode": "web", "files": [], "hasGff": False, "gffName": None}

    files = []
    for rel in WHITELIST_FILES:
        full = os.path.join(out_dir, rel)
        if os.path.isfile(full):
            files.append(rel)

    tool = "mutmap"
    summary_path = os.path.join(out_dir, "summary.json")
    if os.path.isfile(summary_path):
        try:
            with open(summary_path, "r", encoding="utf-8") as fh:
                s = json.load(fh)
            if s.get("tool"):
                tool = str(s["tool"]).lower()
        except (OSError, ValueError):
            pass

    resolved_gff = resolve_gff_path(out_dir, gff_path)
    return {
        "mode": "local",
        "name": os.path.basename(os.path.abspath(out_dir)),
        "tool": tool,
        "files": files,
        "hasGff": bool(resolved_gff),
        "gffName": os.path.basename(resolved_gff) if resolved_gff else None,
    }


def create_server(out_dir=None, gff_path=None, host="127.0.0.1", port=8765):
    """Create a ThreadingHTTPServer bound to host:port serving SNPindexViewer."""
    static_root = resolve_static_root()
    out_abs = os.path.abspath(out_dir) if out_dir else None
    resolved_gff = resolve_gff_path(out_abs, gff_path)
    gff_index = LazyGffIndex(resolved_gff) if resolved_gff else None

    class ViewerHandler(SimpleHTTPRequestHandler):
        def _send_json(self, payload, status=HTTPStatus.OK):
            body = json.dumps(payload).encode("utf-8")
            self.send_response(status)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self):
            parsed = urllib.parse.urlparse(self.path)
            path = parsed.path

            if path == "/api/manifest":
                self._send_json(build_manifest(out_abs, resolved_gff))
                return

            if path.startswith("/api/files/"):
                if not out_abs:
                    self.send_error(HTTPStatus.NOT_FOUND, "No local output directory loaded")
                    return
                rel = urllib.parse.unquote(path[len("/api/files/"):]).lstrip("/")
                if rel not in WHITELIST_FILES:
                    self.send_error(HTTPStatus.FORBIDDEN, "File path not whitelisted")
                    return
                candidate = os.path.abspath(os.path.join(out_abs, rel))
                if not candidate.startswith(out_abs + os.sep) or not os.path.isfile(candidate):
                    self.send_error(HTTPStatus.NOT_FOUND, "Output file not found")
                    return
                ctype = "application/json; charset=utf-8" if rel.endswith(".json") else "text/tab-separated-values; charset=utf-8"
                with open(candidate, "rb") as fh:
                    data = fh.read()
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", ctype)
                self.send_header("Content-Length", str(len(data)))
                self.end_headers()
                self.wfile.write(data)
                return

            if path == "/api/gff":
                if gff_index is None:
                    self._send_json({"error": "No GFF3/GTF file available"}, status=HTTPStatus.NOT_FOUND)
                    return
                qs = urllib.parse.parse_qs(parsed.query)
                chrom = (qs.get("chrom") or [""])[0]
                try:
                    start = int((qs.get("start") or ["1"])[0])
                    end = int((qs.get("end") or ["1000000"])[0])
                except ValueError:
                    self._send_json({"error": "Invalid start/end parameters"}, status=HTTPStatus.BAD_REQUEST)
                    return
                self._send_json(gff_index.query(chrom, start, end))
                return

            super().do_GET()

        def log_message(self, format, *args):
            pass

    handler = functools.partial(ViewerHandler, directory=static_root)
    return ThreadingHTTPServer((host, port), handler)
