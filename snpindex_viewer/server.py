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
_GTF_ATTR_RE = re.compile(r'([A-Za-z_][A-Za-z0-9_.-]*)\s+(?:"([^"]*)"|([^;\s"]+))')
_GFF3_ATTR_START_RE = re.compile(r"^\s*[A-Za-z_][A-Za-z0-9_.-]*=")
_PREFIX_RE = re.compile(r"^(?:gene|transcript|mRNA|CDS|exon):", re.IGNORECASE)
_GENE_FTYPES = frozenset({"gene", "ncrna_gene", "pseudogene", "protein_coding_gene", "transposable_element_gene"})
_TX_FTYPES = frozenset({
    "mrna", "transcript", "lnc_rna", "ncrna", "trna", "rrna",
    "snorna", "snrna", "mirna", "primary_transcript", "pseudogenic_transcript", "mrna_te_gene",
})
_EXON_FTYPES = frozenset({"exon", "cds"})
_VALID_GFF_EXTS = (
    ".gff", ".gff3", ".gtf",
    ".gff.gz", ".gff3.gz", ".gtf.gz",
    ".gff.bgz", ".gff3.bgz", ".gtf.bgz",
)
CSP_HEADER = (
    "default-src 'self'; "
    "script-src 'self'; "
    "style-src 'self' 'unsafe-inline'; "
    "img-src 'self' data: blob:; "
    "object-src 'none'; "
    "base-uri 'none'; "
    "frame-ancestors 'none'"
)
STATIC_ALLOWLIST = {
    "/": ("index.html", "text/html; charset=utf-8"),
    "/index.html": ("index.html", "text/html; charset=utf-8"),
    "/favicon.svg": ("favicon.svg", "image/svg+xml"),
    "/css/style.css": ("css/style.css", "text/css; charset=utf-8"),
    "/js/parser.js": ("js/parser.js", "application/javascript; charset=utf-8"),
    "/js/analysis.js": ("js/analysis.js", "application/javascript; charset=utf-8"),
    "/js/genome_view.js": ("js/genome_view.js", "application/javascript; charset=utf-8"),
    "/js/gene_track.js": ("js/gene_track.js", "application/javascript; charset=utf-8"),
    "/js/table_view.js": ("js/table_view.js", "application/javascript; charset=utf-8"),
    "/js/qc_view.js": ("js/qc_view.js", "application/javascript; charset=utf-8"),
    "/js/exporter.js": ("js/exporter.js", "application/javascript; charset=utf-8"),
    "/js/app.js": ("js/app.js", "application/javascript; charset=utf-8"),
    "/vendor/fflate.min.js": ("vendor/fflate.min.js", "application/javascript; charset=utf-8"),
    "/vendor/fflate.LICENSE.txt": ("vendor/fflate.LICENSE.txt", "text/plain; charset=utf-8"),
}
DEMO_NAMES = ("mutmap_hit1917_pl1", "qtlseq_nor_hit_ril")
DEMO_FILES = {
    "summary.json": "application/json; charset=utf-8",
    "qc_metrics.json": "application/json; charset=utf-8",
    "sliding_window.tsv": "text/tab-separated-values; charset=utf-8",
    "snp_index.tsv": "text/tab-separated-values; charset=utf-8",
    "candidate_regions.tsv": "text/tab-separated-values; charset=utf-8",
    "candidate_variants.tsv": "text/tab-separated-values; charset=utf-8",
    "genes_peak.gff3.gz": "application/gzip",
}


def _clean_id(val):
    return _PREFIX_RE.sub("", val or "").strip()


def _parse_attrs(attr_str):
    out = {}
    if not attr_str:
        return out
    if _GFF3_ATTR_START_RE.match(attr_str.lstrip()):
        for part in attr_str.split(";"):
            if "=" in part:
                k, v = part.split("=", 1)
                out[k.strip()] = urllib.parse.unquote(v.strip())
    else:
        for m in _GTF_ATTR_RE.finditer(attr_str):
            val = m.group(2) if m.group(2) is not None else m.group(3)
            out[m.group(1)] = val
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
                    if line.startswith("##FASTA"):
                        break
                    if not line or line[0] == "#":
                        continue
                    cols = line.rstrip("\r\n").split("\t")
                    if len(cols) < 9:
                        continue
                    ftype = cols[2]
                    fl = ftype.lower()
                    if fl not in _GENE_FTYPES and fl not in _TX_FTYPES and fl not in _EXON_FTYPES:
                        continue
                    try:
                        start = int(cols[3])
                        end = int(cols[4])
                    except ValueError:
                        continue
                    chrom = cols[0]
                    strand = cols[6] if cols[6] in ("+", "-") else "."
                    raw_attr = cols[8].strip()
                    attrs = _parse_attrs(cols[8])
                    bare_id = raw_attr if (not attrs and raw_attr and not any(c in raw_attr for c in ' \t;="')) else None

                    if fl in _GENE_FTYPES:
                        raw_id = attrs.get("ID") or attrs.get("gene_id") or bare_id or f"{chrom}:{start}-{end}"
                        cid = _clean_id(raw_id)
                        name = _clean_id(attrs.get("Name") or attrs.get("gene_name") or attrs.get("gene") or cid)
                        g = {
                            "id": cid,
                            "name": name,
                            "chrom": chrom,
                            "start": start,
                            "end": end,
                            "strand": strand,
                            "biotype": attrs.get("biotype") or attrs.get("gene_biotype") or attrs.get("gene_type") or "",
                            "exons": [],
                        }
                        gene_by_id[raw_id] = g
                        gene_by_id[cid] = g
                        genes_by_chr.setdefault(chrom, []).append(g)
                    elif fl in _TX_FTYPES:
                        tx_id = attrs.get("ID") or attrs.get("transcript_id") or bare_id
                        parent_raw = (attrs.get("Parent") or attrs.get("gene_id") or "").split(",")[0].strip()
                        if tx_id and parent_raw:
                            tx_to_gene[tx_id] = parent_raw
                            tx_to_gene[_clean_id(tx_id)] = _clean_id(parent_raw)
                    else:
                        norm_type = "CDS" if fl == "cds" else "exon"
                        parent_str = attrs.get("Parent") or attrs.get("transcript_id") or attrs.get("gene_id") or ""
                        gene_id_str = attrs.get("gene_id") or ""
                        gene_name_str = attrs.get("gene_name") or attrs.get("gene") or ""
                        biotype_str = attrs.get("gene_biotype") or attrs.get("gene_type") or ""
                        exons_pending.append((chrom, norm_type, start, end, strand, parent_str, gene_id_str, gene_name_str, biotype_str))

            for chrom, ftype, start, end, strand, parent_str, gene_id_str, gene_name_str, biotype_str in exons_pending:
                parents = parent_str.split(",") if parent_str else ()
                target = None
                for p_raw in parents:
                    p = p_raw.strip()
                    if not p:
                        continue
                    gid = tx_to_gene.get(p) or tx_to_gene.get(_clean_id(p)) or p
                    target = gene_by_id.get(gid) or gene_by_id.get(_clean_id(gid))
                    if target is not None:
                        break
                if target is None and gene_id_str:
                    gid = _clean_id(gene_id_str)
                    target = gene_by_id.get(gid)
                    if target is None:
                        target = {
                            "id": gid,
                            "name": _clean_id(gene_name_str or gid),
                            "chrom": chrom,
                            "start": start,
                            "end": end,
                            "strand": strand,
                            "biotype": biotype_str,
                            "exons": [],
                        }
                        gene_by_id[gid] = target
                        genes_by_chr.setdefault(chrom, []).append(target)
                    else:
                        target["start"] = min(target["start"], start)
                        target["end"] = max(target["end"], end)
                if target is not None:
                    cand_name = _clean_id(gene_name_str) if gene_name_str else ""
                    if cand_name and target["name"] == target["id"]:
                        target["name"] = cand_name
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


def _is_within(root_real, cand_real):
    try:
        return os.path.commonpath([root_real, cand_real]) == root_real
    except ValueError:
        return False


def _has_gff_ext(path):
    return str(path or "").lower().endswith(_VALID_GFF_EXTS)


def _extract_host_only(host_header):
    if not host_header:
        return ""
    h = host_header.strip()
    if h.startswith("["):
        end = h.find("]")
        if end != -1:
            return h[1:end].lower()
    if ":" in h:
        return h.rsplit(":", 1)[0].lower()
    return h.lower()


def resolve_static_root():
    """Locate bundled snpindex_viewer/static directory or dev repository static root."""
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    pkg_static = os.path.join(pkg_dir, "static")
    if os.path.isfile(os.path.join(pkg_static, "index.html")):
        return pkg_static
    repo_root = os.path.dirname(pkg_dir)
    if (
        os.path.isfile(os.path.join(repo_root, "index.html"))
        and os.path.isfile(os.path.join(repo_root, "pyproject.toml"))
    ):
        return repo_root
    raise FileNotFoundError("Could not locate SNPindexViewer static web assets (index.html).")


def resolve_gff_path(out_dir, explicit_gff=None):
    """Return explicit GFF path or validated GFF path recorded inside summary.json."""
    if explicit_gff and os.path.isfile(explicit_gff):
        return os.path.realpath(explicit_gff)
    if out_dir:
        out_real = os.path.realpath(out_dir)
        summary_path = os.path.realpath(os.path.join(out_real, "summary.json"))
        if _is_within(out_real, summary_path) and os.path.isfile(summary_path):
            try:
                with open(summary_path, "r", encoding="utf-8") as fh:
                    summary = json.load(fh)
                cand = (summary.get("parameters") or {}).get("gff")
                if cand and _has_gff_ext(cand):
                    cand_real = os.path.realpath(cand)
                    if _has_gff_ext(cand_real) and os.path.isfile(cand_real):
                        return cand_real
            except (OSError, ValueError):
                pass
    return None


def build_manifest(out_dir, gff_path=None):
    """Inspect out_dir and build /api/manifest JSON payload."""
    if not out_dir or not os.path.isdir(out_dir):
        return {"mode": "web", "files": [], "hasGff": False, "gffName": None}

    out_real = os.path.realpath(out_dir)
    files = []
    for rel in WHITELIST_FILES:
        cand_real = os.path.realpath(os.path.join(out_real, rel))
        if _is_within(out_real, cand_real) and os.path.isfile(cand_real):
            files.append(rel)

    tool = "mutmap"
    summary_real = os.path.realpath(os.path.join(out_real, "summary.json"))
    if _is_within(out_real, summary_real) and os.path.isfile(summary_real):
        try:
            with open(summary_real, "r", encoding="utf-8") as fh:
                s = json.load(fh)
            if s.get("tool"):
                tool = str(s["tool"]).lower()
        except (OSError, ValueError):
            pass

    resolved_gff = resolve_gff_path(out_real, gff_path)
    return {
        "mode": "local",
        "name": os.path.basename(out_real),
        "tool": tool,
        "files": files,
        "hasGff": bool(resolved_gff),
        "gffName": os.path.basename(resolved_gff) if resolved_gff else None,
    }


def create_server(out_dir=None, gff_path=None, host="127.0.0.1", port=8765):
    """Create a ThreadingHTTPServer bound to host:port serving SNPindexViewer."""
    static_root = os.path.realpath(resolve_static_root())
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    repo_root = os.path.dirname(pkg_dir)
    demo_root = os.path.realpath(os.path.join(repo_root, "data", "demos"))
    if not os.path.isdir(demo_root):
        demo_root = None

    out_real = os.path.realpath(out_dir) if out_dir else None
    resolved_gff = resolve_gff_path(out_real, gff_path)
    gff_index = LazyGffIndex(resolved_gff) if resolved_gff else None

    if host in ("127.0.0.1", "localhost", "::1"):
        allowed_hosts = {"127.0.0.1", "localhost", "::1"}
    elif host in ("0.0.0.0", "::", ""):
        allowed_hosts = None
    else:
        allowed_hosts = {host.lower(), "127.0.0.1", "localhost"}

    class ViewerHandler(SimpleHTTPRequestHandler):
        def _check_host(self):
            if allowed_hosts is None:
                return True
            req_host = _extract_host_only(self.headers.get("Host"))
            if not req_host or req_host not in allowed_hosts:
                self.send_error(HTTPStatus.FORBIDDEN, "Forbidden Host header")
                return False
            return True

        def _send_bytes(self, data, content_type, status=HTTPStatus.OK, is_html=False):
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(data)))
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Cache-Control", "no-store")
            if is_html:
                self.send_header("Content-Security-Policy", CSP_HEADER)
            self.end_headers()
            self.wfile.write(data)

        def _send_json(self, payload, status=HTTPStatus.OK):
            body = json.dumps(payload).encode("utf-8")
            self._send_bytes(body, "application/json; charset=utf-8", status=status)

        def list_directory(self, path):
            self.send_error(HTTPStatus.FORBIDDEN, "Directory listings are disabled")
            return None

        def do_HEAD(self):
            if not self._check_host():
                return
            self.send_error(HTTPStatus.NOT_IMPLEMENTED, "Unsupported method ('HEAD')")

        def do_GET(self):
            if not self._check_host():
                return
            parsed = urllib.parse.urlparse(self.path)
            path = parsed.path

            if path == "/api/manifest":
                self._send_json(build_manifest(out_real, resolved_gff))
                return

            if path.startswith("/api/files/"):
                if not out_real:
                    self.send_error(HTTPStatus.NOT_FOUND, "No local output directory loaded")
                    return
                rel = urllib.parse.unquote(path[len("/api/files/"):]).lstrip("/")
                if rel not in WHITELIST_FILES:
                    self.send_error(HTTPStatus.FORBIDDEN, "File path not whitelisted")
                    return
                cand_abs = os.path.abspath(os.path.join(out_real, rel))
                cand_real = os.path.realpath(cand_abs)
                if not _is_within(out_real, cand_abs) or not _is_within(out_real, cand_real):
                    self.send_error(HTTPStatus.FORBIDDEN, "Path resolves outside output directory")
                    return
                if not os.path.isfile(cand_real):
                    self.send_error(HTTPStatus.NOT_FOUND, "Output file not found")
                    return
                ctype = "application/json; charset=utf-8" if rel.endswith(".json") else "text/tab-separated-values; charset=utf-8"
                with open(cand_real, "rb") as fh:
                    data = fh.read()
                self._send_bytes(data, ctype)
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

            if path in STATIC_ALLOWLIST:
                rel, ctype = STATIC_ALLOWLIST[path]
                cand_real = os.path.realpath(os.path.join(static_root, rel))
                if not _is_within(static_root, cand_real) or not os.path.isfile(cand_real):
                    self.send_error(HTTPStatus.NOT_FOUND, "Static asset not found")
                    return
                with open(cand_real, "rb") as fh:
                    data = fh.read()
                self._send_bytes(data, ctype, is_html=(ctype.startswith("text/html")))
                return

            if out_real is None and demo_root and path.startswith("/data/demos/"):
                parts = path[len("/data/demos/"):].split("/")
                if len(parts) == 2 and parts[0] in DEMO_NAMES and parts[1] in DEMO_FILES:
                    cand_real = os.path.realpath(os.path.join(demo_root, parts[0], parts[1]))
                    if _is_within(demo_root, cand_real) and os.path.isfile(cand_real):
                        with open(cand_real, "rb") as fh:
                            data = fh.read()
                        self._send_bytes(data, DEMO_FILES[parts[1]])
                        return

            self.send_error(HTTPStatus.NOT_FOUND, "Not found")

        def log_message(self, format, *args):
            pass

    handler = functools.partial(ViewerHandler, directory=static_root)
    return ThreadingHTTPServer((host, port), handler)
