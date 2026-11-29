"""Unit tests for SNPindexViewer local server and GFF3 region index."""

import base64
import gzip
import http.client
import json
import os
import re
import tempfile
import threading
import unittest
import urllib.error
import urllib.request

from snpindex_viewer import report as report_module
from snpindex_viewer.cli import main as viewer_cli_main
from snpindex_viewer.report import build_offline_html, scrub_local_paths
from snpindex_viewer.server import LazyGffIndex, build_manifest, create_server, resolve_gff_path, resolve_static_root


class TestLocalServer(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.out_dir = os.path.join(self.tmpdir.name, "run_out")
        os.makedirs(os.path.join(self.out_dir, "tables"))
        os.makedirs(os.path.join(self.out_dir, "qc"))
        os.makedirs(os.path.join(self.out_dir, "candidates"))

        self.gff_path = os.path.join(self.tmpdir.name, "genes.gff3.gz")
        with gzip.open(self.gff_path, "wt", encoding="utf-8") as fh:
            fh.write("##gff-version 3\n")
            fh.write("10\tRAP\tgene\t1000\t3500\t.\t+\t.\tID=gene:Os10g01;Name=CAO\n")
            fh.write("10\tRAP\tmRNA\t1000\t3500\t.\t+\t.\tID=tx:Os10t01;Parent=gene:Os10g01\n")
            fh.write("10\tRAP\texon\t1000\t1500\t.\t+\t.\tParent=tx:Os10t01\n")
            fh.write("10\tRAP\tCDS\t1100\t1500\t.\t+\t0\tParent=tx:Os10t01\n")
            fh.write("10\tRAP\texon\t2500\t3500\t.\t+\t.\tParent=tx:Os10t01\n")
            fh.write("1\tRAP\tgene\t5000\t6000\t.\t-\t.\tID=gene:Os01g01;Name=OTHER\n")

        with open(os.path.join(self.out_dir, "summary.json"), "w") as fh:
            json.dump({"tool": "mutmap", "version": "3.0.0", "parameters": {"gff": self.gff_path}}, fh)
        with open(os.path.join(self.out_dir, "tables", "snp_index.tsv"), "w") as fh:
            fh.write("10\t1200\tsnp\tHIGH\t16\t0.8125\t0.7500\t1.0000\n")
        with open(os.path.join(self.out_dir, "secret.txt"), "w") as fh:
            fh.write("not_whitelisted")

        self.server = create_server(out_dir=self.out_dir, host="127.0.0.1", port=0)
        self.port = self.server.server_address[1]
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()

    def tearDown(self):
        self.server.shutdown()
        self.server.server_close()
        self.tmpdir.cleanup()

    def test_manifest_and_whitelisted_files(self):
        m = build_manifest(self.out_dir)
        self.assertEqual(m["mode"], "local")
        self.assertEqual(m["tool"], "mutmap")
        self.assertTrue(m["hasGff"])
        self.assertIn("tables/snp_index.tsv", m["files"])

        with urllib.request.urlopen(f"http://127.0.0.1:{self.port}/api/manifest") as resp:
            payload = json.loads(resp.read().decode("utf-8"))
        self.assertEqual(payload["name"], "run_out")

        with urllib.request.urlopen(f"http://127.0.0.1:{self.port}/api/files/tables/snp_index.tsv") as resp:
            tsv = resp.read().decode("utf-8")
        self.assertIn("1200", tsv)

    def test_blocks_non_whitelisted_and_traversal(self):
        for bad_path in ("/api/files/secret.txt", "/api/files/../secret.txt", "/api/files/%2e%2e/secret.txt"):
            with self.assertRaises(urllib.error.HTTPError) as ctx:
                urllib.request.urlopen(f"http://127.0.0.1:{self.port}{bad_path}")
            self.assertIn(ctx.exception.code, (403, 404))

    def test_gff_region_query(self):
        with urllib.request.urlopen(f"http://127.0.0.1:{self.port}/api/gff?chrom=10&start=900&end=4000") as resp:
            data = json.loads(resp.read().decode("utf-8"))
        self.assertEqual(data["total"], 1)
        self.assertEqual(data["genes"][0]["name"], "CAO")
        self.assertEqual(len(data["genes"][0]["exons"]), 3)
        self.assertFalse(data["truncated"])

    def test_security_host_csp_and_static_allowlist(self):
        static_root = resolve_static_root()
        self.assertTrue(os.path.isfile(os.path.join(static_root, "index.html")))

        with urllib.request.urlopen(f"http://127.0.0.1:{self.port}/") as resp:
            self.assertEqual(resp.status, 200)
            csp = resp.headers.get("Content-Security-Policy", "")
            self.assertIn("script-src 'self'", csp)
            self.assertEqual(resp.headers.get("X-Content-Type-Options"), "nosniff")

        conn = http.client.HTTPConnection("127.0.0.1", self.port)
        conn.request("GET", "/api/manifest", headers={"Host": "attacker.example"})
        r_host = conn.getresponse()
        r_host.read()
        conn.close()
        self.assertEqual(r_host.status, 403)

        for blocked in ("/tests/test_server.py", "/.git/HEAD", "/scripts/build_demos.py", "/css/", "/js/"):
            with self.assertRaises(urllib.error.HTTPError) as ctx:
                urllib.request.urlopen(f"http://127.0.0.1:{self.port}{blocked}")
            self.assertIn(ctx.exception.code, (403, 404))

        # do_HEAD enforces Host check and returns 501 on valid Host
        c_head_bad = http.client.HTTPConnection("127.0.0.1", self.port)
        c_head_bad.request("HEAD", "/js/app.js", headers={"Host": "attacker.example"})
        self.assertEqual(c_head_bad.getresponse().status, 403)
        c_head_bad.close()

        c_head_ok = http.client.HTTPConnection("127.0.0.1", self.port)
        c_head_ok.request("HEAD", "/js/app.js", headers={"Host": f"127.0.0.1:{self.port}"})
        self.assertEqual(c_head_ok.getresponse().status, 501)
        c_head_ok.close()

    def test_symlink_escape_invalid_gff_and_truncation(self):
        outside = os.path.join(self.tmpdir.name, "outside_secret.txt")
        with open(outside, "w") as fh:
            fh.write("top_secret_data")

        sym_tsv = os.path.join(self.out_dir, "tables", "snp_index.tsv")
        os.remove(sym_tsv)
        os.symlink(outside, sym_tsv)
        m_sym = build_manifest(self.out_dir)
        self.assertNotIn("tables/snp_index.tsv", m_sym["files"])
        with self.assertRaises(urllib.error.HTTPError) as ctx:
            urllib.request.urlopen(f"http://127.0.0.1:{self.port}/api/files/tables/snp_index.tsv")
        self.assertEqual(ctx.exception.code, 403)

        bad_out = os.path.join(self.tmpdir.name, "bad_gff_run")
        os.makedirs(bad_out)
        with open(os.path.join(bad_out, "summary.json"), "w") as fh:
            json.dump({"parameters": {"gff": outside}}, fh)
        self.assertIsNone(resolve_gff_path(bad_out))

        many_gff = os.path.join(self.tmpdir.name, "many.gff3")
        with open(many_gff, "w") as fh:
            fh.write("##gff-version 3\n")
            for idx in range(520):
                s = 100 + idx * 10
                fh.write(f"1\t.\tgene\t{s}\t{s + 5}\t.\t+\t.\tID=g{idx};Name=G{idx}\n")
        srv_many = create_server(out_dir=self.out_dir, gff_path=many_gff, host="127.0.0.1", port=0)
        port_many = srv_many.server_address[1]
        t = threading.Thread(target=srv_many.serve_forever, daemon=True)
        t.start()
        try:
            with urllib.request.urlopen(f"http://127.0.0.1:{port_many}/api/gff?chrom=1&start=1&end=100000") as resp:
                gdata = json.loads(resp.read().decode("utf-8"))
            self.assertTrue(gdata["truncated"])
            self.assertEqual(gdata["total"], 520)
            self.assertEqual(len(gdata["genes"]), 500)
        finally:
            srv_many.shutdown()
            srv_many.server_close()

    def test_build_offline_html_and_cli_export(self):
        with open(os.path.join(self.out_dir, "summary.json"), "w") as fh:
            json.dump(
                {
                    "tool": "mutmap",
                    "version": "3.0.0",
                    "parameters": {
                        "out": self.out_dir,
                        "gff": self.gff_path,
                        "ref": "/Users/alice/work/ref.fa",
                        "window": 100,
                        "step": 20,
                    },
                    "parameters_resolved": {
                        "window": 100,
                        "step": 20,
                        "min_depth": 4,
                        "max_depth": 50,
                        "min_contig_len": 0,
                    },
                    "reproducible_command": "mutmap -r /Users/alice/work/ref.fa -o /Users/alice/work/run_out",
                    "candidate_regions": [{"CHROM": "10", "START": 1000, "END": 2000, "SIGNIFICANCE": "p99", "PEAK_SNPINDEX": 1.0}],
                },
                fh,
            )

        self.assertEqual(scrub_local_paths("/Users/alice/work/ref.fa"), "ref.fa")
        self.assertEqual(scrub_local_paths("/Users/sugihara/out"), "out")
        self.assertEqual(scrub_local_paths("/home/sugihara/run1"), "run1")
        self.assertEqual(scrub_local_paths("/gpfs/home/u1234/run1"), "run1")
        cmd_scrubbed = scrub_local_paths({
            "reproducible_command": "mutplot -v '/Users/yu sugihara/My Project/out/vcf/mutmap.vcf.gz' -o /Users/sugihara/out"
        })["reproducible_command"]
        self.assertNotIn("sugihara", cmd_scrubbed)
        self.assertIn("mutmap.vcf.gz", cmd_scrubbed)
        self.assertIn("out", cmd_scrubbed)

        out_html = build_offline_html(self.out_dir, gff_path=self.gff_path)
        self.assertTrue(os.path.isfile(out_html))
        with open(out_html, "r", encoding="utf-8") as fh:
            html = fh.read()
        self.assertIn('<script id="snpindex-embedded-data" type="application/x-gzip+base64">', html)
        self.assertNotIn("/Users/alice/", html)
        self.assertNotIn("Content-Security-Policy", html.split("</head>", 1)[0])

        m = re.search(r'<script id="snpindex-embedded-data"[^>]*>([^<]+)</script>', html)
        self.assertIsNotNone(m)
        payload = json.loads(gzip.decompress(base64.b64decode(m.group(1))).decode("utf-8"))
        self.assertEqual(payload["dataset"]["tool"], "mutmap")
        self.assertEqual(payload["dataset"]["gffSource"], "genes.gff3.gz")
        self.assertEqual(payload["ui"]["selectedChrom"], "10")
        self.assertIn("variantsCompact", payload["dataset"])
        self.assertNotIn("variants", payload["dataset"])
        self.assertEqual(len(payload["dataset"]["variantsCompact"]), 1)
        self.assertEqual(payload["dataset"]["variantsCompact"][0][1], 1200)
        chroms_with_genes = {pair[0] for pair in payload["dataset"]["genesCompact"]}
        self.assertEqual(chroms_with_genes, {"1", "10"})

        with self.assertRaises(ValueError):
            build_offline_html(self.out_dir, gff_path=self.gff_path, max_json_bytes=100)

        cli_html = os.path.join(self.tmpdir.name, "cli_report.html")
        viewer_cli_main([self.out_dir, "--gff", self.gff_path, "--export-html", cli_html])
        self.assertTrue(os.path.isfile(cli_html) and os.path.getsize(cli_html) > 10000)

    def test_gff_robustness_edge_cases(self):
        robust_gff = os.path.join(self.tmpdir.name, "robust.gff")
        with open(robust_gff, "w", encoding="utf-8") as fh:
            fh.write(
                "##gff-version 3\n"
                "chr1\tAUGUSTUS\tgene\t10\t90\t.\t+\t.\tg1\n"
                "chr1\tAUGUSTUS\ttranscript\t10\t90\t.\t+\t.\tg1.t1\n"
                'chr1\tAUGUSTUS\texon\t10\t90\t.\t+\t.\tgene_id "g1"; transcript_id "g1.t1"; product "NAD(P)=H"; gene_name "AtGene";\n'
                "chr1\tEnsembl\tncRNA_gene\t200\t300\t.\t+\t.\tID=gene:G_nc;Name=LNC%3B1\n"
                "chr1\tEnsembl\tlnc_RNA\t200\t300\t.\t+\t.\tID=tx_nc;Parent=gene:G_nc\n"
                "chr1\tEnsembl\texon\t200\t300\t.\t+\t.\tParent=tx_nc\n"
                "chr1\tTAIR\tprotein_coding_gene\t320\t380\t.\t+\t.\tID=gene:AT1G01;Name=PCG1\n"
                "chr1\tTAIR\tmRNA\t320\t380\t.\t+\t.\tID=tx_at;Parent=gene:AT1G01\n"
                "chr1\tTAIR\texon\t320\t380\t.\t+\t.\tParent=tx_at\n"
                "##FASTA\n"
                ">chr1\n"
                "chr1\tBAD\tgene\t400\t500\t.\t+\t.\tID=Ignored\n"
            )
        rep = report_module.parse_gff_file(robust_gff)
        c1 = rep.get("chr1", [])
        self.assertEqual([(g["id"], g["name"], len(g["exons"])) for g in c1], [("g1", "AtGene", 1), ("G_nc", "LNC;1", 1), ("AT1G01", "PCG1", 1)])
        lazy = LazyGffIndex(robust_gff)
        q = lazy.query("chr1", 1, 1000)
        self.assertEqual([(g["id"], g["name"], len(g["exons"])) for g in q["genes"]], [("g1", "AtGene", 1), ("G_nc", "LNC;1", 1), ("AT1G01", "PCG1", 1)])


if __name__ == "__main__":
    unittest.main()
