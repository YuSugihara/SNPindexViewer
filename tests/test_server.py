"""Unit tests for SNPindexViewer local server and GFF3 region index."""

import gzip
import json
import os
import tempfile
import threading
import unittest
import urllib.error
import urllib.request

from snpindex_viewer.server import build_manifest, create_server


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


if __name__ == "__main__":
    unittest.main()
