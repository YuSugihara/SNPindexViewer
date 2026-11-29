#!/usr/bin/env node
"use strict";

const assert = require("assert");
const fs = require("fs");
const path = require("path");

const root = path.resolve(__dirname, "..");

global.window = global;
global.document = { documentElement: {} };
global.fflate = require(path.join(root, "vendor/fflate.min.js"));
global.getComputedStyle = () => ({ getPropertyValue: () => "#222222" });

require(path.join(root, "js/parser.js"));
require(path.join(root, "js/analysis.js"));
require(path.join(root, "js/genome_view.js"));
require(path.join(root, "js/gene_track.js"));
require(path.join(root, "js/table_view.js"));
require(path.join(root, "js/qc_view.js"));
require(path.join(root, "js/exporter.js"));

const { Utils, Parser, Analysis, GenomeView, TableView, QcView, Exporter } = global.SNPindexViewer;

function makeMockContainer() {
  return {
    innerHTML: "",
    textContent: "",
    querySelectorAll() { return []; },
    querySelector() { return null; },
  };
}

function loadDemoMap(name) {
  const dir = path.join(root, "data/demos", name);
  const map = new Map();
  for (const fn of fs.readdirSync(dir)) {
    const full = path.join(dir, fn);
    if (fs.statSync(full).isFile()) {
      map.set(fn, new Uint8Array(fs.readFileSync(full)));
    }
  }
  return map;
}

// 1. H2: HTML injection / XSS protections
(function testHtmlInjection() {
  assert.strictEqual(Utils.escHtml('<script>"\'&'), "&lt;script&gt;&quot;&#39;&amp;");
  assert.strictEqual(Utils.safeImpact('HIGH" onmouseover="alert(1)'), "");
  assert.strictEqual(Utils.safeImpact("HIGH"), "HIGH");

  const xssStr = '<img src=x onerror="alert(1)">';
  const badAttr = 'HIGH" onmouseover="alert(1)';
  const qcBox = makeMockContainer();
  const dummyAnalysis = { allWindows: [], intervals: [{ isP99: true }] };
  const craftedDataset = {
    tool: "qtlseq",
    name: "crafted",
    chroms: ["1"],
    variants: [{ chrom: xssStr, pos: 100, variant: "snp", impact: badAttr, bulk1Depth: 20, bulk2Depth: 20, delta: 0.9, p95: 0.5, p99: 0.7 }],
    hasImpact: true,
    summary: {
      tool: "qtlseq",
      parameters_requested: { window: xssStr },
      parameters_resolved: { window: xssStr },
      auto_parameter_reasons: { window: xssStr },
      reproducible_command: `qtlplot -v ${xssStr}`,
      filter_summary: {
        total_vcf_records: 10,
        kept_variants: 5,
        kept_snps: 4,
        kept_indels: 1,
        discard_reasons: { parent2_mismatch: 3 },
      },
    },
    qc: {
      diagnostics: { status: xssStr, warnings: [{ message: xssStr }] },
      fastq: [{ mode: xssStr, sample_id: xssStr, before_reads: 100, after_reads: 90, retention_rate: 0.9, after_q30_rate: 0.9, after_read1_mean_len: xssStr, est_trimmed_coverage: xssStr }],
      bam: { b1: { label: xssStr, total_reads: 100, properly_paired_rate: 0.9, duplicate_rate: 0.05, mean_depth: xssStr, depth_median_covered: xssStr, depth_p5: xssStr, depth_p95: xssStr, covered_pct: xssStr, mean_mapq: xssStr } },
    },
  };
  QcView.renderQcPanel(qcBox, craftedDataset, dummyAnalysis);
  assert(!qcBox.innerHTML.includes("<img src=x"), "QC panel failed to escape XSS");
  assert(qcBox.innerHTML.includes("Other"), "Low: parent2_mismatch should appear in Other breakdown");

  const candBox = makeMockContainer();
  TableView.renderCandidateList(
    candBox, null, null,
    [{ chrom: xssStr, pos: 120, variant: "snp", impact: badAttr, depth: 20, bulk1Depth: 20, bulk2Depth: 20, delta: 0.8, p95: 0.5, p99: 0.7, ref: "A", alt: "G", gene: xssStr, effect: xssStr, hgvsP: "" }],
    craftedDataset, { page: 0 },
  );
  assert(!candBox.innerHTML.includes('onmouseover="alert(1)"'), "Candidate list allowed attribute breakout");
  assert(!candBox.innerHTML.includes("<img src=x"), "Candidate list failed to escape gene/chrom");

  const peakBox = makeMockContainer();
  TableView.renderPeaks(peakBox, [{ chrom: xssStr, start: 1, end: 1000, peakPos: 500, peakVal: 0.8, isP99: true, highMod: 1, p99Snps: 2 }], craftedDataset);
  assert(!peakBox.innerHTML.includes("<img src=x"), "Peaks failed to escape chrom");
})();

// 2. H3: MutMap+ recognition, two-sided y-axis & dual negative/positive peaks
(function testMutMapPlus() {
  const snpLines = [];
  for (let i = 0; i < 15; i++) {
    snpLines.push(`chr1\t${100000 + i * 20000}\tsnp\tHIGH\t30\t0.60\t0.45\t0.67`);
    snpLines.push(`chr2\t${100000 + i * 20000}\tsnp\tHIGH\t30\t-0.60\t-0.45\t-0.77`);
  }
  const map = new Map([
    ["summary.json", Buffer.from(JSON.stringify({ tool: "mutmap+", version: "3.0.0", parameters: { mutmap_plus: true }, parameters_resolved: { min_depth: 4, max_depth: 100, window: 500, step: 50, min_contig_len: 0 } }))],
    ["snp_index.tsv", Buffer.from(snpLines.join("\n") + "\n")],
  ]);
  const ds = Parser.parseFileMap(map, "mmplus");
  assert.strictEqual(ds.tool, "mutmap_plus");

  const meta = GenomeView.getMetricMeta(ds, "delta");
  assert.strictEqual(meta.twoSided, true);
  assert(meta.yMin < -1.0 && meta.yMax > 1.0, `Expected [-1, 1] scale, got [${meta.yMin}, ${meta.yMax}]`);

  const res = Analysis.runAnalysis(ds, {
    windowKb: 500, stepKb: 50, minDepth: 4, maxDepth: 100, includeIndels: false, impactFilter: "ALL",
  });
  const chrs = new Set(res.intervals.map((iv) => iv.chrom));
  assert(chrs.has("chr1") && chrs.has("chr2"), `Expected both chr1 (+0.67) and chr2 (-0.77) peaks, got ${[...chrs]}`);
  assert.strictEqual(TableView.isVariantSig(ds.variants[1], ds, "p99"), true);
})();

// 3. M2: Python parity on rebuilt demos + small >=20 variant fixture
(function testPythonParity() {
  const mmMap = loadDemoMap("mutmap_hit1917_pl1");
  const mmDs = Parser.parseFileMap(mmMap, "mutmap_hit1917_pl1");
  const mmAnalysis = Analysis.runAnalysis(mmDs, {
    windowKb: mmDs.defaults.windowKb,
    stepKb: mmDs.defaults.stepKb,
    minDepth: mmDs.defaults.minDepth,
    maxDepth: mmDs.defaults.maxDepth,
    includeIndels: mmDs.defaults.includeIndels,
    impactFilter: "ALL",
  });
  const mmPyRegs = fs.readFileSync(path.join(root, "data/demos/mutmap_hit1917_pl1/candidate_regions.tsv"), "utf8")
    .trim().split(/\r?\n/).slice(1).map((l) => l.split("\t"));
  assert.strictEqual(mmAnalysis.intervals.length, mmPyRegs.length, "MutMap region count mismatch");
  for (let i = 0; i < mmPyRegs.length; i++) {
    const py = mmPyRegs[i];
    const js = mmAnalysis.intervals[i];
    assert.strictEqual(js.chrom, py[0]);
    assert.strictEqual(js.start, Number(py[1]));
    const expectedEnd = Math.min(Number(py[2]), mmDs.chromLengths[js.chrom]);
    assert.strictEqual(js.end, expectedEnd);
    assert.strictEqual(js.peakPos, Number(py[4]));
    assert.strictEqual(js.isP99 ? "p99" : "p95", py[8]);
    assert.strictEqual(js.p95Snps, Number(py[9]));
    assert.strictEqual(js.p99Snps, Number(py[10]));
    assert.strictEqual(js.highMod, Number(py[11]));
  }
  for (let i = 1; i < mmAnalysis.intervals.length; i++) {
    const prev = mmAnalysis.intervals[i - 1], cur = mmAnalysis.intervals[i];
    if (prev.chrom === cur.chrom) assert(cur.start > prev.end || prev.start > cur.end, "JS intervals overlap");
  }

  // Small >= 20 variants guard parity (1-SNP spike must NOT be reported)
  const smallLines = [];
  for (let i = 0; i < 24; i++) {
    smallLines.push(`Chr01\t${100000 + i * 350000}\tsnp\tLOW\t20\t0.85\t0.65\t0.25`);
  }
  smallLines.push(`Chr01\t10000000\tsnp\tHIGH\t20\t0.85\t0.65\t1.00`);
  const smallDs = Parser.parseFileMap(new Map([["snp_index.tsv", Buffer.from(smallLines.join("\n"))]]), "small");
  const smallRes = Analysis.runAnalysis(smallDs, {
    windowKb: 1000, stepKb: 500, minDepth: 4, maxDepth: 50, includeIndels: false, impactFilter: "ALL",
  });
  assert.strictEqual(smallRes.intervals.length, 0, "1-SNP spike should be filtered by >=20 variant guard");
})();

// 4. M8 & Low: Export schema/CSV quoting/scrubLocalPaths + SVG clipPath + SNP/indel key collision
(function testExportsAndLow() {
  assert.strictEqual(Exporter.formatCell("-0.7700", ","), "-0.7700");
  assert.strictEqual(Exporter.formatCell("=1+1", ","), "'=1+1");
  assert.strictEqual(Exporter.formatCell('a,"b"', ","), '"a,""b"""');

  const mmMap = loadDemoMap("mutmap_hit1917_pl1");
  const mmDs = Parser.parseFileMap(mmMap, "mutmap_hit1917_pl1");
  const tsv = Exporter.buildFilteredDelimitedText(mmDs, [mmDs.variants[0]], "\t");
  const header = tsv.split("\n")[0];
  assert(header.includes("HGVS_C\tHGVS_P\tDEPTH\tSNPINDEX\tP95\tP99\tSIGNIFICANCE\tCULTIVAR_GT"));

  const unannDs = { tool: "mutmap", name: "u" };
  const unannRow = Exporter.buildFilteredDelimitedText(unannDs, [{
    chrom: "1", pos: 10, variant: "snp", ref: "A", alt: "G", impact: null, effect: "", gene: "", hgvsC: "", hgvsP: "",
    depth: 10, snpIndex: 0.9, p95: 0.7, p99: 0.8, cultivarGt: "0/0",
  }], "\t").trim().split("\n")[1].split("\t");
  assert.strictEqual(unannRow[5], "", "Unannotated impact must be empty string, not MODIFIER");

  const localDs = {
    tool: "mutmap",
    version: "3.0.0",
    name: "p",
    summary: {
      reproducible_command: "mutplot -v /Users/alice/run/vcf/mutmap.vcf.gz -r '/Users/yu sugihara/My Project/ref.fa' -o /gpfs/home/u1234/run1",
      parameters: { ref: "/Users/alice/run/ref/ref.fa", gff: "/home/sugihara/genes.gff3", out: "/Users/sugihara/out" },
    },
    qc: { path: "/Users/alice/secret_dir/file.tsv" },
    variants: [],
    chroms: ["1"],
    primaryChroms: ["1"],
    otherChroms: [],
    chromLengths: { "1": 1000 },
    hasImpact: false,
    defaults: {},
    gffSource: null,
    genesByChr: new Map(),
  };
  const payloadObj = Exporter.buildOfflinePayload(localDs, { selectedChrom: "1" });
  const payloadStr = JSON.stringify(payloadObj);
  assert(!payloadStr.includes("/Users/"), `Local /Users/ path leaked: ${payloadStr}`);
  assert(!payloadStr.includes("sugihara"), `Username leaked: ${payloadStr}`);
  assert(!payloadStr.includes("u1234"), `Cluster user leaked: ${payloadStr}`);
  assert.strictEqual(payloadObj.dataset.summary.parameters.out, "out");
  assert.strictEqual(payloadObj.dataset.summary.parameters.gff, "genes.gff3");

  // Strict > tie boundary check (M-1 parity)
  assert.strictEqual(Analysis.runAnalysis({
    tool: "mutmap",
    chroms: ["chr1"],
    chromLengths: { chr1: 100000 },
    variants: [{ chrom: "chr1", pos: 1000, variant: "snp", impact: "LOW", depth: 20, snpIndex: 0.75, delta: 0.75, p95: 0.75, p99: 0.85 }],
  }, { windowKb: 100, stepKb: 20, minDepth: 4, maxDepth: 100, includeIndels: false, impactFilter: "ALL" }).intervals.length, 0);
  assert.strictEqual(TableView.isVariantSig({ snpIndex: 0.75, p95: 0.75, p99: 0.85 }, { tool: "mutmap" }, "p95"), false);
  assert.strictEqual(TableView.isVariantSig({ snpIndex: 0.7501, p95: 0.75, p99: 0.85 }, { tool: "mutmap" }, "p95"), true);

  // Compact variant serialization round-trip (M-2)
  const sampleVars = [
    { chrom: "chr1", pos: 100, variant: "snp", impact: "HIGH", bulk1Depth: 20, bulk2Depth: 30, depth: 25, p99: 0.7, p95: 0.55, bulk1Idx: 0.1, bulk2Idx: 0.9, delta: 0.8, snpIndex: 0.8, ref: "A", alt: "G", effect: "stop_gained", gene: "G1", hgvsC: "c.10A>G", hgvsP: "p.Trp4*", cultivarGt: "0/0" },
    { chrom: "chr2", pos: 250, variant: "indel", impact: "MODIFIER", bulk1Depth: 18, bulk2Depth: 22, depth: 20, p99: 0.65, p95: 0.5, bulk1Idx: 0.4, bulk2Idx: 0.5, delta: 0.1, snpIndex: 0.1, ref: "", alt: "", effect: "", gene: "", hgvsC: "", hgvsP: "", cultivarGt: "" },
  ];
  const decodedVars = Parser.decodeVariantsCompact(Parser.encodeVariantsCompact(sampleVars, "qtlseq", ["chr1", "chr2"]), "qtlseq", ["chr1", "chr2"]);
  assert.deepStrictEqual(decodedVars, sampleVars);

  // Low: SVG clipPath
  const mmAnalysis = Analysis.runAnalysis(mmDs, {
    windowKb: mmDs.defaults.windowKb, stepKb: mmDs.defaults.stepKb,
    minDepth: mmDs.defaults.minDepth, maxDepth: mmDs.defaults.maxDepth,
    includeIndels: false, impactFilter: "ALL",
  });
  const chrSvg = GenomeView.buildChrSvg(mmDs, mmAnalysis, { selectedChrom: "10", theme: "light", showRawPoints: true, showWindowCurve: true, showCi: true });
  const ovSvg = GenomeView.buildOverviewSvg(mmDs, mmAnalysis, { selectedChrom: "10", theme: "light" });
  assert(chrSvg.includes("<clipPath id="), "Chr SVG missing clipPath");
  assert(ovSvg.includes("<clipPath id="), "Overview SVG missing clipPath");

  // Legend HIGH / MOD toggle suppression in SVG exports
  const impDs = {
    tool: "mutmap",
    name: "imp",
    chroms: ["chr1"],
    primaryChroms: ["chr1"],
    otherChroms: [],
    chromLengths: { chr1: 200000 },
    hasImpact: true,
    defaults: { windowKb: 100, stepKb: 20, minDepth: 4, maxDepth: 100, includeIndels: false },
    variants: [
      { chrom: "chr1", pos: 10000, variant: "snp", impact: "HIGH", depth: 20, snpIndex: 0.9, delta: 0.9, p95: 0.7, p99: 0.8 },
      { chrom: "chr1", pos: 20000, variant: "snp", impact: "MODERATE", depth: 20, snpIndex: 0.8, delta: 0.8, p95: 0.7, p99: 0.8 },
      { chrom: "chr1", pos: 30000, variant: "snp", impact: "LOW", depth: 20, snpIndex: 0.5, delta: 0.5, p95: 0.7, p99: 0.8 },
    ],
  };
  const impAnalysis = Analysis.runAnalysis(impDs, {
    windowKb: 100, stepKb: 20, minDepth: 4, maxDepth: 100, includeIndels: false, impactFilter: "ALL",
  });
  const highMarker = `stroke="${GenomeView.PALETTE.high}"`;
  const modMarker = `stroke="${GenomeView.PALETTE.moderate}" stroke-width="1.5"`;
  const impBoth = GenomeView.buildChrSvg(impDs, impAnalysis, { selectedChrom: "chr1", theme: "light", showHigh: true, showModerate: true });
  assert(impBoth.includes(highMarker), "Chr SVG missing default HIGH marker");
  assert(impBoth.includes(modMarker), "Chr SVG missing default MOD marker");
  const impNoMod = GenomeView.buildChrSvg(impDs, impAnalysis, { selectedChrom: "chr1", theme: "light", showHigh: true, showModerate: false });
  assert(impNoMod.includes(highMarker), "Chr SVG suppressed HIGH unexpectedly");
  assert(!impNoMod.includes(modMarker), "Chr SVG failed to suppress MOD marker");
  const impNoHigh = GenomeView.buildChrSvg(impDs, impAnalysis, { selectedChrom: "chr1", theme: "light", showHigh: false, showModerate: true });
  assert(!impNoHigh.includes(highMarker), "Chr SVG failed to suppress HIGH marker");
  assert(impNoHigh.includes(modMarker), "Chr SVG suppressed MOD unexpectedly");
  const ovNoHigh = GenomeView.buildOverviewSvg(impDs, impAnalysis, { selectedChrom: "chr1", theme: "light", showHigh: false });
  assert(!ovNoHigh.includes(highMarker), "Overview SVG failed to suppress HIGH marker");

  // Low: SNP and indel at same position do not collide
  const colDs = Parser.parseFileMap(new Map([
    ["snp_index.tsv", Buffer.from("chr1\t100\tsnp\t30\t0.70\t0.80\t0.90\nchr1\t100\tindel\t30\t0.70\t0.80\t0.90\n")],
    ["candidate_variants.tsv", Buffer.from(
      "CHROM\tPOSI\tVARIANT\tREF\tALT\tIMPACT\tEFFECT\tGENE\n"
      + "chr1\t100\tsnp\tA\tG\tHIGH\tstop_gained\tG1\n"
      + "chr1\t100\tindel\tAT\tA\tMODERATE\tframeshift\tG1\n"
    )],
  ]), "col");
  assert.strictEqual(colDs.variants[0].ref, "A");
  assert.strictEqual(colDs.variants[0].alt, "G");
  assert.strictEqual(colDs.variants[0].impact, "HIGH");
  assert.strictEqual(colDs.variants[1].ref, "AT");
  assert.strictEqual(colDs.variants[1].alt, "A");
  assert.strictEqual(colDs.variants[1].impact, "MODERATE");

  // Lossless compact gene encoding/decoding round-trip
  const origGenes = new Map([
    ["chr1", [
      {
        id: "g1",
        name: "GeneA",
        chrom: "chr1",
        start: 1000,
        end: 2500,
        strand: "+",
        biotype: "protein_coding",
        exons: [
          { start: 1000, end: 1300, type: "exon" },
          { start: 1100, end: 1300, type: "CDS" },
        ],
      },
      {
        id: "g2",
        name: "g2",
        chrom: "chr1",
        start: 5000,
        end: 5800,
        strand: "-",
        biotype: "",
        exons: [{ start: 5000, end: 5800, type: "exon" }],
      },
    ]],
    ["chr2", [
      {
        id: "g3",
        name: "Unstranded",
        chrom: "chr2",
        start: 200,
        end: 450,
        strand: ".",
        biotype: "lncRNA",
        exons: [],
      },
    ]],
  ]);
  const compact = Parser.encodeGenesCompact(origGenes);
  const restored = Parser.decodeGenesCompact(compact);
  assert.deepStrictEqual(Array.from(restored.entries()), Array.from(origGenes.entries()));
  const roundTripDs = Parser.fromSerializable(JSON.parse(JSON.stringify(Parser.toSerializable({
    tool: "mutmap",
    version: "3.0.0",
    name: "rt",
    summary: null,
    qc: null,
    variants: [],
    chroms: ["chr1", "chr2"],
    primaryChroms: ["chr1", "chr2"],
    otherChroms: [],
    chromLengths: { chr1: 10000, chr2: 1000 },
    hasImpact: false,
    defaults: {},
    gffSource: "genes.gff3",
    genesByChr: origGenes,
  }))));
  assert.deepStrictEqual(Array.from(roundTripDs.genesByChr.entries()), Array.from(origGenes.entries()));

  // Depth histogram & per-sample depth range SVG visualization tests
  const mutHistDs = {
    tool: "mutmap",
    name: "hist_mut",
    chroms: ["chr1"],
    primaryChroms: ["chr1"],
    otherChroms: [],
    chromLengths: { chr1: 100000 },
    hasImpact: false,
    defaults: { windowKb: 50, stepKb: 10, minDepth: 6, maxDepth: 40, includeIndels: false },
    variants: [
      { chrom: "chr1", pos: 100, variant: "snp", depth: 4 },
      { chrom: "chr1", pos: 200, variant: "snp", depth: 10 },
      { chrom: "chr1", pos: 300, variant: "snp", depth: 15 },
      { chrom: "chr1", pos: 400, variant: "indel", depth: 12 },
    ],
  };
  const mutHistSnp = QcView.buildDepthHistogramSvg(mutHistDs, { minDepth: 6, maxDepth: 40, includeIndels: false }, { compact: true });
  assert.strictEqual(mutHistSnp.total, 3);
  assert.strictEqual(mutHistSnp.kept, 2);
  assert(mutHistSnp.svg.includes("d=6") && mutHistSnp.svg.includes("D=40"), "MutMap histogram missing threshold labels");
  const mutHistWithIndel = QcView.buildDepthHistogramSvg(mutHistDs, { minDepth: 6, maxDepth: 40, includeIndels: true }, { compact: true });
  assert.strictEqual(mutHistWithIndel.total, 4);
  assert.strictEqual(mutHistWithIndel.kept, 3);

  const qtlHistDs = {
    tool: "qtlseq",
    name: "hist_qtl",
    chroms: ["chr1"],
    primaryChroms: ["chr1"],
    otherChroms: [],
    chromLengths: { chr1: 100000 },
    hasImpact: false,
    defaults: { windowKb: 50, stepKb: 10, minDepth: 4, maxDepth: 50, includeIndels: false },
    summary: { parameters_resolved: { min_depth: 4, max_depth: 50 } },
    qc: {
      variant: {
        depths: {
          parent: { p5: 3, p25: 6, median: 10, p75: 14, p95: 20, p99: 26 },
          bulk1: { p5: 4, p25: 6, median: 8, p75: 11, p95: 16, p99: 20 },
          bulk2: { p5: 15, p25: 26, median: 35, p75: 44, p95: 58, p99: 70 },
        },
      },
    },
    variants: [
      { chrom: "chr1", pos: 100, variant: "snp", bulk1Depth: 8, bulk2Depth: 35 },
      { chrom: "chr1", pos: 200, variant: "snp", bulk1Depth: 7, bulk2Depth: 60 },
      { chrom: "chr1", pos: 300, variant: "snp", bulk1Depth: 3, bulk2Depth: 32 },
      { chrom: "chr1", pos: 400, variant: "snp", bulk1Depth: 9, bulk2Depth: 40 },
    ],
  };
  const qtlHist = QcView.buildDepthHistogramSvg(qtlHistDs, { minDepth: 4, maxDepth: 50, includeIndels: false }, { compact: false });
  assert.strictEqual(qtlHist.total, 4);
  assert.strictEqual(qtlHist.kept, 2, "QTL-seq depth filter must require both bulk1 and bulk2 inside [minDepth, maxDepth]");
  assert(qtlHist.svg.includes("#56B4E9") && qtlHist.svg.includes("#E69F00"), "QTL-seq histogram missing Bulk 1 / Bulk 2 colors");
  const qtlTight = QcView.buildDepthHistogramSvg(qtlHistDs, { minDepth: 15, maxDepth: 50, includeIndels: false }, { compact: true });
  assert.strictEqual(qtlTight.kept, 0);
  assert.strictEqual(qtlTight.isLowRetention, true);

  const rangeSvg = QcView.buildSampleDepthRangeSvg(qtlHistDs, { minDepth: 4, maxDepth: 50 });
  assert(rangeSvg && rangeSvg.includes("Parent 1") && rangeSvg.includes("Bulk 1") && rangeSvg.includes("Bulk 2"), "Sample depth range SVG missing sample labels");
  assert(rangeSvg.includes("d=4") && rangeSvg.includes("D=50"), "Sample depth range SVG missing threshold markers");

  const qcBox = makeMockContainer();
  QcView.renderQcPanel(qcBox, qtlHistDs, { allWindows: [], intervals: [] }, { minDepth: 4, maxDepth: 50, includeIndels: false });
  assert(qcBox.innerHTML.includes("Depth Distribution &amp; Filter Thresholds"), "QC panel missing Depth card");
  assert(qcBox.innerHTML.includes("depth-range-svg") && qcBox.innerHTML.includes("depth-hist-svg"), "QC panel missing depth SVGs");

  // Robust GFF3/GTF parsing: quoted '=', bare AUGUSTUS IDs, lnc_RNA/ncRNA_gene, URL decode, ##FASTA stop
  const gffRobustText = [
    "##gff-version 3",
    "chr1\tAUGUSTUS\tgene\t100\t300\t.\t+\t.\tg1",
    "chr1\tAUGUSTUS\ttranscript\t100\t300\t.\t+\t.\tg1.t1",
    'chr1\tAUGUSTUS\texon\t100\t300\t.\t+\t.\tgene_id "g1"; transcript_id "g1.t1"; product "A=B"; gene_name "AtGene";',
    "chr1\tEnsembl\tncRNA_gene\t500\t700\t.\t+\t.\tID=gene:G_lnc;Name=LNC%3B1",
    "chr1\tEnsembl\tlnc_RNA\t500\t700\t.\t+\t.\tID=tx_lnc;Parent=gene:G_lnc",
    "chr1\tEnsembl\texon\t500\t700\t.\t+\t.\tParent=tx_lnc",
    "##FASTA",
    ">chr1",
    "chr1\tBAD\tgene\t900\t950\t.\t+\t.\tID=ShouldStop",
  ].join("\n");
  const parsedRobust = Parser.parseGffText(gffRobustText, null);
  const c1Genes = parsedRobust.get("chr1") || [];
  assert.strictEqual(c1Genes.length, 2, "Expected 2 genes (stopped before ##FASTA, no duplicate bare ID)");
  assert.strictEqual(c1Genes[0].id, "g1");
  assert.strictEqual(c1Genes[0].name, "AtGene");
  assert.strictEqual(c1Genes[0].exons.length, 1);
  assert.strictEqual(c1Genes[1].id, "G_lnc");
  assert.strictEqual(c1Genes[1].name, "LNC;1");
  assert.strictEqual(c1Genes[1].exons.length, 1);
})();

console.log("ALL_VIEWER_NODE_TESTS_OK");
