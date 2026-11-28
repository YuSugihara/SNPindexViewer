/* Main application controller & UI wiring for SNPindexViewer */
(function (root) {
  "use strict";

  const { Parser, Analysis, GenomeView, GeneTrack, TableView, QcView, Exporter } = root.SNPindexViewer;
  const $ = (id) => document.getElementById(id);

  let dataset = null;
  let analysis = null;
  const state = {
    view: "explorer",
    selectedChrom: null,
    metric: "delta",
    windowKb: 1000,
    stepKb: 50,
    minDepth: 4,
    maxDepth: 50,
    includeIndels: false,
    impactFilter: "ALL",
    zoomRange: null,
    brush: null,
    selectedVariant: null,
    selectedGene: null,
    tab: "intervals",
    varSig: "p99",
    varTypeFilter: "ALL",
    syncZoom: false,
    search: "",
    sortKey: "pos",
    sortDir: "asc",
    page: 0,
  };

  function showToast(msg, isError) {
    const el = $("toast");
    if (!el) return;
    el.textContent = msg;
    el.hidden = false;
    el.classList.toggle("is-error", Boolean(isError));
    clearTimeout(el._timer);
    el._timer = setTimeout(() => { el.hidden = true; }, 3200);
  }

  function setStatus(msg, isError) {
    const el = $("loader-status");
    if (!el) return;
    if (!msg) {
      el.hidden = true;
      el.textContent = "";
      return;
    }
    el.hidden = false;
    el.textContent = msg;
    el.classList.toggle("is-error", Boolean(isError));
  }

  function fmtRange(range, chromLen) {
    if (!range) return `Full chromosome (0 – ${(chromLen / 1e6).toFixed(2)} Mb)`;
    const spanKb = ((range[1] - range[0]) / 1000).toFixed(1);
    return `${Math.round(range[0]).toLocaleString("en-US")} – ${Math.round(range[1]).toLocaleString("en-US")} bp (${spanKb} kb)`;
  }

  function esc(s) {
    return String(s ?? "").replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  }

  function updateInspector(v) {
    const el = $("variant-inspector");
    if (!el || !dataset) return;
    if (!v) {
      el.innerHTML = '<p class="muted small-note">Hover over points for live values, drag horizontally to brush-zoom, wheel to zoom, or click a variant / gene model to inspect.</p>';
      return;
    }
    const qtl = dataset.tool === "qtlseq";
    const isP99 = TableView.isVariantSig(v, dataset, "p99");
    const isP95 = TableView.isVariantSig(v, dataset, "p95");
    const sig = isP99 ? "p99" : (isP95 ? "p95" : "ns");
    const dpText = qtl ? `B1: ${v.bulk1Depth} / B2: ${v.bulk2Depth}` : `${v.depth}`;
    const idxRow = qtl
      ? `<div class="insp-row"><span>ΔSNP-index</span><strong class="mono">${v.delta.toFixed(4)}</strong></div>
         <div class="insp-row"><span>Bulk1 / Bulk2</span><span class="mono">${v.bulk1Idx.toFixed(4)} / ${v.bulk2Idx.toFixed(4)}</span></div>`
      : `<div class="insp-row"><span>SNP-index</span><strong class="mono">${v.snpIndex.toFixed(4)}</strong></div>`;

    el.innerHTML = `
      <div class="insp-row"><span>Locus</span><strong class="mono">${esc(v.chrom)}:${Number(v.pos).toLocaleString("en-US")}</strong></div>
      <div class="insp-row"><span>Type</span><strong>${esc(v.variant.toUpperCase())} <span class="sig-pill sig-${sig}">${sig}</span></strong></div>
      ${v.ref && v.alt ? `<div class="insp-row"><span>Alleles</span><strong class="mono">${esc(v.ref)} → ${esc(v.alt)}</strong></div>` : ""}
      ${v.cultivarGt ? `<div class="insp-row"><span>Cultivar GT</span><span class="mono">${esc(v.cultivarGt)}</span></div>` : ""}
      ${v.impact ? `<div class="insp-row"><span>Impact</span><strong class="impact-${esc(v.impact)}">${esc(v.impact)}</strong></div>` : ""}
      ${v.effect ? `<div class="insp-row"><span>Effect</span><span class="mono">${esc(v.effect)}</span></div>` : ""}
      ${v.gene ? `<div class="insp-row"><span>Gene</span><strong class="mono">${esc(v.gene)}</strong></div>` : ""}
      ${v.hgvsC || v.hgvsP ? `<div class="insp-row"><span>HGVS</span><span class="mono">${esc(v.hgvsC)} ${esc(v.hgvsP)}</span></div>` : ""}
      <div class="insp-row"><span>Depth</span><strong class="mono">${dpText}</strong></div>
      ${idxRow}
      <div class="insp-row"><span>p95 / p99</span><span class="mono">${v.p95.toFixed(4)} / ${v.p99.toFixed(4)}</span></div>
    `;
  }

  function updateGeneInspector(g) {
    const el = $("gene-inspector");
    if (!el || !dataset) return;
    if (!g) {
      el.hidden = true;
      el.innerHTML = "";
      return;
    }
    const overlap = (analysis ? analysis.filtered : []).filter(
      (v) => v.chrom === g.chrom && v.pos >= g.start && v.pos <= g.end && (v.impact === "HIGH" || v.impact === "MODERATE")
    );
    el.hidden = false;
    el.innerHTML = `
      <div class="insp-row"><span>Selected Gene</span><strong class="mono">${esc(g.name || g.id)}</strong></div>
      <div class="insp-row"><span>Gene ID</span><span class="mono">${esc(g.id)}</span></div>
      <div class="insp-row"><span>Coordinates</span><span class="mono">${esc(g.chrom)}:${Number(g.start).toLocaleString("en-US")}–${Number(g.end).toLocaleString("en-US")} (${esc(g.strand)})</span></div>
      <div class="insp-row"><span>Features</span><span class="mono">${(g.exons || []).length} exons/CDS</span></div>
      <div class="insp-row"><span>HIGH / MOD hits</span><strong>${overlap.length}</strong></div>
    `;
  }

  function renderTablesOnly() {
    if (!dataset || !analysis) return;
    $("badge-n-intervals").textContent = analysis.intervals.length;
    const rows = TableView.getVisibleVariants(analysis.filtered, dataset, state);
    $("badge-n-variants").textContent = rows.length;

    TableView.renderIntervals($("intervals-tbody"), analysis.intervals, dataset, (iv) => {
      state.selectedChrom = iv.chrom;
      $("chr-select").value = iv.chrom;
      const len = dataset.chromLengths[iv.chrom] || iv.end;
      const pad = Math.max(250_000, Math.round((iv.end - iv.start) * 0.25));
      state.zoomRange = [Math.max(0, iv.start - pad), Math.min(len, iv.end + pad)];
      renderPlotsOnly();
      renderTablesOnly();
    });

    TableView.renderVariantsTable(
      $("variants-tbody"), $("page-info"), $("var-count-label"), rows, dataset, state,
      (v) => {
        state.selectedVariant = v;
        state.selectedChrom = v.chrom;
        $("chr-select").value = v.chrom;
        const len = dataset.chromLengths[v.chrom] || v.pos + 50000;
        const half = Math.max(40_000, state.windowKb * 120);
        state.zoomRange = [Math.max(0, v.pos - half), Math.min(len, v.pos + half)];
        updateInspector(v);
        renderPlotsOnly();
        renderTablesOnly();
      }
    );
  }

  function renderPlotsOnly() {
    if (!dataset || !analysis) return;
    const len = dataset.chromLengths[state.selectedChrom] || 1;
    const metricLabel = GenomeView.getMetricMeta(dataset, state.metric).label;
    $("chr-explorer-title").textContent = `Chromosome Explorer — ${state.selectedChrom} (${metricLabel})`;
    $("zoom-range-badge").textContent = fmtRange(state.zoomRange, len);
    GenomeView.drawOverview($("overview-canvas"), dataset, analysis, state);
    GenomeView.drawChrExplorer($("chr-canvas"), $("chr-legend"), dataset, analysis, state);
    GeneTrack.drawGeneTrack($("gene-canvas"), $("gene-track-status"), dataset, analysis, state, renderGeneTrackOnly);
  }

  function renderGeneTrackOnly() {
    if (!dataset || !analysis) return;
    GeneTrack.drawGeneTrack($("gene-canvas"), $("gene-track-status"), dataset, analysis, state, renderGeneTrackOnly);
  }

  function recomputeAndRender() {
    if (!dataset) return;
    analysis = Analysis.runAnalysis(dataset, state);
    const nPrim = (dataset.primaryChroms || dataset.chroms).length;
    const nOther = (dataset.otherChroms || []).length;
    const contigTxt = nOther > 0 ? `${nPrim} primary + ${nOther} other contigs` : `${dataset.chroms.length} contigs`;
    $("overview-summary-badge").textContent = `${contigTxt} · ${analysis.filtered.length.toLocaleString("en-US")} filtered variants · ${analysis.intervals.length} p95 intervals`;
    renderPlotsOnly();
    renderTablesOnly();
    QcView.renderQcPanel($("view-qc"), dataset, analysis, (msg) => showToast(msg));
  }

  function switchMainView(viewName) {
    state.view = viewName;
    document.querySelectorAll("#main-view-seg .seg-btn").forEach((b) => {
      b.classList.toggle("is-active", b.dataset.view === viewName);
    });
    $("view-explorer").hidden = viewName !== "explorer";
    $("threshold-controls").hidden = viewName !== "explorer";
    $("view-qc").hidden = viewName !== "qc";
    if (viewName === "explorer" && dataset && analysis) {
      renderPlotsOnly();
    }
  }

  function populateRunUI(ds, uiOverrides) {
    dataset = ds;
    GeneTrack.clearCache();
    state.windowKb = (uiOverrides && uiOverrides.windowKb) || ds.defaults.windowKb || 1000;
    state.stepKb = (uiOverrides && uiOverrides.stepKb) || ds.defaults.stepKb || 50;
    state.minDepth = (uiOverrides && uiOverrides.minDepth) || ds.defaults.minDepth || 4;
    state.maxDepth = (uiOverrides && uiOverrides.maxDepth) || ds.defaults.maxDepth || 250;
    state.includeIndels = (uiOverrides && uiOverrides.includeIndels !== undefined) ? Boolean(uiOverrides.includeIndels) : Boolean(ds.defaults.includeIndels);
    state.impactFilter = (uiOverrides && uiOverrides.impactFilter) || "ALL";
    state.metric = (uiOverrides && uiOverrides.metric) || "delta";

    const availChroms = ds.primaryChroms && ds.primaryChroms.length ? ds.primaryChroms : ds.chroms;
    state.selectedChrom = (uiOverrides && uiOverrides.selectedChrom && ds.chroms.includes(uiOverrides.selectedChrom))
      ? uiOverrides.selectedChrom
      : availChroms[0];
    state.zoomRange = (uiOverrides && uiOverrides.zoomRange) || null;
    state.selectedVariant = null;
    state.selectedGene = null;
    state.page = 0;

    $("slider-window").max = String(Math.max(5000, state.windowKb * 2));
    $("slider-window").value = String(state.windowKb);
    $("val-window").textContent = String(state.windowKb);
    $("slider-step").max = String(Math.max(1000, state.stepKb * 4));
    $("slider-step").value = String(state.stepKb);
    $("val-step").textContent = String(state.stepKb);
    $("input-min-dp").value = String(state.minDepth);
    $("input-max-dp").value = String(state.maxDepth);
    $("chk-indels").checked = state.includeIndels;
    $("select-impact").value = state.impactFilter;
    $("impact-ctrl-group").hidden = !ds.hasImpact;
    $("metric-ctrl-group").hidden = ds.tool !== "qtlseq";
    $("select-metric").value = state.metric;

    const qtl = ds.tool === "qtlseq";
    $("th-iv-peak").textContent = qtl ? "Peak Mean ΔSNP" : "Peak Mean SNP-index";
    $("th-var-depth").textContent = qtl ? "B1 / B2 DP" : "Depth";
    $("th-var-val").textContent = qtl ? "ΔSNP-index" : "SNP-index";

    const sel = $("chr-select");
    sel.innerHTML = ds.chroms.map((c) => `<option value="${esc(c)}">${esc(c)}</option>`).join("");
    sel.value = state.selectedChrom;

    const toolLabel = ds.tool === "qtlseq" ? "QTL-seq" : (ds.tool === "mutmap_plus" ? "MutMap+" : "MutMap");
    $("run-title").textContent = ds.name || "snpindex_run";
    $("header-dataset-pill").textContent = `${toolLabel} · ${ds.name || "run"}`;
    $("header-dataset-pill").hidden = false;
    $("btn-export-html").hidden = false;
    $("btn-load-gff").hidden = false;
    if (!document.getElementById("snpindex-embedded-data")) {
      $("btn-load-other").hidden = false;
    }

    const badges = [
      `<span class="meta-badge is-primary">${toolLabel} ${esc(ds.version)}</span>`,
      `<span class="meta-badge">${ds.variants.length.toLocaleString("en-US")} variants</span>`,
    ];
    if (ds.hasImpact) badges.push('<span class="meta-badge">Annotated</span>');
    if (ds.gffSource || ds.apiGffAvailable) badges.push(`<span class="meta-badge">GFF: ${esc(ds.gffSource || "linked")}</span>`);
    $("run-badges").innerHTML = badges.join("");

    $("loader-panel").hidden = true;
    $("workspace").hidden = false;
    updateInspector(null);
    updateGeneInspector(null);
    switchMainView("explorer");
    recomputeAndRender();

    // If peak candidate interval exists and caller didn't override chrom, jump-focus peak chrom cleanly
    if ((!uiOverrides || !uiOverrides.selectedChrom) && analysis && analysis.intervals.length > 0) {
      const topIv = analysis.intervals[0];
      state.selectedChrom = topIv.chrom;
      $("chr-select").value = topIv.chrom;
      renderPlotsOnly();
    }
  }

  async function collectDroppedFiles(dataTransfer) {
    const items = dataTransfer.items ? Array.from(dataTransfer.items) : [];
    const entries = items.map((it) => (it.webkitGetAsEntry ? it.webkitGetAsEntry() : null)).filter(Boolean);
    if (!entries.length) return Array.from(dataTransfer.files || []);

    const out = [];
    async function walk(entry, prefix) {
      if (entry.isFile) {
        const file = await new Promise((resolve, reject) => entry.file(resolve, reject));
        out.push({ file, relPath: prefix ? `${prefix}/${file.name}` : file.name });
      } else if (entry.isDirectory) {
        const reader = entry.createReader();
        while (true) {
          const batch = await new Promise((resolve, reject) => reader.readEntries(resolve, reject));
          if (!batch.length) break;
          for (const child of batch) {
            await walk(child, prefix ? `${prefix}/${entry.name}` : entry.name);
          }
        }
      }
    }
    for (const ent of entries) await walk(ent, "");
    return out;
  }

  async function loadFromFileList(rawFilesOrEntries) {
    if (!rawFilesOrEntries || !rawFilesOrEntries.length) return;
    setStatus("Reading local files...");
    try {
      const first = rawFilesOrEntries[0];
      if (!first.relPath && rawFilesOrEntries.length === 1 && first.name.toLowerCase().endsWith(".zip")) {
        const buf = new Uint8Array(await first.arrayBuffer());
        const ds = Parser.parseZipBuffer(buf, first.name);
        populateRunUI(ds);
        return;
      }
      const fileMap = new Map();
      await Promise.all(
        Array.from(rawFilesOrEntries).map(async (item) => {
          const f = item.file || item;
          const key = item.relPath || f.webkitRelativePath || f.name;
          fileMap.set(key, new Uint8Array(await f.arrayBuffer()));
        })
      );
      const ds = Parser.parseFileMap(fileMap);
      populateRunUI(ds);
    } catch (err) {
      setStatus(err.message || String(err), true);
      showToast(err.message || String(err), true);
    }
  }

  async function loadStandaloneGff(files) {
    if (!files || !files.length || !dataset) return;
    const f = files[0];
    showToast(`Parsing GFF3/GTF: ${f.name}...`);
    try {
      const bytes = new Uint8Array(await f.arrayBuffer());
      const text = Parser.maybeGunzipText(bytes);
      dataset.genesByChr = Parser.parseGffText(text);
      dataset.gffSource = f.name;
      dataset.apiGffAvailable = false;
      GeneTrack.clearCache();
      renderPlotsOnly();
      showToast(`Loaded ${f.name}`);
    } catch (err) {
      showToast(`Failed to parse GFF3/GTF: ${err.message}`, true);
    }
  }

  async function loadUrlDemo(baseUrl, name, uiOverrides) {
    setStatus(`Loading demo dataset (${name})...`);
    const fileNames = [
      "summary.json",
      "qc_metrics.json",
      "sliding_window.tsv",
      "snp_index.tsv",
      "candidate_regions.tsv",
      "candidate_variants.tsv",
      "genes_peak.gff3.gz",
    ];
    try {
      const fileMap = new Map();
      await Promise.all(
        fileNames.map(async (fn) => {
          const resp = await fetch(`${baseUrl}/${fn}`);
          if (!resp.ok) return;
          const buf = new Uint8Array(await resp.arrayBuffer());
          fileMap.set(`${name}/${fn}`, buf);
        })
      );
      const ds = Parser.parseFileMap(fileMap, name);
      populateRunUI(ds, uiOverrides);
    } catch (err) {
      setStatus(`Failed to load demo: ${err.message}`, true);
    }
  }

  async function tryBootLocalCli() {
    try {
      const resp = await fetch("api/manifest");
      if (!resp.ok) return false;
      const manifest = await resp.json();
      if (!manifest || manifest.mode !== "local" || !Array.isArray(manifest.files) || !manifest.files.length) {
        return false;
      }
      setStatus(`Loading local output: ${manifest.name}...`);
      const fileMap = new Map();
      await Promise.all(
        manifest.files.map(async (relPath) => {
          const r = await fetch(`api/files/${encodeURI(relPath)}`);
          if (!r.ok) return;
          fileMap.set(`${manifest.name}/${relPath}`, new Uint8Array(await r.arrayBuffer()));
        })
      );
      const ds = Parser.parseFileMap(fileMap, manifest.name);
      ds.apiGffAvailable = Boolean(manifest.hasGff);
      ds.gffSource = manifest.gffName || null;
      populateRunUI(ds);
      return true;
    } catch (_) {
      return false;
    }
  }

  function wireCanvasInteractions() {
    const ov = $("overview-canvas");
    const ch = $("chr-canvas");
    const gn = $("gene-canvas");
    const tip = $("canvas-tooltip");

    if (ov) {
      ov.addEventListener("click", (e) => {
        if (!ov._chrRegions) return;
        const rect = ov.getBoundingClientRect();
        const x = e.clientX - rect.left;
        const hit = ov._chrRegions.find((r) => x >= r.x0 && x <= r.x1);
        if (hit && hit.chrom !== state.selectedChrom) {
          state.selectedChrom = hit.chrom;
          state.zoomRange = null;
          state.selectedGene = null;
          $("chr-select").value = hit.chrom;
          updateGeneInspector(null);
          renderPlotsOnly();
        }
      });
      ov.addEventListener("mousemove", (e) => {
        if (!ov._chrRegions || !tip) return;
        const rect = ov.getBoundingClientRect();
        const x = e.clientX - rect.left;
        const hit = ov._chrRegions.find((r) => x >= r.x0 && x <= r.x1);
        if (!hit) { tip.hidden = true; return; }
        tip.hidden = false;
        tip.style.left = `${e.clientX + 12}px`;
        tip.style.top = `${e.clientY + 12}px`;
        tip.innerHTML = `<strong>${esc(hit.chrom)}</strong> · ${(hit.spanBp / 1e6).toFixed(2)} Mb (click to inspect)`;
      });
      ov.addEventListener("mouseleave", () => { if (tip) tip.hidden = true; });
    }

    if (ch) {
      ch.addEventListener("pointerdown", (e) => {
        if (!ch._hitState) return;
        const rect = ch.getBoundingClientRect();
        ch._dragStartX = e.clientX - rect.left;
        state.brush = { active: false, startX: ch._dragStartX, curX: ch._dragStartX };
      });
      ch.addEventListener("pointerup", (e) => {
        if (!ch._hitState || ch._dragStartX == null) return;
        const hs = ch._hitState;
        const rect = ch.getBoundingClientRect();
        const x2 = e.clientX - rect.left;
        const x1 = ch._dragStartX;
        ch._dragStartX = null;
        state.brush = null;
        if (Math.abs(x2 - x1) >= 14) {
          const lo = Math.max(0, (Math.min(x1, x2) - hs.padL) / hs.plotW);
          const hi = Math.min(1, (Math.max(x1, x2) - hs.padL) / hs.plotW);
          const span = hs.xEnd - hs.xStart;
          const nextStart = hs.xStart + lo * span;
          const nextEnd = hs.xStart + hi * span;
          if (nextEnd - nextStart >= 500) {
            state.zoomRange = [nextStart, nextEnd];
            renderPlotsOnly();
            if (state.syncZoom) renderTablesOnly();
            return;
          }
        }
        const y = e.clientY - rect.top;
        let best = null, bestD = 144;
        for (const h of hs.hits) {
          const d2 = (h.x - x2) ** 2 + (h.y - y) ** 2;
          if (d2 < bestD) { bestD = d2; best = h.v; }
        }
        if (best) {
          state.selectedVariant = best;
          updateInspector(best);
          renderPlotsOnly();
        } else {
          renderPlotsOnly();
        }
      });
      ch.addEventListener("mousemove", (e) => {
        if (!ch._hitState) return;
        const rect = ch.getBoundingClientRect();
        const mx = e.clientX - rect.left;
        const my = e.clientY - rect.top;
        if (ch._dragStartX != null && Math.abs(mx - ch._dragStartX) >= 4) {
          state.brush = { active: true, startX: ch._dragStartX, curX: mx };
          GenomeView.drawChrExplorer(ch, $("chr-legend"), dataset, analysis, state);
          if (tip) tip.hidden = true;
          return;
        }
        if (!tip) return;
        let best = null, bestD = 100;
        for (const h of ch._hitState.hits) {
          const d2 = (h.x - mx) ** 2 + (h.y - my) ** 2;
          if (d2 < bestD) { bestD = d2; best = h.v; }
        }
        if (!best) { tip.hidden = true; return; }
        const val = TableView.variantMetricVal(best, dataset);
        const metricLabel = GenomeView.getMetricMeta(dataset, state.metric).label;
        const extra = [best.impact, best.gene, best.hgvsP].filter(Boolean).join(" · ");
        tip.hidden = false;
        tip.style.left = `${e.clientX + 12}px`;
        tip.style.top = `${e.clientY + 12}px`;
        tip.innerHTML = `<strong class="mono">${esc(best.chrom)}:${best.pos}</strong> · ${metricLabel}=${val.toFixed(3)} (DP=${best.depth})${extra ? `<br><span>${esc(extra)}</span>` : ""}`;
      });
      ch.addEventListener("mouseleave", () => {
        if (tip) tip.hidden = true;
        if (ch._dragStartX != null) {
          ch._dragStartX = null;
          state.brush = null;
          renderPlotsOnly();
        }
      });
      ch.addEventListener("wheel", (e) => {
        if (!ch._hitState || !dataset) return;
        e.preventDefault();
        const hs = ch._hitState;
        const rect = ch.getBoundingClientRect();
        const frac = Math.min(1, Math.max(0, (e.clientX - rect.left - hs.padL) / hs.plotW));
        const anchor = hs.xStart + frac * (hs.xEnd - hs.xStart);
        const factor = e.deltaY > 0 ? 1.25 : 0.78;
        const nextSpan = Math.max(500, Math.min(hs.chromLen, (hs.xEnd - hs.xStart) * factor));
        if (nextSpan >= hs.chromLen * 0.99) {
          state.zoomRange = null;
        } else {
          let ns = anchor - frac * nextSpan;
          let ne = ns + nextSpan;
          if (ns < 0) { ns = 0; ne = nextSpan; }
          if (ne > hs.chromLen) { ne = hs.chromLen; ns = Math.max(0, hs.chromLen - nextSpan); }
          state.zoomRange = [ns, ne];
        }
        renderPlotsOnly();
        if (state.syncZoom) renderTablesOnly();
      }, { passive: false });
    }

    if (gn) {
      gn.addEventListener("click", (e) => {
        if (!gn._geneHitState || !gn._geneHitState.hits.length) return;
        const rect = gn.getBoundingClientRect();
        const mx = e.clientX - rect.left;
        const my = e.clientY - rect.top;
        const hit = gn._geneHitState.hits.find((h) => mx >= h.x0 - 3 && mx <= h.x1 + 3 && my >= h.y0 && my <= h.y1);
        if (hit) {
          state.selectedGene = hit.g;
          updateGeneInspector(hit.g);
          renderGeneTrackOnly();
        }
      });
      gn.addEventListener("mousemove", (e) => {
        if (!gn._geneHitState || !tip) return;
        const rect = gn.getBoundingClientRect();
        const mx = e.clientX - rect.left;
        const my = e.clientY - rect.top;
        const hit = gn._geneHitState.hits.find((h) => mx >= h.x0 - 3 && mx <= h.x1 + 3 && my >= h.y0 && my <= h.y1);
        if (!hit) { tip.hidden = true; return; }
        tip.hidden = false;
        tip.style.left = `${e.clientX + 12}px`;
        tip.style.top = `${e.clientY + 12}px`;
        tip.innerHTML = `<strong class="mono">${esc(hit.g.name || hit.g.id)}</strong> (${esc(hit.g.strand)})<br>${hit.g.chrom}:${Number(hit.g.start).toLocaleString()}–${Number(hit.g.end).toLocaleString()} · ${(hit.g.exons || []).length} exons/CDS`;
      });
      gn.addEventListener("mouseleave", () => { if (tip) tip.hidden = true; });
    }
  }

  function wireUI() {
    const savedTheme = localStorage.getItem("snpindex-viewer-theme");
    if (savedTheme === "dark" || savedTheme === "light") {
      document.documentElement.setAttribute("data-theme", savedTheme);
    }
    $("btn-toggle-theme")?.addEventListener("click", () => {
      const next = document.documentElement.getAttribute("data-theme") === "dark" ? "light" : "dark";
      document.documentElement.setAttribute("data-theme", next);
      localStorage.setItem("snpindex-viewer-theme", next);
      if (dataset && analysis) renderPlotsOnly();
    });

    $("btn-toggle-about")?.addEventListener("click", () => { $("about-modal").hidden = false; });
    $("btn-close-about")?.addEventListener("click", () => { $("about-modal").hidden = true; });
    $("about-modal")?.addEventListener("click", (e) => {
      if (e.target === $("about-modal")) $("about-modal").hidden = true;
    });

    $("btn-pick-files")?.addEventListener("click", () => $("input-files").click());
    $("btn-pick-dir")?.addEventListener("click", () => $("input-dir").click());
    $("btn-pick-zip")?.addEventListener("click", () => $("input-zip").click());
    $("btn-load-gff")?.addEventListener("click", () => $("input-gff").click());
    $("btn-inline-gff")?.addEventListener("click", () => $("input-gff").click());

    $("input-files")?.addEventListener("change", (e) => loadFromFileList(e.target.files));
    $("input-dir")?.addEventListener("change", (e) => loadFromFileList(e.target.files));
    $("input-zip")?.addEventListener("change", (e) => loadFromFileList(e.target.files));
    $("input-gff")?.addEventListener("change", (e) => loadStandaloneGff(e.target.files));

    $("btn-demo-mutmap")?.addEventListener("click", () => {
      loadUrlDemo("data/demos/mutmap_hit1917_pl1", "mutmap_hit1917_pl1", {
        selectedChrom: "10",
        zoomRange: [17_000_000, 23_500_000],
      });
    });
    $("btn-demo-qtlseq")?.addEventListener("click", () => {
      loadUrlDemo("data/demos/qtlseq_nor_hit_ril", "qtlseq_nor_hit_ril", {
        selectedChrom: "6",
        zoomRange: [1_400_000, 6_100_000],
      });
    });

    $("btn-load-other")?.addEventListener("click", () => {
      $("workspace").hidden = true;
      $("loader-panel").hidden = false;
      setStatus("");
    });

    const dz = $("dropzone");
    if (dz) {
      dz.addEventListener("dragover", (e) => { e.preventDefault(); dz.classList.add("is-dragover"); });
      dz.addEventListener("dragleave", () => dz.classList.remove("is-dragover"));
      dz.addEventListener("drop", async (e) => {
        e.preventDefault();
        dz.classList.remove("is-dragover");
        const collected = await collectDroppedFiles(e.dataTransfer);
        if (collected.length) loadFromFileList(collected);
      });
    }

    document.querySelectorAll("#main-view-seg .seg-btn").forEach((btn) => {
      btn.addEventListener("click", () => switchMainView(btn.dataset.view));
    });

    $("chr-select")?.addEventListener("change", (e) => {
      state.selectedChrom = e.target.value;
      state.zoomRange = null;
      state.selectedGene = null;
      updateGeneInspector(null);
      renderPlotsOnly();
      if (state.syncZoom) renderTablesOnly();
    });
    $("select-metric")?.addEventListener("change", (e) => {
      state.metric = e.target.value;
      renderPlotsOnly();
    });
    $("slider-window")?.addEventListener("input", (e) => {
      state.windowKb = Number(e.target.value);
      $("val-window").textContent = String(state.windowKb);
      recomputeAndRender();
    });
    $("slider-step")?.addEventListener("input", (e) => {
      state.stepKb = Number(e.target.value);
      $("val-step").textContent = String(state.stepKb);
      recomputeAndRender();
    });
    $("input-min-dp")?.addEventListener("change", (e) => {
      state.minDepth = Math.max(1, Number(e.target.value) || 1);
      recomputeAndRender();
    });
    $("input-max-dp")?.addEventListener("change", (e) => {
      state.maxDepth = Math.max(state.minDepth, Number(e.target.value) || 250);
      recomputeAndRender();
    });
    $("chk-indels")?.addEventListener("change", (e) => {
      state.includeIndels = e.target.checked;
      recomputeAndRender();
    });
    $("select-impact")?.addEventListener("change", (e) => {
      state.impactFilter = e.target.value;
      state.page = 0;
      recomputeAndRender();
    });
    $("btn-reset-controls")?.addEventListener("click", () => {
      if (dataset) populateRunUI(dataset);
    });

    $("btn-pan-left")?.addEventListener("click", () => {
      if (!dataset || !state.zoomRange) return;
      const len = dataset.chromLengths[state.selectedChrom] || 1;
      const [s, e] = state.zoomRange;
      const step = (e - s) * 0.25;
      const ns = Math.max(0, s - step);
      state.zoomRange = [ns, ns + (e - s)];
      renderPlotsOnly();
      if (state.syncZoom) renderTablesOnly();
    });
    $("btn-pan-right")?.addEventListener("click", () => {
      if (!dataset || !state.zoomRange) return;
      const len = dataset.chromLengths[state.selectedChrom] || 1;
      const [s, e] = state.zoomRange;
      const step = (e - s) * 0.25;
      const ne = Math.min(len, e + step);
      state.zoomRange = [ne - (e - s), ne];
      renderPlotsOnly();
      if (state.syncZoom) renderTablesOnly();
    });
    $("btn-zoom-in")?.addEventListener("click", () => {
      if (!dataset) return;
      const len = dataset.chromLengths[state.selectedChrom] || 1;
      const [s, e] = state.zoomRange || [0, len];
      const mid = (s + e) / 2;
      const half = Math.max(500, (e - s) * 0.3);
      state.zoomRange = [Math.max(0, mid - half), Math.min(len, mid + half)];
      renderPlotsOnly();
      if (state.syncZoom) renderTablesOnly();
    });
    $("btn-zoom-out")?.addEventListener("click", () => {
      if (!dataset) return;
      const len = dataset.chromLengths[state.selectedChrom] || 1;
      const [s, e] = state.zoomRange || [0, len];
      const mid = (s + e) / 2;
      const half = (e - s) * 0.9;
      state.zoomRange = half * 2 >= len ? null : [Math.max(0, mid - half), Math.min(len, mid + half)];
      renderPlotsOnly();
      if (state.syncZoom) renderTablesOnly();
    });
    $("btn-zoom-reset")?.addEventListener("click", () => {
      state.zoomRange = null;
      renderPlotsOnly();
      if (state.syncZoom) renderTablesOnly();
    });

    document.querySelectorAll(".tab-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll(".tab-btn").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        state.tab = btn.dataset.tab;
        $("panel-intervals").hidden = state.tab !== "intervals";
        $("panel-variants").hidden = state.tab !== "variants";
      });
    });
    $("var-search")?.addEventListener("input", (e) => {
      state.search = e.target.value;
      state.page = 0;
      renderTablesOnly();
    });
    document.querySelectorAll("#var-sig-seg .seg-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        document.querySelectorAll("#var-sig-seg .seg-btn").forEach((b) => b.classList.remove("is-active"));
        btn.classList.add("is-active");
        state.varSig = btn.dataset.sig;
        state.page = 0;
        renderTablesOnly();
      });
    });
    $("select-vartype")?.addEventListener("change", (e) => {
      state.varTypeFilter = e.target.value;
      state.page = 0;
      renderTablesOnly();
    });
    $("chk-sync-zoom")?.addEventListener("change", (e) => {
      state.syncZoom = e.target.checked;
      state.page = 0;
      renderTablesOnly();
    });
    document.querySelectorAll("#variants-table th[data-sort]").forEach((th) => {
      th.addEventListener("click", () => {
        const k = th.dataset.sort;
        state.sortDir = state.sortKey === k && state.sortDir === "asc" ? "desc" : "asc";
        state.sortKey = k;
        renderTablesOnly();
      });
    });
    $("btn-prev-page")?.addEventListener("click", () => {
      if (state.page > 0) { state.page--; renderTablesOnly(); }
    });
    $("btn-next-page")?.addEventListener("click", () => {
      state.page++;
      renderTablesOnly();
    });

    $("exp-chr-png")?.addEventListener("click", () => {
      if (!dataset || !analysis) return;
      const ch = $("chr-canvas");
      const rect = ch.getBoundingClientRect();
      Exporter.exportCanvas2xPng(Math.max(800, rect.width), 320, (ctx, w, h) => {
        GenomeView.renderChrToCtx(ctx, w, h, dataset, analysis, state);
      }, `${dataset.name}_${state.selectedChrom}.png`);
    });
    $("exp-chr-svg")?.addEventListener("click", () => {
      if (dataset && analysis) Exporter.downloadText(`${dataset.name}_${state.selectedChrom}.svg`, GenomeView.buildChrSvg(dataset, analysis, state), "image/svg+xml");
    });
    $("exp-overview-png")?.addEventListener("click", () => {
      if (!dataset || !analysis) return;
      const ov = $("overview-canvas");
      const rect = ov.getBoundingClientRect();
      Exporter.exportCanvas2xPng(Math.max(1000, rect.width), 235, (ctx, w, h) => {
        GenomeView.renderOverviewToCtx(ctx, w, h, dataset, analysis, state);
      }, `${dataset.name}_manhattan.png`);
    });
    $("exp-overview-svg")?.addEventListener("click", () => {
      if (dataset && analysis) Exporter.downloadText(`${dataset.name}_manhattan.svg`, GenomeView.buildOverviewSvg(dataset, analysis, state), "image/svg+xml");
    });
    $("exp-variants-csv")?.addEventListener("click", () => {
      if (dataset && analysis) Exporter.exportFilteredDelimited(dataset, TableView.getVisibleVariants(analysis.filtered, dataset, state), ",", "csv");
    });
    $("exp-variants-tsv")?.addEventListener("click", () => {
      if (dataset && analysis) Exporter.exportFilteredDelimited(dataset, TableView.getVisibleVariants(analysis.filtered, dataset, state), "\t", "tsv");
    });
    $("exp-window-tsv")?.addEventListener("click", () => dataset && analysis && Exporter.exportWindowTsv(dataset, analysis));
    $("exp-intervals-tsv")?.addEventListener("click", () => dataset && analysis && Exporter.exportIntervalsTsv(dataset, analysis));
    $("exp-igv-snp")?.addEventListener("click", () => dataset && analysis && Exporter.exportIgvSnp(dataset, analysis));
    $("exp-igv-win")?.addEventListener("click", () => dataset && analysis && Exporter.exportIgvWin(dataset, analysis));
    $("btn-export-html")?.addEventListener("click", async () => {
      if (!dataset) return;
      try {
        showToast("Generating standalone offline HTML report...");
        await Exporter.exportOfflineHtml(dataset, state);
        showToast("Offline HTML report downloaded.");
      } catch (err) {
        showToast(`Offline HTML export failed: ${err.message}`, true);
      }
    });

    wireCanvasInteractions();
    window.addEventListener("resize", () => {
      if (dataset && analysis && state.view === "explorer") renderPlotsOnly();
    });
  }

  async function boot() {
    wireUI();
    const embedded = $("snpindex-embedded-data");
    if (embedded && embedded.textContent.trim()) {
      try {
        const bytes = Parser.base64ToUint8(embedded.textContent.trim());
        const jsonStr = root.fflate.strFromU8(root.fflate.gunzipSync(bytes));
        const parsed = JSON.parse(jsonStr);
        populateRunUI(Parser.fromSerializable(parsed.dataset), parsed.ui);
        return;
      } catch (err) {
        setStatus(`Failed to load embedded report: ${err.message}`, true);
        return;
      }
    }
    await tryBootLocalCli();
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", boot);
  } else {
    boot();
  }
})(typeof window !== "undefined" ? window : globalThis);
