/* PNG / SVG / TSV / CSV / IGV / Self-Contained Offline HTML exporters for SNPindexViewer */
(function (root) {
  "use strict";

  function downloadBlob(filename, blob) {
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function downloadText(filename, text, mime) {
    downloadBlob(filename, new Blob([text], { type: mime || "text/plain;charset=utf-8" }));
  }

  function exportCanvas2xPng(width, height, renderFn, filename) {
    const canvas = document.createElement("canvas");
    const scale = 2;
    canvas.width = width * scale;
    canvas.height = height * scale;
    const ctx = canvas.getContext("2d");
    ctx.setTransform(scale, 0, 0, scale, 0, 0);
    renderFn(ctx, width, height);
    canvas.toBlob((blob) => {
      if (blob) downloadBlob(filename, blob);
    }, "image/png");
  }

  function exportFilteredDelimited(dataset, rows, sep, ext) {
    const qtl = dataset.tool === "qtlseq";
    const lines = [
      qtl
        ? ["CHROM", "POSI", "VARIANT", "IMPACT", "BULK1_DP", "BULK2_DP", "BULK1_IDX", "BULK2_IDX", "DELTA_SNPINDEX", "P95", "P99", "REF", "ALT", "GENE", "EFFECT"].join(sep)
        : ["CHROM", "POSI", "VARIANT", "IMPACT", "DEPTH", "SNPINDEX", "P95", "P99", "REF", "ALT", "GENE", "EFFECT"].join(sep),
    ];
    for (const v of rows) {
      const cols = qtl
        ? [v.chrom, v.pos, v.variant, v.impact || "MODIFIER", v.bulk1Depth, v.bulk2Depth, v.bulk1Idx.toFixed(4), v.bulk2Idx.toFixed(4), v.delta.toFixed(4), v.p95.toFixed(4), v.p99.toFixed(4), v.ref, v.alt, v.gene, v.effect]
        : [v.chrom, v.pos, v.variant, v.impact || "MODIFIER", v.depth, v.snpIndex.toFixed(4), v.p95.toFixed(4), v.p99.toFixed(4), v.ref, v.alt, v.gene, v.effect];
      lines.push(cols.map((x) => String(x ?? "").replace(/[\t\r\n,]+/g, " ")).join(sep));
    }
    const mime = sep === "," ? "text/csv;charset=utf-8" : "text/tab-separated-values;charset=utf-8";
    downloadText(`${dataset.name}_variants.${ext}`, lines.join("\n") + "\n", mime);
  }

  function exportWindowTsv(dataset, analysis) {
    const qtl = dataset.tool === "qtlseq";
    const lines = [];
    const fmt = (x) => (Number.isFinite(x) ? x.toFixed(4) : "nan");
    for (const w of analysis.allWindows) {
      if (qtl) {
        lines.push([w.chrom, w.pos, fmt(w.meanP99), fmt(w.meanP95), fmt(w.meanBulk1), fmt(w.meanBulk2), fmt(w.meanIdx)].join("\t"));
      } else {
        lines.push([w.chrom, w.pos, fmt(w.meanP99), fmt(w.meanP95), fmt(w.meanIdx)].join("\t"));
      }
    }
    downloadText(`${dataset.name}_sliding_window.tsv`, lines.join("\n") + "\n", "text/tab-separated-values");
  }

  function exportIntervalsTsv(dataset, analysis) {
    const colPeak = dataset.tool === "qtlseq" ? "PEAK_DELTA_SNPINDEX" : "PEAK_SNPINDEX";
    const header = `CHROM\tSTART\tEND\tSPAN_KB\tPEAK_POS\t${colPeak}\tPEAK_P95\tPEAK_P99\tSIGNIFICANCE\tN_P95_SNPS\tN_P99_SNPS\tN_HIGH_MOD`;
    const lines = [header];
    for (const iv of analysis.intervals) {
      lines.push([
        iv.chrom, iv.start, iv.end, ((iv.end - iv.start + 1) / 1000).toFixed(1),
        iv.peakPos, iv.peakVal.toFixed(4), iv.peakP95.toFixed(4), iv.peakP99.toFixed(4),
        iv.isP99 ? "p99" : "p95", iv.p99Snps, iv.p95Snps, iv.highMod,
      ].join("\t"));
    }
    downloadText(`${dataset.name}_candidate_regions.tsv`, lines.join("\n") + "\n", "text/tab-separated-values");
  }

  function exportIgvSnp(dataset, analysis) {
    const qtl = dataset.tool === "qtlseq";
    const lines = [qtl ? "CHROM\tStart\tEnd\tFeature\tdelta_SNPindex" : "CHROM\tStart\tEnd\tFeature\tSNPindex"];
    for (const v of analysis.filtered) {
      const val = qtl ? v.delta : v.snpIndex;
      lines.push([v.chrom, v.pos - 1, v.pos, `${v.chrom}:${v.pos}:${v.variant}:${v.p99.toFixed(4)}:${v.p95.toFixed(4)}`, val.toFixed(4)].join("\t"));
    }
    downloadText(`${dataset.name}_snp_index.igv`, lines.join("\n") + "\n", "text/tab-separated-values");
  }

  function exportIgvWin(dataset, analysis) {
    const qtl = dataset.tool === "qtlseq";
    const lines = [qtl ? "CHROM\tStart\tEnd\tFeature\tmean_delta_SNPindex" : "CHROM\tStart\tEnd\tFeature\tmean_SNPindex"];
    for (const w of analysis.allWindows) {
      if (!Number.isFinite(w.meanIdx)) continue;
      lines.push([w.chrom, w.pos - 1, w.pos, `${w.chrom}:${w.pos}:${w.meanP99.toFixed(4)}:${w.meanP95.toFixed(4)}`, w.meanIdx.toFixed(4)].join("\t"));
    }
    downloadText(`${dataset.name}_sliding_window.igv`, lines.join("\n") + "\n", "text/tab-separated-values");
  }

  async function fetchBundleAssets() {
    const cssText = await fetch("css/style.css").then((r) => {
      if (!r.ok) throw new Error(`HTTP ${r.status}`);
      return r.text();
    });
    const scriptEls = Array.from(document.querySelectorAll("script[data-viewer-bundle][src]"));
    const scripts = await Promise.all(
      scriptEls.map((el) =>
        fetch(el.getAttribute("src")).then((r) => {
          if (!r.ok) throw new Error(`HTTP ${r.status}`);
          return r.text();
        })
      )
    );
    return { cssText, scripts };
  }

  async function exportOfflineHtml(dataset, state) {
    const { Parser } = root.SNPindexViewer;
    if (!root.fflate || typeof root.fflate.gzipSync !== "function") {
      throw new Error("fflate gzipSync unavailable for offline HTML export.");
    }
    const payload = {
      dataset: Parser.toSerializable(dataset),
      ui: {
        selectedChrom: state.selectedChrom,
        windowKb: state.windowKb,
        stepKb: state.stepKb,
        minDepth: state.minDepth,
        maxDepth: state.maxDepth,
        includeIndels: state.includeIndels,
        impactFilter: state.impactFilter,
        metric: state.metric,
      },
    };
    const compressed = root.fflate.gzipSync(root.fflate.strToU8(JSON.stringify(payload)), { level: 6 });
    const b64 = Parser.uint8ToBase64(compressed);

    const docClone = document.documentElement.cloneNode(true);
    docClone.querySelectorAll("#snpindex-embedded-data").forEach((el) => el.remove());

    const loaderEl = docClone.querySelector("#loader-panel");
    if (loaderEl) loaderEl.setAttribute("hidden", "");
    const loadOtherBtn = docClone.querySelector("#btn-load-other");
    if (loadOtherBtn) loadOtherBtn.setAttribute("hidden", "");

    const linkedCss = docClone.querySelector('link[rel="stylesheet"][href="css/style.css"]');
    const bundleEls = docClone.querySelectorAll("script[data-viewer-bundle][src]");
    if (linkedCss && bundleEls.length > 0) {
      const assets = await fetchBundleAssets();
      const styleEl = document.createElement("style");
      styleEl.textContent = assets.cssText;
      linkedCss.replaceWith(styleEl);

      bundleEls.forEach((el, idx) => {
        const inlineScript = document.createElement("script");
        inlineScript.setAttribute("data-viewer-bundle", "1");
        inlineScript.textContent = assets.scripts[idx].replace(/<\/script/gi, "<\\/script");
        el.replaceWith(inlineScript);
      });
    }

    const dataScript = document.createElement("script");
    dataScript.id = "snpindex-embedded-data";
    dataScript.type = "application/x-gzip+base64";
    dataScript.textContent = b64;
    const body = docClone.querySelector("body");
    const firstBundle = body.querySelector("script[data-viewer-bundle]");
    body.insertBefore(dataScript, firstBundle || body.firstChild);

    const html = "<!DOCTYPE html>\n" + docClone.outerHTML;
    downloadText(`${dataset.name}_snpindex_report.html`, html, "text/html;charset=utf-8");
  }

  root.SNPindexViewer = root.SNPindexViewer || {};
  root.SNPindexViewer.Exporter = {
    downloadText,
    exportCanvas2xPng,
    exportFilteredDelimited,
    exportWindowTsv,
    exportIntervalsTsv,
    exportIgvSnp,
    exportIgvWin,
    exportOfflineHtml,
  };
})(typeof window !== "undefined" ? window : globalThis);
