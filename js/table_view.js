/* Candidate Loci Intervals and Sortable/Paginated Variants Table for SNPindexViewer */
(function (root) {
  "use strict";

  const PAGE_SIZE = 50;

  function esc(s) {
    return String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  }

  function fmtNum(n) {
    return Number(n).toLocaleString("en-US");
  }

  function isQtl(dataset) {
    return dataset.tool === "qtlseq";
  }

  function variantMetricVal(v, dataset) {
    return isQtl(dataset) ? v.delta : v.snpIndex;
  }

  function isVariantSig(v, dataset, level) {
    const val = isQtl(dataset) ? Math.abs(v.delta) : v.snpIndex;
    const th = level === "p99"
      ? (isQtl(dataset) ? Math.abs(v.p99) : v.p99)
      : (isQtl(dataset) ? Math.abs(v.p95) : v.p95);
    return val >= th;
  }

  function renderIntervals(tbody, intervals, dataset, onSelectInterval) {
    if (!tbody) return;
    if (!intervals.length) {
      tbody.innerHTML = '<tr><td colspan="10" class="muted">No sliding windows exceeded the p95 threshold under current filters.</td></tr>';
      return;
    }
    tbody.innerHTML = intervals
      .map((iv, idx) => {
        const spanKb = ((iv.end - iv.start + 1) / 1000).toFixed(1);
        const badge = iv.isP99
          ? '<span class="sig-pill sig-p99">p99</span>'
          : '<span class="sig-pill sig-p95">p95</span>';
        return `<tr data-iv-idx="${idx}">
          <td class="mono">${esc(iv.chrom)} ${badge}</td>
          <td class="mono">${fmtNum(iv.start)}</td>
          <td class="mono">${fmtNum(iv.end)}</td>
          <td class="mono">${spanKb}</td>
          <td class="mono">${fmtNum(iv.peakPos)}</td>
          <td class="mono"><strong>${iv.peakVal.toFixed(4)}</strong></td>
          <td class="mono">${iv.peakP99.toFixed(4)}</td>
          <td class="mono">${iv.p99Snps}</td>
          <td class="mono">${iv.p95Snps}</td>
          <td class="mono">${iv.highMod}</td>
        </tr>`;
      })
      .join("");

    tbody.querySelectorAll("tr[data-iv-idx]").forEach((tr) => {
      tr.addEventListener("click", () => {
        const iv = intervals[Number(tr.dataset.ivIdx)];
        if (iv && onSelectInterval) onSelectInterval(iv);
      });
    });
  }

  function getVisibleVariants(filtered, dataset, state) {
    const q = (state.search || "").trim().toLowerCase();
    const out = [];
    const qtl = isQtl(dataset);

    for (let i = 0; i < filtered.length; i++) {
      const v = filtered[i];
      const isP99 = isVariantSig(v, dataset, "p99");
      const isP95 = isVariantSig(v, dataset, "p95");
      if (state.varSig === "p99" && !isP99) continue;
      if (state.varSig === "p95" && !isP95) continue;
      if (state.varTypeFilter && state.varTypeFilter !== "ALL" && v.variant !== state.varTypeFilter) continue;
      if (state.syncZoom && state.zoomRange) {
        if (v.chrom !== state.selectedChrom) continue;
        if (v.pos < state.zoomRange[0] || v.pos > state.zoomRange[1]) continue;
      }
      if (q) {
        const hay = `${v.chrom}:${v.pos} ${v.gene} ${v.effect} ${v.hgvsC} ${v.hgvsP} ${v.impact || ""} ${v.ref}/${v.alt}`.toLowerCase();
        if (!hay.includes(q)) continue;
      }
      out.push(v);
    }

    const key = state.sortKey || "pos";
    const dir = state.sortDir === "desc" ? -1 : 1;
    out.sort((a, b) => {
      let av = a[key];
      let bv = b[key];
      if (key === "value") {
        av = qtl ? Math.abs(a.delta) : a.snpIndex;
        bv = qtl ? Math.abs(b.delta) : b.snpIndex;
      }
      if (typeof av === "number" && typeof bv === "number") return (av - bv) * dir;
      return String(av ?? "").localeCompare(String(bv ?? "")) * dir;
    });
    return out;
  }

  function renderVariantsTable(tbody, pageInfoEl, countLabelEl, rows, dataset, state, onSelectVariant) {
    if (!tbody) return;
    const qtl = isQtl(dataset);
    const total = rows.length;
    const totalPages = Math.max(1, Math.ceil(total / PAGE_SIZE));
    if (state.page >= totalPages) state.page = totalPages - 1;
    if (state.page < 0) state.page = 0;

    const start = state.page * PAGE_SIZE;
    const slice = rows.slice(start, start + PAGE_SIZE);

    if (countLabelEl) countLabelEl.textContent = `${fmtNum(total)} matching variants`;
    if (pageInfoEl) pageInfoEl.textContent = `Page ${state.page + 1} of ${totalPages} (${fmtNum(total)} rows)`;

    if (!slice.length) {
      tbody.innerHTML = '<tr><td colspan="10" class="muted">No variants match the active filters.</td></tr>';
      return;
    }

    tbody.innerHTML = slice
      .map((v, idx) => {
        const isP99 = isVariantSig(v, dataset, "p99");
        const isP95 = isVariantSig(v, dataset, "p95");
        const sigBadge = isP99
          ? '<span class="sig-pill sig-p99">p99</span>'
          : isP95
            ? '<span class="sig-pill sig-p95">p95</span>'
            : '<span class="sig-pill sig-ns">ns</span>';
        const imp = v.impact || "—";
        const impCls = v.impact ? `impact-${esc(v.impact)}` : "muted";
        const dpStr = qtl ? `${v.bulk1Depth} / ${v.bulk2Depth}` : `${v.depth}`;
        const valNum = variantMetricVal(v, dataset);
        const metaParts = [];
        if (v.ref && v.alt) metaParts.push(`${v.ref}→${v.alt}`);
        if (v.gene) metaParts.push(v.gene);
        if (v.hgvsP) metaParts.push(v.hgvsP);
        else if (v.effect) metaParts.push(v.effect);
        const isSel = state.selectedVariant && state.selectedVariant.chrom === v.chrom && state.selectedVariant.pos === v.pos;
        return `<tr data-row-idx="${start + idx}" class="${isSel ? "is-selected" : ""}">
          <td class="mono">${esc(v.chrom)}</td>
          <td class="mono">${fmtNum(v.pos)}</td>
          <td>${esc(v.variant)}</td>
          <td class="${impCls}">${esc(imp)}</td>
          <td class="mono">${dpStr}</td>
          <td class="mono"><strong>${valNum.toFixed(4)}</strong></td>
          <td class="mono">${v.p95.toFixed(4)}</td>
          <td class="mono">${v.p99.toFixed(4)}</td>
          <td>${sigBadge}</td>
          <td class="mono">${esc(metaParts.join(" · ") || "—")}</td>
        </tr>`;
      })
      .join("");

    tbody.querySelectorAll("tr[data-row-idx]").forEach((tr) => {
      tr.addEventListener("click", () => {
        const v = rows[Number(tr.dataset.rowIdx)];
        if (v && onSelectVariant) onSelectVariant(v);
      });
    });
  }

  root.SNPindexViewer = root.SNPindexViewer || {};
  root.SNPindexViewer.TableView = {
    PAGE_SIZE,
    renderIntervals,
    getVisibleVariants,
    renderVariantsTable,
    isVariantSig,
    variantMetricVal,
  };
})(typeof window !== "undefined" ? window : globalThis);
