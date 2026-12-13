/**
 * Publication-grade SVG Chart Module for qPCR Results
 * Supports Bar+Dots+ErrorBar, Boxplot+Dots, stacked significance brackets,
 * journal color palettes, and 1-click SVG / 300-DPI PNG export.
 */

(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory();
  } else {
    root.QPCRCharts = factory();
  }
}(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  const PALETTES = {
    cell_morandi: ['#6B8BA4', '#C97B72', '#7FA99B', '#D9B382', '#9E8FB2', '#8CA3A3', '#C49A84', '#7C848E'],
    npg: ['#3C5488', '#E64B35', '#00A087', '#4DBBD5', '#F39B7F', '#8491B4', '#91D1C2', '#DC0000'],
    lancet: ['#00468B', '#ED0000', '#42B540', '#0099B4', '#925E9F', '#FDAF91', '#AD002A', '#ADB6B6'],
    okabe: ['#0072B2', '#D55E00', '#009E73', '#E69F00', '#CC79A7', '#56B4E9', '#F0E442', '#333333'],
    mono: ['#E2E8F0', '#CBD5E1', '#94A3B8', '#64748B', '#475569', '#334155', '#1E293B', '#0F172A']
  };

  function esc(str) {
    return String(str ?? '')
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;');
  }

  function niceTicks(minVal, maxVal, targetCount = 5) {
    if (!Number.isFinite(minVal) || !Number.isFinite(maxVal)) return [0, 0.5, 1, 1.5, 2];
    if (maxVal <= minVal) maxVal = minVal + 1;
    const range = maxVal - minVal;
    const roughStep = range / Math.max(1, targetCount - 1);
    const pow10 = Math.pow(10, Math.floor(Math.log10(roughStep)));
    const norm = roughStep / pow10;
    let niceStep;
    if (norm <= 1.2) niceStep = 1 * pow10;
    else if (norm <= 2.2) niceStep = 2 * pow10;
    else if (norm <= 5.5) niceStep = 5 * pow10;
    else niceStep = 10 * pow10;

    const tickMin = Math.floor(minVal / niceStep) * niceStep;
    const tickMax = Math.ceil(maxVal / niceStep) * niceStep;
    const ticks = [];
    for (let v = tickMin; v <= tickMax + niceStep * 0.001; v += niceStep) {
      ticks.push(Number(v.toPrecision(10)));
    }
    return ticks;
  }

  function formatTick(v) {
    if (Math.abs(v) >= 1000) return v.toFixed(0);
    if (Math.abs(v) >= 10) return Number(v.toFixed(1)).toString();
    if (Math.abs(v) >= 1) return Number(v.toFixed(2)).toString();
    return Number(v.toPrecision(2)).toString();
  }

  function formatPText(p, sigLabel, style) {
    if (style === 'pvalue') {
      if (!Number.isFinite(p)) return 'NA';
      if (p < 0.0001) return 'p < 0.0001';
      return `p = ${p.toFixed(4)}`;
    }
    return sigLabel || 'ns';
  }

  // Deterministic jitter so scatter dots stay aligned and reproducible
  function deterministicJitter(index, total, spread) {
    if (total <= 1) return 0;
    // Halton / golden-ratio sequence centered around 0
    const frac = ((index * 0.61803398875) % 1) - 0.5;
    return frac * spread;
  }

  function renderPanelSvg(gene, analysis, chartOpts, panelW, panelH, offsetX, offsetY) {
    const groups = analysis.groups;
    const gMap = analysis.geneGroupData.get(gene);
    const palette = PALETTES[chartOpts.palette] || PALETTES.cell_morandi;
    const statsForGene = analysis.groupStats.filter((s) => s.target === gene);
    const compsForGene = analysis.comparisons.filter((c) => c.target === gene);

    const pad = { top: 44, right: 18, bottom: 54, left: 54 };
    const plotW = panelW - pad.left - pad.right;
    const plotH = panelH - pad.top - pad.bottom;

    // Collect data bounds
    let maxY = 0;
    let minY = 0;
    const groupSeries = groups.map((g, gi) => {
      const items = (gMap && gMap.get(g)) || [];
      const stat = statsForGene.find((s) => s.group === g) || {};
      const vals = items.map((it) => it.plotVal).filter(Number.isFinite);
      const err = chartOpts.errorType === 'sem' ? stat.sem : stat.sd;
      const topVal =
        chartOpts.chartType === 'bar'
          ? Math.max((stat.mean || 0) + (err || 0), vals.length ? Math.max(...vals) : 0)
          : vals.length
            ? Math.max(...vals)
            : 0;
      if (topVal > maxY) maxY = topVal;
      for (const v of vals) {
        if (v < minY) minY = v;
      }
      return { group: g, color: palette[gi % palette.length], items, stat, vals, err };
    });

    if (maxY <= 0) maxY = 1.5;

    // Filter comparisons to display brackets for
    const visibleComps = compsForGene.filter((c) => {
      if (!Number.isFinite(c.pDisplay)) return false;
      if (!chartOpts.showNs && c.sig === 'ns') return false;
      return true;
    });

    // Compute bracket tiers so brackets don't collide
    const bracketHeightStep = maxY * 0.12 || 0.15;
    const baseBracketY = maxY * 1.07;
    const placedBrackets = [];
    const compWithPos = visibleComps
      .map((c) => {
        const i1 = groups.indexOf(c.group1);
        const i2 = groups.indexOf(c.group2);
        const lo = Math.min(i1, i2);
        const hi = Math.max(i1, i2);
        return { comp: c, lo, hi, span: hi - lo };
      })
      .sort((a, b) => a.span - b.span || a.lo - b.lo);

    let highestBracketY = maxY * 1.08;
    for (const b of compWithPos) {
      let tier = 0;
      while (true) {
        const yCandidate = baseBracketY + tier * bracketHeightStep;
        const collides = placedBrackets.some(
          (p) => p.tier === tier && !(b.hi < p.lo || b.lo > p.hi)
        );
        if (!collides) {
          placedBrackets.push({ ...b, tier, yVal: yCandidate });
          if (yCandidate + bracketHeightStep * 0.85 > highestBracketY) {
            highestBracketY = yCandidate + bracketHeightStep * 0.85;
          }
          break;
        }
        tier++;
      }
    }

    const yUpperBound = visibleComps.length ? highestBracketY : maxY * 1.15;
    const ticks = niceTicks(Math.min(0, minY), yUpperBound, 5);
    const yMin = ticks[0];
    const yMax = ticks[ticks.length - 1];

    const yToPx = (v) => pad.top + plotH - ((v - yMin) / (yMax - yMin || 1)) * plotH;
    const slotW = plotW / Math.max(1, groups.length);
    const xCenter = (gi) => pad.left + slotW * (gi + 0.5);
    const boxW = Math.min(44, slotW * 0.54);

    const parts = [];
    parts.push(`<g transform="translate(${offsetX},${offsetY})">`);

    // Panel title (Gene name)
    parts.push(
      `<text x="${pad.left + plotW / 2}" y="22" text-anchor="middle" font-size="14" font-weight="700" font-style="italic" fill="#0f172a">${esc(gene)}</text>`
    );

    // Clean Prism blank background: Y-axis ticks only (no background gridlines or dashed lines)
    for (const t of ticks) {
      const y = yToPx(t);
      parts.push(`<line x1="${pad.left - 5}" y1="${y.toFixed(1)}" x2="${pad.left}" y2="${y.toFixed(1)}" stroke="#111827" stroke-width="1.4"/>`);
      parts.push(
        `<text x="${pad.left - 9}" y="${(y + 4).toFixed(1)}" text-anchor="end" font-size="11" font-weight="500" fill="#111827">${formatTick(t)}</text>`
      );
    }

    // Draw Bars or Boxplots
    const yZero = yToPx(Math.max(yMin, 0));
    groupSeries.forEach((gs, gi) => {
      const cx = xCenter(gi);
      const { stat, vals, color, err } = gs;
      if (!vals.length) return;

      if (chartOpts.chartType === 'box') {
        const yQ1 = yToPx(stat.q1);
        const yQ3 = yToPx(stat.q3);
        const yMed = yToPx(stat.median);
        const yLow = yToPx(stat.min);
        const yHigh = yToPx(stat.max);
        const boxTop = Math.min(yQ1, yQ3);
        const boxH = Math.max(2, Math.abs(yQ1 - yQ3));

        // Whisker line
        parts.push(`<line x1="${cx.toFixed(1)}" y1="${yLow.toFixed(1)}" x2="${cx.toFixed(1)}" y2="${yHigh.toFixed(1)}" stroke="#111827" stroke-width="1.4"/>`);
        parts.push(`<line x1="${(cx - boxW * 0.28).toFixed(1)}" y1="${yLow.toFixed(1)}" x2="${(cx + boxW * 0.28).toFixed(1)}" y2="${yLow.toFixed(1)}" stroke="#111827" stroke-width="1.4"/>`);
        parts.push(`<line x1="${(cx - boxW * 0.28).toFixed(1)}" y1="${yHigh.toFixed(1)}" x2="${(cx + boxW * 0.28).toFixed(1)}" y2="${yHigh.toFixed(1)}" stroke="#111827" stroke-width="1.4"/>`);
        // Prism-style Box
        parts.push(
          `<rect x="${(cx - boxW / 2).toFixed(1)}" y="${boxTop.toFixed(1)}" width="${boxW.toFixed(1)}" height="${boxH.toFixed(1)}" fill="${color}" fill-opacity="0.65" stroke="#111827" stroke-width="1.4"/>`
        );
        // Median
        parts.push(`<line x1="${(cx - boxW / 2).toFixed(1)}" y1="${yMed.toFixed(1)}" x2="${(cx + boxW / 2).toFixed(1)}" y2="${yMed.toFixed(1)}" stroke="#111827" stroke-width="2.2"/>`);
      } else {
        // Prism-style Bar + Error bar
        const yMean = yToPx(stat.mean);
        const barTop = Math.min(yMean, yZero);
        const barH = Math.max(1, Math.abs(yZero - yMean));
        parts.push(
          `<rect x="${(cx - boxW / 2).toFixed(1)}" y="${barTop.toFixed(1)}" width="${boxW.toFixed(1)}" height="${barH.toFixed(1)}" fill="${color}" fill-opacity="0.88" stroke="#111827" stroke-width="1.2"/>`
        );

        if (Number.isFinite(err) && err > 0) {
          const yErrTop = yToPx(stat.mean + err);
          const yErrBot = yToPx(Math.max(yMin, stat.mean - err));
          const cap = Math.min(10, boxW * 0.28);
          parts.push(`<line x1="${cx.toFixed(1)}" y1="${yErrTop.toFixed(1)}" x2="${cx.toFixed(1)}" y2="${yErrBot.toFixed(1)}" stroke="#111827" stroke-width="1.4"/>`);
          parts.push(`<line x1="${(cx - cap).toFixed(1)}" y1="${yErrTop.toFixed(1)}" x2="${(cx + cap).toFixed(1)}" y2="${yErrTop.toFixed(1)}" stroke="#111827" stroke-width="1.4"/>`);
          parts.push(`<line x1="${(cx - cap).toFixed(1)}" y1="${yErrBot.toFixed(1)}" x2="${(cx + cap).toFixed(1)}" y2="${yErrBot.toFixed(1)}" stroke="#111827" stroke-width="1.4"/>`);
        }
      }

      // Scatter dots
      if (chartOpts.showPoints) {
        const spread = boxW * 0.54;
        gs.items.forEach((item, idx) => {
          if (!Number.isFinite(item.plotVal)) return;
          const dx = deterministicJitter(idx, gs.items.length, spread);
          const px = cx + dx;
          const py = yToPx(item.plotVal);
          parts.push(
            `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="3.2" fill="#ffffff" fill-opacity="0.92" stroke="#111827" stroke-width="1.25">` +
              `<title>${esc(item.sample)} (${esc(gs.group)}): ${item.plotVal.toFixed(3)}</title></circle>`
          );
        });
      }

      // X-axis group tick & label (Prism style)
      parts.push(`<line x1="${cx.toFixed(1)}" y1="${pad.top + plotH}" x2="${cx.toFixed(1)}" y2="${pad.top + plotH + 5}" stroke="#111827" stroke-width="1.4"/>`);
      parts.push(
        `<text x="${cx.toFixed(1)}" y="${pad.top + plotH + 19}" text-anchor="middle" font-size="11.5" font-weight="600" fill="#111827">${esc(gs.group)}</text>`
      );
      parts.push(
        `<text x="${cx.toFixed(1)}" y="${pad.top + plotH + 33}" text-anchor="middle" font-size="9.5" fill="#64748b">n=${vals.length}</text>`
      );
    });

    // Prism Axes lines
    parts.push(`<line x1="${pad.left}" y1="${pad.top}" x2="${pad.left}" y2="${pad.top + plotH}" stroke="#111827" stroke-width="1.6"/>`);
    parts.push(`<line x1="${pad.left}" y1="${pad.top + plotH}" x2="${pad.left + plotW}" y2="${pad.top + plotH}" stroke="#111827" stroke-width="1.6"/>`);

    // Y-axis title (auto-scale slightly for longer academic labels)
    const yFontSize = String(chartOpts.yLabel || '').length > 28 ? 10.5 : 11.5;
    parts.push(
      `<text x="15" y="${pad.top + plotH / 2}" text-anchor="middle" font-size="${yFontSize}" font-weight="600" fill="#111827" transform="rotate(-90 15 ${pad.top + plotH / 2})">${esc(chartOpts.yLabel)}</text>`
    );

    // Significance brackets
    for (const b of placedBrackets) {
      const x1 = xCenter(b.lo);
      const x2 = xCenter(b.hi);
      const y = yToPx(b.yVal);
      const tickH = 5;
      const label = formatPText(b.comp.pDisplay, b.comp.sig, chartOpts.sigStyle);
      const isSig = b.comp.sig !== 'ns';
      const strokeCol = isSig ? '#0f172a' : '#94a3b8';
      const textCol = isSig ? '#0f172a' : '#64748b';
      const fontSize = chartOpts.sigStyle === 'pvalue' ? 9.5 : isSig ? 12.5 : 10;

      parts.push(
        `<path d="M ${x1.toFixed(1)} ${(y + tickH).toFixed(1)} L ${x1.toFixed(1)} ${y.toFixed(1)} L ${x2.toFixed(1)} ${y.toFixed(1)} L ${x2.toFixed(1)} ${(y + tickH).toFixed(1)}" fill="none" stroke="${strokeCol}" stroke-width="1.2"/>`
      );
      parts.push(
        `<text x="${((x1 + x2) / 2).toFixed(1)}" y="${(y - 4).toFixed(1)}" text-anchor="middle" font-size="${fontSize}" font-weight="${isSig ? '700' : '500'}" fill="${textCol}">${esc(label)}</text>`
      );
    }

    parts.push('</g>');
    return parts.join('\n');
  }

  function renderMultiGeneSvg(analysis, chartOpts) {
    const genes = (chartOpts.selectedGenes && chartOpts.selectedGenes.length
      ? chartOpts.selectedGenes
      : analysis.targetGenes
    ).filter((g) => analysis.targetGenes.includes(g));

    if (!genes.length) {
      return `<svg xmlns="http://www.w3.org/2000/svg" width="520" height="160" viewBox="0 0 520 160"><rect width="520" height="160" fill="#ffffff"/><text x="260" y="85" text-anchor="middle" font-size="13" fill="#64748b">暂无可绘制的目的基因（请检查内参基因设置与分组）</text></svg>`;
    }

    const cols = genes.length === 1 ? 1 : Math.min(chartOpts.columns || (genes.length === 2 ? 2 : 3), genes.length);
    const panelW = Math.max(290, 140 + analysis.groups.length * 52);
    const panelH = 310;
    const gapX = 18;
    const gapY = 20;
    const margin = 16;
    const rows = Math.ceil(genes.length / cols);

    const totalW = margin * 2 + cols * panelW + (cols - 1) * gapX;
    const totalH = margin * 2 + rows * panelH + (rows - 1) * gapY + 26;

    const svgBody = [];
    svgBody.push(
      `<svg xmlns="http://www.w3.org/2000/svg" width="${totalW}" height="${totalH}" viewBox="0 0 ${totalW} ${totalH}" style="font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif; background: #ffffff;">`
    );
    svgBody.push(`<rect x="0" y="0" width="${totalW}" height="${totalH}" fill="#ffffff"/>`);

    genes.forEach((gene, idx) => {
      const col = idx % cols;
      const row = Math.floor(idx / cols);
      const ox = margin + col * (panelW + gapX);
      const oy = margin + row * (panelH + gapY);
      svgBody.push(renderPanelSvg(gene, analysis, chartOpts, panelW, panelH, ox, oy));
    });

    // Footer caption with statistical test note
    const testDesc = chartOpts.footerNote || '';
    if (testDesc) {
      svgBody.push(
        `<text x="${margin + 10}" y="${totalH - 10}" font-size="10" fill="#64748b">${esc(testDesc)}</text>`
      );
    }

    svgBody.push('</svg>');
    return svgBody.join('\n');
  }

  function downloadSvg(svgMarkup, filename = 'qPCR_plot.svg') {
    const blob = new Blob([svgMarkup], { type: 'image/svg+xml;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function downloadPng(svgMarkup, filename = 'qPCR_plot.png', scale = 3) {
    return new Promise((resolve, reject) => {
      const parser = new DOMParser();
      const doc = parser.parseFromString(svgMarkup, 'image/svg+xml');
      const svgEl = doc.documentElement;
      const w = parseFloat(svgEl.getAttribute('width')) || 800;
      const h = parseFloat(svgEl.getAttribute('height')) || 400;

      const blob = new Blob([svgMarkup], { type: 'image/svg+xml;charset=utf-8' });
      const url = URL.createObjectURL(blob);
      const img = new Image();
      img.onload = () => {
        const canvas = document.createElement('canvas');
        canvas.width = Math.round(w * scale);
        canvas.height = Math.round(h * scale);
        const ctx = canvas.getContext('2d');
        ctx.fillStyle = '#ffffff';
        ctx.fillRect(0, 0, canvas.width, canvas.height);
        ctx.scale(scale, scale);
        ctx.drawImage(img, 0, 0, w, h);
        URL.revokeObjectURL(url);
        canvas.toBlob((pngBlob) => {
          if (!pngBlob) {
            reject(new Error('PNG 导出失败'));
            return;
          }
          const pngUrl = URL.createObjectURL(pngBlob);
          const a = document.createElement('a');
          a.href = pngUrl;
          a.download = filename;
          document.body.appendChild(a);
          a.click();
          a.remove();
          setTimeout(() => URL.revokeObjectURL(pngUrl), 1000);
          resolve();
        }, 'image/png');
      };
      img.onerror = (err) => {
        URL.revokeObjectURL(url);
        reject(err);
      };
      img.src = url;
    });
  }

  return {
    PALETTES,
    renderMultiGeneSvg,
    downloadSvg,
    downloadPng
  };
}));
