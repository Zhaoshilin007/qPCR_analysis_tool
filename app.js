(function () {
  'use strict';

  const state = {
    parsed: null,
    lastFile: null,
    overrideMapping: null,
    sampleGroupOverrides: new Map(),
    refGenes: [],
    selectedPlotGenes: [],
    excludedRowIds: new Set(),
    analysis: null,
    currentSvg: ''
  };

  const els = {
    rawInput: document.getElementById('rawInput'),
    fileInput: document.getElementById('fileInput'),
    dropzone: document.getElementById('dropzone'),
    sheetPickerWrap: document.getElementById('sheetPickerWrap'),
    sheetSelect: document.getElementById('sheetSelect'),
    parseStatusText: document.getElementById('parseStatusText'),
    btnParse: document.getElementById('btnParse'),
    btnDemoQs: document.getElementById('btnDemoQs'),
    btnDemoTwo: document.getElementById('btnDemoTwo'),
    btnClear: document.getElementById('btnClear'),

    mapSample: document.getElementById('mapSample'),
    mapGroup: document.getElementById('mapGroup'),
    mapTarget: document.getElementById('mapTarget'),
    mapCt: document.getElementById('mapCt'),
    btnApplyMapping: document.getElementById('btnApplyMapping'),

    calcMode: document.getElementById('calcMode'),
    refGenesField: document.getElementById('refGenesField'),
    refGenesChips: document.getElementById('refGenesChips'),
    controlGroupSelect: document.getElementById('controlGroupSelect'),
    groupOrderInput: document.getElementById('groupOrderInput'),
    chkExcludeNtc: document.getElementById('chkExcludeNtc'),
    chkExcludeOmit: document.getElementById('chkExcludeOmit'),
    groupEditorList: document.getElementById('groupEditorList'),

    testMethod: document.getElementById('testMethod'),
    comparisonMode: document.getElementById('comparisonMode'),
    pAdjust: document.getElementById('pAdjust'),
    testScale: document.getElementById('testScale'),
    testScaleField: document.getElementById('testScaleField'),

    kpiSamples: document.getElementById('kpiSamples'),
    kpiGroupsSub: document.getElementById('kpiGroupsSub'),
    kpiTargets: document.getElementById('kpiTargets'),
    kpiRefSub: document.getElementById('kpiRefSub'),
    kpiComparisons: document.getElementById('kpiComparisons'),
    kpiTestSub: document.getElementById('kpiTestSub'),
    kpiSig: document.getElementById('kpiSig'),

    alertBox: document.getElementById('alertBox'),
    statsEmpty: document.getElementById('statsEmpty'),
    statsContent: document.getElementById('statsContent'),
    compTableBody: document.querySelector('#compTable tbody'),
    omnibusSection: document.getElementById('omnibusSection'),
    omnibusTableBody: document.querySelector('#omnibusTable tbody'),
    descTableBody: document.querySelector('#descTable tbody'),
    sampleTableBody: document.querySelector('#sampleTable tbody'),
    qcTableBody: document.querySelector('#qcTable tbody'),
    qcTabBadge: document.getElementById('qcTabBadge'),
    qcSdThreshold: document.getElementById('qcSdThreshold'),
    qcOnlyIssues: document.getElementById('qcOnlyIssues'),
    qcExcludedSummary: document.getElementById('qcExcludedSummary'),
    btnResetExcluded: document.getElementById('btnResetExcluded'),
    plateSection: document.getElementById('plateSection'),
    plateFormatSelect: document.getElementById('plateFormatSelect'),
    plateGridWrap: document.getElementById('plateGridWrap'),

    btnCopyStats: document.getElementById('btnCopyStats'),
    btnExportStatsCsv: document.getElementById('btnExportStatsCsv'),
    btnExportSamplesCsv: document.getElementById('btnExportSamplesCsv'),

    plotType: document.getElementById('plotType'),
    plotError: document.getElementById('plotError'),
    plotSigStyle: document.getElementById('plotSigStyle'),
    plotPalette: document.getElementById('plotPalette'),
    plotCols: document.getElementById('plotCols'),
    plotYLabelPreset: document.getElementById('plotYLabelPreset'),
    plotYLabelCustom: document.getElementById('plotYLabelCustom'),
    plotShowPoints: document.getElementById('plotShowPoints'),
    plotShowNs: document.getElementById('plotShowNs'),
    plotGeneChips: document.getElementById('plotGeneChips'),
    chartContainer: document.getElementById('chartContainer'),
    btnExportSvg: document.getElementById('btnExportSvg'),
    btnExportPng: document.getElementById('btnExportPng')
  };

  function escHtml(s) {
    return String(s ?? '')
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;');
  }

  function fmtNum(v, digits = 3) {
    if (!Number.isFinite(v)) return '-';
    return v.toFixed(digits);
  }

  function fmtP(p) {
    if (!Number.isFinite(p)) return '-';
    if (p < 0.0001) return p.toExponential(2);
    return p.toFixed(4);
  }

  function showAlert(type, messages) {
    if (!messages || !messages.length) {
      els.alertBox.className = 'hidden';
      els.alertBox.innerHTML = '';
      return;
    }
    els.alertBox.className = `alert ${type === 'error' ? 'alert-error' : 'alert-warn'}`;
    els.alertBox.innerHTML = messages.map((m) => `<div>• ${escHtml(m)}</div>`).join('');
  }

  function populateColumnSelectors(headers, mapping) {
    const selects = [els.mapSample, els.mapGroup, els.mapTarget, els.mapCt];
    const keys = ['sampleIdx', 'groupIdx', 'targetIdx', 'ctIdx'];
    selects.forEach((sel, idx) => {
      sel.innerHTML = '<option value="-1">(无 / 自动推断)</option>';
      (headers || []).forEach((h, colIdx) => {
        const opt = document.createElement('option');
        opt.value = String(colIdx);
        opt.textContent = `${colIdx + 1}: ${h}`;
        sel.appendChild(opt);
      });
      if (mapping && mapping[keys[idx]] >= 0) {
        sel.value = String(mapping[keys[idx]]);
      }
    });
  }

  function pickDefaultControlGroup(groups) {
    const hints = ['ctrl', 'control', 'nc', 'wt', 'mock', 'vehicle', 'blank', 'normal', 'sham', '对照'];
    for (const h of hints) {
      const found = groups.find((g) => g.toLowerCase() === h || g.toLowerCase().includes(h));
      if (found) return found;
    }
    return groups[0] || '';
  }

  function getEffectiveRecords() {
    if (!state.parsed || !state.parsed.records) return [];
    return state.parsed.records.map((r) => ({
      ...r,
      group: state.sampleGroupOverrides.has(r.sample) ? state.sampleGroupOverrides.get(r.sample) : r.group
    }));
  }

  function rebuildControlPanelsFromParsed(parsed) {
    state.sampleGroupOverrides.clear();
    state.excludedRowIds.clear();

    // Auto-select calc mode if values don't look like Ct
    if (!parsed.looksLikeCt && parsed.guessedRefs.length === 0) {
      els.calcMode.value = 'direct';
    } else {
      els.calcMode.value = 'ddct';
    }

    // Reference gene chips
    const targets = parsed.uniqueTargets || [];
    state.refGenes = parsed.guessedRefs.length ? [parsed.guessedRefs[0]] : targets.length ? [targets[0]] : [];
    renderRefGeneChips(targets);

    // Derive initial groups (excluding NTC/H2o/Omit for cleaner group list)
    const sampleToGroup = new Map();
    for (const r of parsed.records) {
      if (QPCRStats.isNtcRecord(r)) continue;
      if (r.omit) continue;
      if (!sampleToGroup.has(r.sample)) sampleToGroup.set(r.sample, r.group);
    }

    renderGroupEditor(sampleToGroup);

    const groups = Array.from(new Set(sampleToGroup.values()));
    updateGroupSelectors(groups);
  }

  function renderRefGeneChips(targets) {
    els.refGenesChips.innerHTML = '';
    if (!targets.length) {
      els.refGenesChips.innerHTML = '<span class="hint-text">未检测到基因</span>';
      return;
    }
    targets.forEach((t) => {
      const checked = state.refGenes.includes(t);
      const label = document.createElement('label');
      label.className = `chip ${checked ? 'active' : ''}`;
      label.innerHTML = `<input type="checkbox" value="${escHtml(t)}" ${checked ? 'checked' : ''}/> <span>${escHtml(t)}</span>`;
      const cb = label.querySelector('input');
      cb.addEventListener('change', () => {
        if (cb.checked) {
          if (!state.refGenes.includes(t)) state.refGenes.push(t);
        } else {
          state.refGenes = state.refGenes.filter((g) => g !== t);
        }
        label.classList.toggle('active', cb.checked);
        runAnalysisAndRender();
      });
      els.refGenesChips.appendChild(label);
    });
  }

  function renderGroupEditor(sampleToGroup) {
    els.groupEditorList.innerHTML = '';
    for (const [sample, grp] of sampleToGroup.entries()) {
      const row = document.createElement('div');
      row.className = 'group-editor-row';
      row.innerHTML = `<span title="${escHtml(sample)}" style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap;">${escHtml(sample)}</span>`;
      const input = document.createElement('input');
      input.type = 'text';
      input.value = grp;
      input.addEventListener('change', () => {
        const val = input.value.trim() || 'Group1';
        state.sampleGroupOverrides.set(sample, val);
        const allGroups = Array.from(
          new Set(
            getEffectiveRecords()
              .filter((r) => (r.task || '').toLowerCase() !== 'ntc' && (r.sample || '').toLowerCase() !== 'ntc' && !r.omit)
              .map((r) => r.group)
          )
        );
        updateGroupSelectors(allGroups);
        runAnalysisAndRender();
      });
      row.appendChild(input);
      els.groupEditorList.appendChild(row);
    }
  }

  function updateGroupSelectors(groups) {
    const prevCtrl = els.controlGroupSelect.value;
    els.controlGroupSelect.innerHTML = '';
    groups.forEach((g) => {
      const opt = document.createElement('option');
      opt.value = g;
      opt.textContent = g;
      els.controlGroupSelect.appendChild(opt);
    });
    if (groups.includes(prevCtrl)) {
      els.controlGroupSelect.value = prevCtrl;
    } else {
      els.controlGroupSelect.value = pickDefaultControlGroup(groups);
    }
    els.groupOrderInput.value = groups.join(', ');
  }

  function renderPlotGeneChips(targetGenes) {
    if (!state.selectedPlotGenes.length || !state.selectedPlotGenes.some((g) => targetGenes.includes(g))) {
      state.selectedPlotGenes = targetGenes.slice();
    } else {
      state.selectedPlotGenes = state.selectedPlotGenes.filter((g) => targetGenes.includes(g));
    }
    els.plotGeneChips.innerHTML = '';
    targetGenes.forEach((g) => {
      const checked = state.selectedPlotGenes.includes(g);
      const label = document.createElement('label');
      label.className = `chip ${checked ? 'active' : ''}`;
      label.innerHTML = `<input type="checkbox" ${checked ? 'checked' : ''}/> <span>${escHtml(g)}</span>`;
      const cb = label.querySelector('input');
      cb.addEventListener('change', () => {
        if (cb.checked) {
          if (!state.selectedPlotGenes.includes(g)) state.selectedPlotGenes.push(g);
        } else {
          state.selectedPlotGenes = state.selectedPlotGenes.filter((x) => x !== g);
        }
        label.classList.toggle('active', cb.checked);
        renderChart();
      });
      els.plotGeneChips.appendChild(label);
    });
  }

  function runAnalysisAndRender() {
    if (!state.parsed || state.parsed.error) return;

    const mode = els.calcMode.value;
    els.refGenesField.classList.toggle('hidden', mode === 'direct');
    els.testScaleField.classList.toggle('hidden', mode === 'direct');

    const groupOrder = els.groupOrderInput.value
      .split(/[,，]/)
      .map((s) => s.trim())
      .filter(Boolean);

    const records = getEffectiveRecords();
    const sdThreshold = parseFloat(els.qcSdThreshold.value) || 0.5;
    const analysis = QPCRStats.runQpcrAnalysis(records, {
      mode,
      refGenes: state.refGenes,
      controlGroup: els.controlGroupSelect.value,
      sdThreshold,
      excludeNtc: els.chkExcludeNtc.checked,
      excludeOmit: els.chkExcludeOmit.checked,
      excludedRowIds: state.excludedRowIds,
      testMethod: els.testMethod.value,
      testScale: els.testScale.value,
      comparisonMode: els.comparisonMode.value,
      pAdjust: els.pAdjust.value,
      groupOrder
    });

    state.analysis = analysis;
    showAlert('warn', analysis.warnings);

    // KPIs
    const uniqueSamples = new Set(analysis.sampleExpression.map((r) => r.sample));
    els.kpiSamples.textContent = String(uniqueSamples.size);
    els.kpiGroupsSub.textContent = `${analysis.groups.length} 组: ${analysis.groups.join(' / ')}`;
    els.kpiTargets.textContent = String(analysis.targetGenes.length);
    els.kpiRefSub.textContent = mode === 'direct' ? '直接数值模式' : `内参: ${analysis.refGenes.join(', ') || '未选'}`;
    els.kpiComparisons.textContent = String(analysis.comparisons.length);
    els.kpiTestSub.textContent = els.testMethod.options[els.testMethod.selectedIndex].text.split('(')[0].trim();
    const sigCount = analysis.comparisons.filter((c) => Number.isFinite(c.pDisplay) && c.pDisplay < 0.05).length;
    els.kpiSig.textContent = String(sigCount);

    // Tables
    const hasResults = analysis.targetGenes.length > 0 && analysis.groups.length > 0;
    els.statsEmpty.classList.toggle('hidden', hasResults);
    els.statsContent.classList.toggle('hidden', !hasResults);

    renderCompTable(analysis);
    renderOmnibusTable(analysis);
    renderDescTable(analysis);
    renderSampleTable(analysis);
    renderQcSection(records, analysis);
    renderPlotGeneChips(analysis.targetGenes);
    renderChart();
  }

  function renderCompTable(analysis) {
    els.compTableBody.innerHTML = '';
    const statsMap = new Map();
    for (const s of analysis.groupStats) {
      statsMap.set(`${s.target}\u0000${s.group}`, s);
    }

    for (const c of analysis.comparisons) {
      const s1 = statsMap.get(`${c.target}\u0000${c.group1}`);
      const s2 = statsMap.get(`${c.target}\u0000${c.group2}`);
      const meanSdStr = `${fmtNum(s1?.mean, 2)}±${fmtNum(s1?.sd, 2)} vs ${fmtNum(s2?.mean, 2)}±${fmtNum(s2?.sd, 2)}`;
      const statStr = Number.isFinite(c.stat)
        ? `${c.statName}=${c.stat.toFixed(3)}${Number.isFinite(c.df) ? ` (df=${c.df.toFixed(1).replace(/\.0$/, '')})` : ''}`
        : '-';
      const isSig = Number.isFinite(c.pDisplay) && c.pDisplay < 0.05;

      const tr = document.createElement('tr');
      tr.innerHTML = `
        <td><strong><em>${escHtml(c.target)}</em></strong></td>
        <td>${escHtml(c.group1)} vs <strong>${escHtml(c.group2)}</strong></td>
        <td class="num">${c.n1} / ${c.n2}</td>
        <td class="num">${meanSdStr}</td>
        <td class="num">${fmtNum(c.foldChange, 3)}</td>
        <td class="num">${fmtNum(c.log2FC, 3)}</td>
        <td title="${escHtml(c.note)}">${escHtml(c.testName)}</td>
        <td class="num">${statStr}</td>
        <td class="num">${fmtP(c.pValue)}</td>
        <td class="num"><strong>${fmtP(c.pAdjusted)}</strong></td>
        <td><span class="sig-pill ${isSig ? 'sig' : 'ns'}">${escHtml(c.sig)}</span></td>
      `;
      els.compTableBody.appendChild(tr);
    }
  }

  function renderOmnibusTable(analysis) {
    const show = analysis.omnibusResults && analysis.omnibusResults.length > 0;
    els.omnibusSection.classList.toggle('hidden', !show);
    els.omnibusTableBody.innerHTML = '';
    if (!show) return;

    for (const row of analysis.omnibusResults) {
      const a = row.anova;
      const k = row.kruskal;
      const aSig = QPCRStats.formatSigStar(a.p);
      const kSig = QPCRStats.formatSigStar(k.p);
      const tr = document.createElement('tr');
      tr.innerHTML = `
        <td><strong><em>${escHtml(row.target)}</em></strong></td>
        <td class="num">${fmtNum(a.stat, 3)} (${a.df1}, ${a.df2})</td>
        <td class="num">${fmtP(a.p)}</td>
        <td><span class="sig-pill ${a.p < 0.05 ? 'sig' : 'ns'}">${aSig}</span></td>
        <td class="num">${fmtNum(k.stat, 3)} (${k.df})</td>
        <td class="num">${fmtP(k.p)}</td>
        <td><span class="sig-pill ${k.p < 0.05 ? 'sig' : 'ns'}">${kSig}</span></td>
      `;
      els.omnibusTableBody.appendChild(tr);
    }
  }

  function renderDescTable(analysis) {
    els.descTableBody.innerHTML = '';
    for (const s of analysis.groupStats) {
      const tr = document.createElement('tr');
      tr.innerHTML = `
        <td><em>${escHtml(s.target)}</em></td>
        <td>${escHtml(s.group)}${s.isControl ? ' <span class="badge-ok">Control</span>' : ''}</td>
        <td class="num">${s.n}</td>
        <td class="num">${fmtNum(s.mean, 3)}</td>
        <td class="num">${fmtNum(s.sd, 3)}</td>
        <td class="num">${fmtNum(s.sem, 3)}</td>
        <td class="num">${fmtNum(s.median, 3)} (${fmtNum(s.q1, 2)}–${fmtNum(s.q3, 2)})</td>
        <td class="num">${fmtNum(s.foldChange, 3)}</td>
      `;
      els.descTableBody.appendChild(tr);
    }
  }

  function renderSampleTable(analysis) {
    els.sampleTableBody.innerHTML = '';
    for (const r of analysis.sampleExpression) {
      const tr = document.createElement('tr');
      tr.innerHTML = `
        <td>${escHtml(r.sample)}</td>
        <td>${escHtml(r.group)}</td>
        <td><em>${escHtml(r.target)}</em></td>
        <td class="num">${fmtNum(r.ct, 3)}</td>
        <td class="num">${fmtNum(r.refCt, 3)}</td>
        <td class="num">${fmtNum(r.deltaCt, 3)}</td>
        <td class="num">${fmtNum(r.deltaDeltaCt, 3)}</td>
        <td class="num"><strong>${fmtNum(r.relExpr, 4)}</strong></td>
      `;
      els.sampleTableBody.appendChild(tr);
    }
  }

  function toggleExcludeRow(rowId) {
    if (state.excludedRowIds.has(rowId)) {
      state.excludedRowIds.delete(rowId);
    } else {
      state.excludedRowIds.add(rowId);
    }
    runAnalysisAndRender();
  }

  function parseWellCoord(wellStr, plateCols) {
    const s = String(wellStr || '').trim().toUpperCase();
    if (!s) return null;
    const m = s.match(/^([A-P])0?(\d{1,2})$/);
    if (m) {
      return { row: m[1].charCodeAt(0) - 65, col: parseInt(m[2], 10) - 1, label: `${m[1]}${parseInt(m[2], 10)}` };
    }
    if (/^\d+$/.test(s)) {
      const idx = parseInt(s, 10) - 1;
      if (idx >= 0) {
        const row = Math.floor(idx / plateCols);
        const col = idx % plateCols;
        return { row, col, label: `${String.fromCharCode(65 + row)}${col + 1}` };
      }
    }
    return null;
  }

  function renderPlateView(records, analysis) {
    const wellsWithPos = records.filter((r) => String(r.well || '').trim() !== '');
    if (!wellsWithPos.length) {
      els.plateSection.classList.add('hidden');
      els.plateGridWrap.innerHTML = '';
      return;
    }

    // Auto-detect 96 (8x12) vs 384 (16x24)
    let is384 = false;
    const fmt = els.plateFormatSelect.value;
    if (fmt === '384') {
      is384 = true;
    } else if (fmt === 'auto') {
      for (const r of wellsWithPos) {
        const s = String(r.well).trim().toUpperCase();
        const m = s.match(/^([A-P])0?(\d{1,2})$/);
        if (m) {
          if (m[1].charCodeAt(0) - 65 >= 8 || parseInt(m[2], 10) > 12) {
            is384 = true;
            break;
          }
        } else if (/^\d+$/.test(s) && parseInt(s, 10) > 96) {
          is384 = true;
          break;
        }
      }
    }

    const nRows = is384 ? 16 : 8;
    const nCols = is384 ? 24 : 12;
    const highSdSet = new Set(analysis.highSdKeys || []);
    const cellMap = new Map();

    records.forEach((r, idx) => {
      const rowId = r._rowId !== undefined ? r._rowId : idx;
      const coord = parseWellCoord(r.well, nCols);
      if (!coord || coord.row >= nRows || coord.col >= nCols) return;
      cellMap.set(`${coord.row}:${coord.col}`, { ...r, _rowId: rowId, _label: coord.label });
    });

    if (!cellMap.size) {
      els.plateSection.classList.add('hidden');
      return;
    }

    els.plateSection.classList.remove('hidden');
    const grid = document.createElement('div');
    grid.className = 'plate-grid';
    grid.style.gridTemplateColumns = `24px repeat(${nCols}, minmax(${is384 ? 18 : 26}px, 1fr))`;

    // Top corner + column numbers
    grid.appendChild(document.createElement('div'));
    for (let c = 1; c <= nCols; c++) {
      const hdr = document.createElement('div');
      hdr.className = 'plate-col-hdr';
      hdr.textContent = String(c);
      grid.appendChild(hdr);
    }

    for (let r = 0; r < nRows; r++) {
      const rHdr = document.createElement('div');
      rHdr.className = 'plate-row-hdr';
      rHdr.textContent = String.fromCharCode(65 + r);
      grid.appendChild(rHdr);

      for (let c = 0; c < nCols; c++) {
        const rec = cellMap.get(`${r}:${c}`);
        const cell = document.createElement('button');
        cell.type = 'button';
        cell.className = 'plate-cell';

        if (!rec) {
          cell.disabled = true;
          grid.appendChild(cell);
          continue;
        }

        const isNtc = QPCRStats.isNtcRecord(rec);
        const isManualExcl = state.excludedRowIds.has(rec._rowId);
        const key = `${rec.sample}\u0000${rec.target}`;
        const isHighSd = highSdSet.has(key);

        let statusText = '';
        if (rec.omit || isManualExcl) {
          cell.classList.add('well-excluded');
          cell.textContent = '×';
          statusText = rec.omit ? 'Omit=TRUE' : '已手动剔除 (点击恢复)';
        } else if (isNtc) {
          cell.classList.add('well-ntc');
          cell.textContent = 'N';
          statusText = 'NTC 阴性对照';
        } else if (!Number.isFinite(rec.ct)) {
          cell.classList.add('well-undet');
          cell.textContent = '-';
          statusText = 'Undetermined';
        } else if (isHighSd) {
          cell.classList.add('well-warn');
          cell.textContent = '!';
          statusText = '所在复孔 SD 超标 (点击可剔除)';
        } else {
          cell.classList.add('well-ok');
          statusText = '正常 (点击可剔除)';
        }

        const ctStr = Number.isFinite(rec.ct) ? rec.ct.toFixed(2) : 'Undetermined';
        cell.title = `${rec._label} | ${rec.sample} | ${rec.target} | Ct: ${ctStr} | ${statusText}`;

        if (!isNtc && !rec.omit && Number.isFinite(rec.ct)) {
          cell.classList.add('interactive');
          cell.addEventListener('click', () => toggleExcludeRow(rec._rowId));
        } else {
          cell.disabled = true;
        }

        grid.appendChild(cell);
      }
    }

    els.plateGridWrap.innerHTML = '';
    els.plateGridWrap.appendChild(grid);
  }

  function renderQcSection(records, analysis) {
    const issueCount = (analysis.highSdCount || 0) + (analysis.manualExcludedCount || 0);
    if (issueCount > 0) {
      els.qcTabBadge.textContent = String(issueCount);
      els.qcTabBadge.classList.remove('hidden');
    } else {
      els.qcTabBadge.classList.add('hidden');
    }

    els.qcExcludedSummary.textContent = `已手动剔除 ${analysis.manualExcludedCount || 0} 孔`;
    renderPlateView(records, analysis);
    renderQcTable(analysis);
  }

  function renderQcTable(analysis) {
    els.qcTableBody.innerHTML = '';
    const onlyIssues = els.qcOnlyIssues.checked;
    const sdLimit = parseFloat(els.qcSdThreshold.value) || 0.5;

    for (const t of analysis.techReplicates) {
      const hasExcluded = t.wells.some((w) => w.excluded);
      const hasIssue = t.highSd || t.isSingle || t.allExcluded || hasExcluded;
      if (onlyIssues && !hasIssue) continue;

      const tr = document.createElement('tr');
      const pillsTd = document.createElement('td');
      const pillGroup = document.createElement('div');
      pillGroup.className = 'well-pill-group';

      t.wells.forEach((w, idx) => {
        const btn = document.createElement('button');
        btn.type = 'button';
        btn.className = `well-pill ${w.excluded ? 'excluded' : ''}`;
        const label = w.well ? `${w.well}: ` : `#${idx + 1}: `;
        btn.innerHTML = `<span>${escHtml(label)}${w.ct.toFixed(2)}</span><span>${w.excluded ? '↺' : '×'}</span>`;
        btn.title = w.excluded ? '点击恢复该复孔' : '点击剔除该复孔';
        btn.addEventListener('click', () => toggleExcludeRow(w.rowId));
        pillGroup.appendChild(btn);
      });
      pillsTd.appendChild(pillGroup);

      let statusHtml = '<span class="badge-ok">正常</span>';
      if (t.allExcluded) {
        statusHtml = '<span class="badge-warn">已全剔除 (不计入定量)</span>';
      } else if (t.highSd) {
        statusHtml = `<span class="badge-warn">SD &gt; ${sdLimit} 建议核查</span>`;
      } else if (t.hasExtremeCt) {
        statusHtml = '<span class="badge-warn">Ct 异常 (&lt;10 或 &gt;39)</span>';
      } else if (t.isSingle) {
        statusHtml = '<span class="badge-warn">单孔留存 (已剔除异常孔)</span>';
      }

      tr.innerHTML = `
        <td>${escHtml(t.sample)}</td>
        <td>${escHtml(t.group)}</td>
        <td><em>${escHtml(t.target)}</em></td>
        <td class="num">${t.nTech} / ${t.totalWells}</td>
      `;
      tr.appendChild(pillsTd);
      tr.insertAdjacentHTML(
        'beforeend',
        `
        <td class="num">${fmtNum(t.meanCt, 3)}</td>
        <td class="num">${fmtNum(t.sdCt, 3)}</td>
        <td>${statusHtml}</td>
      `
      );
      els.qcTableBody.appendChild(tr);
    }
  }

  function renderChart() {
    if (!state.analysis || !state.analysis.targetGenes.length) {
      els.chartContainer.innerHTML = '<div class="empty-state">解析数据后将在此生成可导出的科研图表</div>';
      state.currentSvg = '';
      return;
    }

    const mode = els.calcMode.value;
    const preset = els.plotYLabelPreset.value;
    let yLabel;
    if (preset === 'custom') {
      yLabel = els.plotYLabelCustom.value.trim() || 'Relative mRNA Expression (Fold change)';
    } else if (preset !== 'auto') {
      yLabel = preset;
    } else {
      const has16S = state.refGenes.some((g) => /16s/i.test(g));
      yLabel =
        mode === 'ddct'
          ? has16S
            ? 'Relative Abundance (Fold change)'
            : 'Relative mRNA Expression (Fold change)'
          : mode === 'dct'
            ? 'Relative Abundance (2⁻ΔCt)'
            : 'Value / Expression';
    }

    const testLabel = els.testMethod.options[els.testMethod.selectedIndex].text.split('(')[0].trim();
    const errText = els.plotType.value === 'bar' ? `Error bar: ${els.plotError.value.toUpperCase()}` : 'Boxplot: Median & IQR';
    const footerNote = `${testLabel} · Adjust: ${els.pAdjust.value} · ${errText} · * p<0.05, ** p<0.01, *** p<0.001, **** p<0.0001`;

    const svg = QPCRCharts.renderMultiGeneSvg(state.analysis, {
      chartType: els.plotType.value,
      errorType: els.plotError.value,
      sigStyle: els.plotSigStyle.value,
      palette: els.plotPalette.value,
      columns: parseInt(els.plotCols.value, 10) || 3,
      showPoints: els.plotShowPoints.checked,
      showNs: els.plotShowNs.checked,
      selectedGenes: state.selectedPlotGenes,
      yLabel,
      footerNote
    });

    state.currentSvg = svg;
    els.chartContainer.innerHTML = svg;
  }

  function handleParsedResult(parsed, sourceDesc) {
    state.parsed = parsed;
    if (parsed.error) {
      els.parseStatusText.textContent = '解析需要调整';
      showAlert('error', [parsed.error]);
      if (parsed.headers) {
        populateColumnSelectors(parsed.headers, parsed.mapping);
        document.getElementById('colMappingDetails').open = true;
      }
      return;
    }

    if (parsed.sheets && parsed.sheets.length > 1) {
      els.sheetPickerWrap.classList.remove('hidden');
      els.sheetSelect.innerHTML = '';
      parsed.sheets.forEach((s) => {
        const opt = document.createElement('option');
        opt.value = s;
        opt.textContent = s;
        if (s === parsed.chosenSheet) opt.selected = true;
        els.sheetSelect.appendChild(opt);
      });
    } else {
      els.sheetPickerWrap.classList.add('hidden');
    }

    populateColumnSelectors(parsed.headers, parsed.mapping);
    els.parseStatusText.textContent = `${sourceDesc} · ${parsed.format === 'wide' ? '宽表矩阵' : '长表'} · ${parsed.rowCount} 条记录`;
    rebuildControlPanelsFromParsed(parsed);
    runAnalysisAndRender();
  }

  function parseFromTextarea(overrideMapping) {
    const text = els.rawInput.value.trim();
    if (!text) return;
    state.lastFile = null;
    els.sheetPickerWrap.classList.add('hidden');
    const parsed = QPCRParser.parseText(text, overrideMapping);
    handleParsedResult(parsed, '已解析粘贴文本');
  }

  async function parseFromFile(file, preferredSheet, overrideMapping) {
    try {
      state.lastFile = file;
      const parsed = await QPCRParser.parseFile(file, preferredSheet, overrideMapping);
      handleParsedResult(parsed, `文件: ${file.name}`);
    } catch (err) {
      showAlert('error', [`读取文件失败: ${err.message || err}`]);
    }
  }

  // ---------- CSV / Clipboard Export ----------

  function buildCompCsvRows(sep = ',') {
    if (!state.analysis) return '';
    const cols = ['Target', 'Group1', 'Group2', 'n1', 'n2', 'Mean1', 'Mean2', 'FoldChange', 'log2FC', 'Test', 'StatName', 'Statistic', 'df', 'Raw_p', 'Adj_p', 'Significance'];
    const lines = [cols.join(sep)];
    const statsMap = new Map();
    for (const s of state.analysis.groupStats) statsMap.set(`${s.target}\u0000${s.group}`, s);

    for (const c of state.analysis.comparisons) {
      const s1 = statsMap.get(`${c.target}\u0000${c.group1}`);
      const s2 = statsMap.get(`${c.target}\u0000${c.group2}`);
      const row = [
        c.target,
        c.group1,
        c.group2,
        c.n1,
        c.n2,
        fmtNum(s1?.mean, 4),
        fmtNum(s2?.mean, 4),
        fmtNum(c.foldChange, 4),
        fmtNum(c.log2FC, 4),
        c.testName,
        c.statName,
        Number.isFinite(c.stat) ? c.stat.toFixed(4) : '',
        Number.isFinite(c.df) ? c.df.toFixed(2) : '',
        Number.isFinite(c.pValue) ? c.pValue.toExponential(4) : '',
        Number.isFinite(c.pAdjusted) ? c.pAdjusted.toExponential(4) : '',
        c.sig
      ].map((cell) => {
        const str = String(cell ?? '');
        return sep === ',' && (str.includes(',') || str.includes('"')) ? `"${str.replace(/"/g, '""')}"` : str;
      });
      lines.push(row.join(sep));
    }
    return lines.join('\n');
  }

  function downloadCsv(content, filename) {
    const blob = new Blob(['\uFEFF' + content], { type: 'text/csv;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  // ---------- Event Wiring ----------

  // Tabs
  document.querySelectorAll('.tab-btn').forEach((btn) => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.tab-btn').forEach((b) => b.classList.remove('active'));
      document.querySelectorAll('.tab-panel').forEach((p) => p.classList.remove('active'));
      btn.classList.add('active');
      document.getElementById(btn.dataset.tab).classList.add('active');
    });
  });

  // Paste & Input
  els.btnParse.addEventListener('click', () => parseFromTextarea());
  let pasteTimer = null;
  els.rawInput.addEventListener('input', () => {
    clearTimeout(pasteTimer);
    pasteTimer = setTimeout(() => {
      if (els.rawInput.value.trim()) parseFromTextarea();
    }, 350);
  });

  // File Dropzone
  els.dropzone.addEventListener('click', () => els.fileInput.click());
  els.fileInput.addEventListener('change', (e) => {
    const file = e.target.files[0];
    if (file) parseFromFile(file);
  });
  els.dropzone.addEventListener('dragover', (e) => {
    e.preventDefault();
    els.dropzone.classList.add('dragover');
  });
  els.dropzone.addEventListener('dragleave', () => els.dropzone.classList.remove('dragover'));
  els.dropzone.addEventListener('drop', (e) => {
    e.preventDefault();
    els.dropzone.classList.remove('dragover');
    const file = e.dataTransfer.files[0];
    if (file) parseFromFile(file);
  });

  els.sheetSelect.addEventListener('change', () => {
    if (state.lastFile) parseFromFile(state.lastFile, els.sheetSelect.value);
  });

  els.btnApplyMapping.addEventListener('click', () => {
    const override = {
      sampleIdx: parseInt(els.mapSample.value, 10),
      groupIdx: parseInt(els.mapGroup.value, 10),
      targetIdx: parseInt(els.mapTarget.value, 10),
      ctIdx: parseInt(els.mapCt.value, 10)
    };
    if (state.lastFile) {
      parseFromFile(state.lastFile, els.sheetSelect.value || undefined, override);
    } else {
      parseFromTextarea(override);
    }
  });

  // Demo & Clear buttons
  els.btnDemoQs.addEventListener('click', () => {
    els.rawInput.value = QPCRParser.DEMO_QUANTSTUDIO;
    parseFromTextarea();
  });

  els.btnDemoTwo.addEventListener('click', () => {
    els.rawInput.value = QPCRParser.DEMO_TWOGROUP_WIDE;
    parseFromTextarea();
  });

  els.btnClear.addEventListener('click', () => {
    els.rawInput.value = '';
    els.fileInput.value = '';
    state.parsed = null;
    state.lastFile = null;
    state.excludedRowIds.clear();
    state.analysis = null;
    els.qcTabBadge.classList.add('hidden');
    els.plateSection.classList.add('hidden');
    els.parseStatusText.textContent = '粘贴数据后将自动解析';
    els.sheetPickerWrap.classList.add('hidden');
    showAlert('warn', []);
    els.statsEmpty.classList.remove('hidden');
    els.statsContent.classList.add('hidden');
    els.kpiSamples.textContent = '0';
    els.kpiTargets.textContent = '0';
    els.kpiComparisons.textContent = '0';
    els.kpiSig.textContent = '0';
    els.chartContainer.innerHTML = '<div class="empty-state">解析数据后将在此生成可导出的科研图表</div>';
  });

  // Analysis control live updates
  [
    els.calcMode,
    els.controlGroupSelect,
    els.groupOrderInput,
    els.chkExcludeNtc,
    els.chkExcludeOmit,
    els.testMethod,
    els.comparisonMode,
    els.pAdjust,
    els.testScale,
    els.qcSdThreshold
  ].forEach((el) => {
    el.addEventListener('change', () => runAnalysisAndRender());
  });

  els.qcOnlyIssues.addEventListener('change', () => {
    if (state.analysis) renderQcTable(state.analysis);
  });

  els.btnResetExcluded.addEventListener('click', () => {
    state.excludedRowIds.clear();
    runAnalysisAndRender();
  });

  els.plateFormatSelect.addEventListener('change', () => {
    if (state.analysis) renderPlateView(getEffectiveRecords(), state.analysis);
  });

  // Plot controls
  [
    els.plotType,
    els.plotError,
    els.plotSigStyle,
    els.plotPalette,
    els.plotCols,
    els.plotShowPoints,
    els.plotShowNs
  ].forEach((el) => {
    el.addEventListener('change', () => renderChart());
  });

  els.plotYLabelPreset.addEventListener('change', () => {
    const isCustom = els.plotYLabelPreset.value === 'custom';
    els.plotYLabelCustom.classList.toggle('hidden', !isCustom);
    if (isCustom) els.plotYLabelCustom.focus();
    renderChart();
  });

  els.plotYLabelCustom.addEventListener('input', () => renderChart());

  // Exports
  els.btnCopyStats.addEventListener('click', async () => {
    const tsv = buildCompCsvRows('\t');
    if (!tsv) return;
    try {
      await navigator.clipboard.writeText(tsv);
      const old = els.btnCopyStats.textContent;
      els.btnCopyStats.textContent = '已复制 (可直接贴入 Excel)';
      setTimeout(() => (els.btnCopyStats.textContent = old), 1800);
    } catch {
      alert('复制失败，请使用导出 CSV 功能。');
    }
  });

  els.btnExportStatsCsv.addEventListener('click', () => {
    const csv = buildCompCsvRows(',');
    if (csv) downloadCsv(csv, 'qPCR_statistical_results.csv');
  });

  els.btnExportSamplesCsv.addEventListener('click', () => {
    if (!state.analysis) return;
    const cols = ['Sample', 'Group', 'Target', 'Mean_Ct', 'Ref_Mean_Ct', 'Delta_Ct', 'Delta_Delta_Ct', 'Relative_Expression'];
    const lines = [cols.join(',')];
    for (const r of state.analysis.sampleExpression) {
      lines.push(
        [r.sample, r.group, r.target, fmtNum(r.ct, 4), fmtNum(r.refCt, 4), fmtNum(r.deltaCt, 4), fmtNum(r.deltaDeltaCt, 4), fmtNum(r.relExpr, 5)].join(',')
      );
    }
    downloadCsv(lines.join('\n'), 'qPCR_sample_expression.csv');
  });

  els.btnExportSvg.addEventListener('click', () => {
    if (state.currentSvg) QPCRCharts.downloadSvg(state.currentSvg, 'qPCR_comparison_plot.svg');
  });

  els.btnExportPng.addEventListener('click', () => {
    if (state.currentSvg) QPCRCharts.downloadPng(state.currentSvg, 'qPCR_comparison_plot.png', 3);
  });

  // Auto-load QuantStudio demo on first visit so user sees immediate example
  els.rawInput.value = QPCRParser.DEMO_QUANTSTUDIO;
  parseFromTextarea();
})();
