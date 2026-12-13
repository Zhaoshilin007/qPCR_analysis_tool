/**
 * qPCR Smart Parser (Zero-dependency, supports QuantStudio/ABI, Bio-Rad, Generic CSV/TSV, Wide Matrices, and .xlsx)
 */

(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory();
  } else {
    root.QPCRParser = factory();
  }
}(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  const HOUSEKEEPING_HINTS = [
    'gapdh', 'actb', 'b-actin', 'beta-actin', 'β-actin', '16s', '16s rrna', '16s rdna',
    '18s', '18s rrna', 'u6', 'hprt', 'hprt1', 'rpl13a', 'rplp0', 'tbp', 'tubb', 'tubulin',
    'rps18', 'ppia', 'b2m'
  ];

  function normalizeHeader(h) {
    return String(h || '')
      .replace(/^\uFEFF/, '')
      .trim()
      .toLowerCase()
      .replace(/[\u0442\u1D1B\u03C4]/g, 't') // Cyrillic т / small cap ᴛ / Greek τ -> t (QuantStudio Cт)
      .replace(/[_\-]+/g, ' ')
      .replace(/\s+/g, ' ');
  }

  function parseNumber(val) {
    if (typeof val === 'number') return Number.isFinite(val) ? val : NaN;
    const s = String(val ?? '').trim();
    if (!s) return NaN;
    const low = s.toLowerCase();
    if (
      low === 'undetermined' ||
      low === 'na' ||
      low === 'n/a' ||
      low === 'nan' ||
      low === 'null' ||
      low === '-' ||
      low === '—' ||
      low === 'none'
    ) {
      return NaN;
    }
    const cleaned = s.replace(/,/g, '');
    const num = Number(cleaned);
    return Number.isFinite(num) ? num : NaN;
  }

  function parseBoolean(val) {
    if (typeof val === 'boolean') return val;
    const s = String(val ?? '').trim().toLowerCase();
    return s === 'true' || s === '1' || s === 'yes' || s === 'y' || s === 'omit';
  }

  function inferGroupFromSample(sampleName) {
    const s = String(sampleName || '').trim();
    if (!s) return 'Group1';
    // Strip patterns like "-1", "_2", " 3", "-rep1", "_R2", "1" at end
    let g = s
      .replace(/[\s_\-\.]+(rep|replicate|r|s)?\d+$/i, '')
      .replace(/(\D)\d+$/, '$1')
      .trim();
    if (!g) g = s;
    return g;
  }

  function detectDelimiter(lines) {
    const candidates = ['\t', ',', ';'];
    const scores = { '\t': 0, ',': 0, ';': 0 };
    const sampleLines = lines.slice(0, Math.min(lines.length, 40));
    for (const line of sampleLines) {
      if (!line || line.trim().startsWith('*') || line.trim().startsWith('#')) continue;
      for (const d of candidates) {
        const parts = splitDelimitedLine(line, d);
        if (parts.length > 1) scores[d] += parts.length;
      }
    }
    let best = '\t';
    let bestScore = -1;
    for (const d of candidates) {
      if (scores[d] > bestScore) {
        bestScore = scores[d];
        best = d;
      }
    }
    return bestScore > 0 ? best : '\t';
  }

  function splitDelimitedLine(line, delim) {
    if (delim === '\t') {
      return line.split('\t').map((c) => c.trim().replace(/^"(.*)"$/, '$1'));
    }
    const out = [];
    let cur = '';
    let inQuotes = false;
    for (let i = 0; i < line.length; i++) {
      const ch = line[i];
      if (ch === '"') {
        if (inQuotes && line[i + 1] === '"') {
          cur += '"';
          i++;
        } else {
          inQuotes = !inQuotes;
        }
      } else if (ch === delim && !inQuotes) {
        out.push(cur.trim());
        cur = '';
      } else {
        cur += ch;
      }
    }
    out.push(cur.trim());
    return out;
  }

  function textToGrid(text) {
    const normalized = String(text || '').replace(/\r\n/g, '\n').replace(/\r/g, '\n');
    const rawLines = normalized.split('\n');
    const nonEmpty = rawLines.filter((l) => l.trim().length > 0);
    const delim = detectDelimiter(nonEmpty);
    const grid = [];
    for (const line of rawLines) {
      if (!line.trim()) {
        if (grid.length > 0) grid.push([]);
        continue;
      }
      grid.push(splitDelimitedLine(line, delim));
    }
    return grid;
  }

  function findHeaderRowIndex(grid) {
    const headerKeywords = [
      'sample name', 'sample', 'samplename', 'target name', 'target', 'gene', 'detector',
      'ct', 'cq', 'cp', 'ct mean', 'cq mean', 'well', 'well position', 'task', 'omit',
      'group', 'condition', 'treatment', '样本', '样本名', '基因', '目的基因', '分组', '组别', '数值', '表达'
    ];

    let bestIdx = 0;
    let bestScore = -1;
    const limit = Math.min(grid.length, 80);

    for (let i = 0; i < limit; i++) {
      const row = grid[i];
      if (!row || row.length < 2) continue;
      const firstCell = String(row[0] || '').trim();
      if (firstCell.startsWith('*') || firstCell.startsWith('#')) continue;

      let kwHits = 0;
      let nonEmptyCells = 0;
      for (const cell of row) {
        const norm = normalizeHeader(cell);
        if (!norm) continue;
        nonEmptyCells++;
        if (headerKeywords.includes(norm) || norm === 'ct' || norm === 'cq') {
          kwHits += 3;
        } else if (headerKeywords.some((k) => norm.includes(k))) {
          kwHits += 1;
        }
      }
      const score = kwHits * 10 + nonEmptyCells;
      if (kwHits > 0 && score > bestScore) {
        bestScore = score;
        bestIdx = i;
      }
    }

    if (bestScore > 0) return bestIdx;
    // Fallback: first non-comment row with >= 2 columns
    for (let i = 0; i < limit; i++) {
      const row = grid[i];
      if (row && row.length >= 2 && !String(row[0] || '').trim().startsWith('*')) {
        return i;
      }
    }
    return 0;
  }

  function isNumericColumn(dataRows, colIdx) {
    if (colIdx < 0) return false;
    let nonEmpty = 0;
    let numCount = 0;
    const limit = Math.min(dataRows.length, 30);
    for (let r = 0; r < limit; r++) {
      const v = String(dataRows[r][colIdx] ?? '').trim();
      if (!v) continue;
      nonEmpty++;
      if (Number.isFinite(parseNumber(v)) || v.toLowerCase() === 'undetermined') numCount++;
    }
    return nonEmpty > 0 && numCount / nonEmpty >= 0.6;
  }

  function detectColumns(headers, dataRows) {
    const normHeaders = headers.map(normalizeHeader);

    function findFirst(exactList, includesList, requireText = false) {
      for (const exact of exactList) {
        const idx = normHeaders.indexOf(exact);
        if (idx !== -1 && (!requireText || !dataRows || !isNumericColumn(dataRows, idx))) return idx;
      }
      if (includesList) {
        for (const inc of includesList) {
          const idx = normHeaders.findIndex(
            (h, i) => h.includes(inc) && (!requireText || !dataRows || !isNumericColumn(dataRows, i))
          );
          if (idx !== -1) return idx;
        }
      }
      return -1;
    }

    const sampleIdx = findFirst(
      ['sample name', 'sample', 'samplename', 'sample id', '样本名', '样本名称', '样本', 'name', 'id'],
      ['sample', '样本'],
      true
    );
    const groupIdx = findFirst(
      ['group', 'condition', 'treatment', 'bio group', 'biological set name', '分组', '组别', '处理组'],
      ['group', 'condition', '分组', '组别'],
      true
    );
    let targetIdx = findFirst(
      ['marker', 'target name', 'target', 'gene', 'gene name', 'detector', 'assay', '基因', '目的基因', '基因名', '指标'],
      ['marker', 'target', 'gene', 'detector', '基因'],
      true
    );
    // If both Marker and Target exist, prefer Marker if Target is generic (e.g. "Target 1")
    const markerIdx = normHeaders.indexOf('marker');
    const rawTargetIdx = normHeaders.indexOf('target');
    if (markerIdx !== -1 && rawTargetIdx !== -1 && dataRows && dataRows.length) {
      const markerVals = new Set(dataRows.map((r) => String(r[markerIdx] ?? '').trim()).filter(Boolean));
      if (markerVals.size >= 1) {
        targetIdx = markerIdx;
      }
    }
    const ctIdx = findFirst(
      ['ct', 'cq', 'cp', 'cт', 'ct value', 'cq value', 'ct mean', 'cq mean', 'value', 'expression', 'rel expr', 'fold change', 'deltact', 'delta ct', '数值', '表达量', 'ct值'],
      ['ct mean', 'cq mean', 'ct', 'cq', 'cp', '数值', '表达']
    );
    const ctMeanIdx = findFirst(['ct mean', 'cq mean', 'mean ct', 'mean cq'], null);
    const taskIdx = findFirst(['task'], null);
    const omitIdx = findFirst(['omit'], null);
    const wellIdx = findFirst(['well position', 'well', 'pos'], null);

    return {
      sampleIdx,
      groupIdx,
      targetIdx,
      ctIdx,
      ctMeanIdx,
      taskIdx,
      omitIdx,
      wellIdx
    };
  }

  function parseGrid(grid, overrideMapping) {
    if (!grid || !grid.length) {
      return { error: '未检测到有效表格数据，请检查输入内容。' };
    }
    const headerIdx = findHeaderRowIndex(grid);
    const headers = grid[headerIdx].map((h, i) => (String(h || '').trim() ? String(h).trim() : `Col_${i + 1}`));
    const dataRows = grid.slice(headerIdx + 1).filter((r) => r && r.some((c) => String(c || '').trim() !== ''));

    if (!dataRows.length) {
      return { error: '表头下方没有检测到数据行。' };
    }

    const detected = detectColumns(headers, dataRows);
    const mapping = Object.assign({}, detected, overrideMapping || {});

    // Determine whether this is Wide Format (no target column, multiple numeric columns)
    let format = 'long';
    if (mapping.targetIdx === -1) {
      // Check how many columns after sample/group are predominantly numeric
      const excludeSet = new Set([mapping.sampleIdx, mapping.groupIdx, mapping.wellIdx, mapping.taskIdx, mapping.omitIdx].filter((i) => i >= 0));
      const candidateCols = [];
      for (let c = 0; c < headers.length; c++) {
        if (excludeSet.has(c)) continue;
        let numCount = 0;
        let nonEmpty = 0;
        for (let r = 0; r < Math.min(dataRows.length, 20); r++) {
          const v = String(dataRows[r][c] ?? '').trim();
          if (!v) continue;
          nonEmpty++;
          if (Number.isFinite(parseNumber(v)) || v.toLowerCase() === 'undetermined') numCount++;
        }
        if (nonEmpty > 0 && numCount / nonEmpty >= 0.5) {
          candidateCols.push(c);
        }
      }
      if (candidateCols.length >= 2) {
        format = 'wide';
      }
    }

    const records = [];
    if (format === 'wide') {
      const sIdx = mapping.sampleIdx >= 0 ? mapping.sampleIdx : 0;
      const gIdx = mapping.groupIdx;
      const excludeSet = new Set([sIdx, gIdx].filter((i) => i >= 0));

      for (const row of dataRows) {
        const sample = String(row[sIdx] ?? '').trim();
        if (!sample) continue;
        const group = gIdx >= 0 && String(row[gIdx] ?? '').trim() ? String(row[gIdx]).trim() : inferGroupFromSample(sample);
        for (let c = 0; c < headers.length; c++) {
          if (excludeSet.has(c)) continue;
          const target = headers[c];
          const ct = parseNumber(row[c]);
          records.push({ _rowId: records.length, sample, group, target, ct, omit: false, task: 'UNKNOWN', well: '' });
        }
      }
    } else {
      // Long format (QuantStudio / ABI / Bio-Rad / Long Excel)
      const sIdx = mapping.sampleIdx >= 0 ? mapping.sampleIdx : 0;
      const tIdx = mapping.targetIdx;
      const vIdx = mapping.ctIdx;
      if (tIdx === -1 || vIdx === -1) {
        return {
          error: `未能自动识别必须的列（当前表头: ${headers.join(', ')}）。请确保包含样本名(Sample)、基因名(Target/Gene)和数值(CT/Cq)列，或在下方手动指定列映射。`,
          headers,
          mapping,
          format
        };
      }

      for (const row of dataRows) {
        const sample = String(row[sIdx] ?? '').trim();
        const target = String(row[tIdx] ?? '').trim();
        if (!sample && !target) continue;
        const group =
          mapping.groupIdx >= 0 && String(row[mapping.groupIdx] ?? '').trim()
            ? String(row[mapping.groupIdx]).trim()
            : inferGroupFromSample(sample);
        const ct = parseNumber(row[vIdx]);
        const omit = mapping.omitIdx >= 0 ? parseBoolean(row[mapping.omitIdx]) : false;
        const task = mapping.taskIdx >= 0 ? String(row[mapping.taskIdx] ?? '').trim() : 'UNKNOWN';
        const well = mapping.wellIdx >= 0 ? String(row[mapping.wellIdx] ?? '').trim() : '';

        records.push({ _rowId: records.length, sample, group, target, ct, omit, task, well });
      }
    }

    // Guess likely reference genes and data scale (Ct vs already-normalized expression)
    const uniqueTargets = Array.from(new Set(records.map((r) => r.target).filter(Boolean)));
    const guessedRefs = uniqueTargets.filter((t) =>
      HOUSEKEEPING_HINTS.some((h) => t.toLowerCase() === h || t.toLowerCase().includes(h))
    );

    const validNums = records.map((r) => r.ct).filter((v) => Number.isFinite(v));
    const medianVal = validNums.length
      ? validNums.slice().sort((a, b) => a - b)[Math.floor(validNums.length / 2)]
      : NaN;
    // Standard qPCR Ct values are typically 10..42; if median < 10 and no housekeeping gene detected, suggest direct mode
    const looksLikeCt = Number.isFinite(medianVal) && medianVal >= 8 && medianVal <= 45;

    return {
      headers,
      headerIdx,
      mapping,
      format,
      records,
      uniqueTargets,
      guessedRefs,
      looksLikeCt,
      hasGroupCol: mapping.groupIdx >= 0,
      rowCount: records.length
    };
  }

  function parseText(text, overrideMapping) {
    const grid = textToGrid(text);
    return parseGrid(grid, overrideMapping);
  }

  // ---------- Pure-JS .xlsx Reader (using browser DecompressionStream) ----------

  async function inflateRaw(compressedUint8) {
    if (typeof DecompressionStream === 'undefined') {
      throw new Error('当前浏览器不支持原生解压 DecompressionStream，请将数据复制粘贴到文本框，或另存为 CSV/TSV 上传。');
    }
    const ds = new DecompressionStream('deflate-raw');
    const writer = ds.writable.getWriter();
    writer.write(compressedUint8);
    writer.close();
    const res = await new Response(ds.readable).arrayBuffer();
    return new Uint8Array(res);
  }

  async function unzipEntries(arrayBuffer) {
    const bytes = new Uint8Array(arrayBuffer);
    const view = new DataView(arrayBuffer);

    // Find End of Central Directory (0x06054b50)
    let eocdOffset = -1;
    const minOffset = Math.max(0, bytes.length - 65558);
    for (let i = bytes.length - 22; i >= minOffset; i--) {
      if (view.getUint32(i, true) === 0x06054b50) {
        eocdOffset = i;
        break;
      }
    }
    if (eocdOffset === -1) {
      throw new Error('无效的 .xlsx 文件格式（未找到 ZIP 目录）。');
    }

    const cdCount = view.getUint16(eocdOffset + 10, true);
    let ptr = view.getUint32(eocdOffset + 16, true);
    const decoder = new TextDecoder('utf-8');
    const entries = new Map();

    for (let i = 0; i < cdCount; i++) {
      if (view.getUint32(ptr, true) !== 0x02014b50) break;
      const compMethod = view.getUint16(ptr + 10, true);
      const compSize = view.getUint32(ptr + 20, true);
      const nameLen = view.getUint16(ptr + 28, true);
      const extraLen = view.getUint16(ptr + 30, true);
      const commentLen = view.getUint16(ptr + 32, true);
      const localHeaderOffset = view.getUint32(ptr + 42, true);
      const name = decoder.decode(bytes.subarray(ptr + 46, ptr + 46 + nameLen));
      ptr += 46 + nameLen + extraLen + commentLen;

      // Read local file header to find actual data start
      const lNameLen = view.getUint16(localHeaderOffset + 26, true);
      const lExtraLen = view.getUint16(localHeaderOffset + 28, true);
      const dataStart = localHeaderOffset + 30 + lNameLen + lExtraLen;
      const compBytes = bytes.subarray(dataStart, dataStart + compSize);

      entries.set(name, { compMethod, compBytes });
    }

    async function getText(name) {
      const entry = entries.get(name);
      if (!entry) return null;
      let raw;
      if (entry.compMethod === 0) {
        raw = entry.compBytes;
      } else if (entry.compMethod === 8) {
        raw = await inflateRaw(entry.compBytes);
      } else {
        throw new Error(`不支持的压缩方式 (${entry.compMethod})`);
      }
      return decoder.decode(raw);
    }

    return { entries, getText };
  }

  function colLettersToIndex(ref) {
    const letters = ref.replace(/\d+/g, '').toUpperCase();
    let idx = 0;
    for (let i = 0; i < letters.length; i++) {
      idx = idx * 26 + (letters.charCodeAt(i) - 64);
    }
    return idx - 1;
  }

  function parseSheetXml(xmlText, sharedStrings) {
    const parser = new DOMParser();
    const doc = parser.parseFromString(xmlText, 'application/xml');
    const rowNodes = doc.getElementsByTagName('row');
    const grid = [];

    for (let r = 0; r < rowNodes.length; r++) {
      const rowNode = rowNodes[r];
      const cells = rowNode.getElementsByTagName('c');
      const rowArr = [];
      let maxCol = -1;
      for (let c = 0; c < cells.length; c++) {
        const cell = cells[c];
        const ref = cell.getAttribute('r') || '';
        const colIdx = ref ? colLettersToIndex(ref) : c;
        const type = cell.getAttribute('t') || '';
        let val = '';

        if (type === 'inlineStr') {
          const tNodes = cell.getElementsByTagName('t');
          for (let k = 0; k < tNodes.length; k++) val += tNodes[k].textContent || '';
        } else {
          const vNode = cell.getElementsByTagName('v')[0];
          const raw = vNode ? vNode.textContent : '';
          if (type === 's') {
            const idx = parseInt(raw, 10);
            val = Number.isFinite(idx) && sharedStrings[idx] !== undefined ? sharedStrings[idx] : '';
          } else if (type === 'b') {
            val = raw === '1' ? 'TRUE' : 'FALSE';
          } else {
            val = raw;
          }
        }
        rowArr[colIdx] = val;
        if (colIdx > maxCol) maxCol = colIdx;
      }
      for (let j = 0; j <= maxCol; j++) {
        if (rowArr[j] === undefined) rowArr[j] = '';
      }
      grid.push(rowArr);
    }
    return grid;
  }

  async function parseXlsxBuffer(arrayBuffer, preferredSheetName) {
    const zip = await unzipEntries(arrayBuffer);
    const sharedXml = await zip.getText('xl/sharedStrings.xml');
    const sharedStrings = [];
    if (sharedXml) {
      const doc = new DOMParser().parseFromString(sharedXml, 'application/xml');
      const siNodes = doc.getElementsByTagName('si');
      for (let i = 0; i < siNodes.length; i++) {
        const tNodes = siNodes[i].getElementsByTagName('t');
        let txt = '';
        for (let j = 0; j < tNodes.length; j++) txt += tNodes[j].textContent || '';
        sharedStrings.push(txt);
      }
    }

    const wbXml = await zip.getText('xl/workbook.xml');
    const relsXml = await zip.getText('xl/_rels/workbook.xml.rels');
    const sheets = [];

    if (wbXml && relsXml) {
      const wbDoc = new DOMParser().parseFromString(wbXml, 'application/xml');
      const relDoc = new DOMParser().parseFromString(relsXml, 'application/xml');
      const relMap = new Map();
      const relNodes = relDoc.getElementsByTagName('Relationship');
      for (let i = 0; i < relNodes.length; i++) {
        relMap.set(relNodes[i].getAttribute('Id'), relNodes[i].getAttribute('Target'));
      }
      const sheetNodes = wbDoc.getElementsByTagName('sheet');
      for (let i = 0; i < sheetNodes.length; i++) {
        const name = sheetNodes[i].getAttribute('name');
        const rId = sheetNodes[i].getAttribute('r:id') || sheetNodes[i].getAttribute('id');
        let target = relMap.get(rId) || '';
        if (target.startsWith('/')) target = target.slice(1);
        if (!target.startsWith('xl/')) target = `xl/${target}`;
        sheets.push({ name, path: target });
      }
    } else {
      for (const path of zip.entries.keys()) {
        if (/^xl\/worksheets\/sheet\d+\.xml$/i.test(path)) {
          sheets.push({ name: path.split('/').pop(), path });
        }
      }
    }

    if (!sheets.length) {
      throw new Error('Excel 文件中未找到工作表。');
    }

    // Prioritize Results / Summary / Sheet1
    let chosen = sheets[0];
    if (preferredSheetName) {
      const found = sheets.find((s) => s.name === preferredSheetName);
      if (found) chosen = found;
    } else {
      const priority = ['results', 'summary', 'data', 'sample', 'sheet1'];
      for (const p of priority) {
        const found = sheets.find((s) => s.name.toLowerCase().includes(p));
        if (found) {
          chosen = found;
          break;
        }
      }
    }

    const sheetXml = await zip.getText(chosen.path);
    const grid = parseSheetXml(sheetXml, sharedStrings);
    return {
      sheets: sheets.map((s) => s.name),
      chosenSheet: chosen.name,
      grid
    };
  }

  async function parseFile(file, preferredSheetName, overrideMapping) {
    const nameLower = (file.name || '').toLowerCase();
    if (nameLower.endsWith('.xlsx')) {
      const buf = await file.arrayBuffer();
      const xlsx = await parseXlsxBuffer(buf, preferredSheetName);
      const parsed = parseGrid(xlsx.grid, overrideMapping);
      parsed.sheets = xlsx.sheets;
      parsed.chosenSheet = xlsx.chosenSheet;
      parsed.sourceBuffer = buf;
      return parsed;
    }

    // Check if .xls is actually text/tsv/html/xml (common for ABI/QuantStudio exports!)
    const buf = await file.arrayBuffer();
    const head = new Uint8Array(buf.slice(0, 8));
    const isOle2 =
      head[0] === 0xd0 && head[1] === 0xcf && head[2] === 0x11 && head[3] === 0xe0;
    if (isOle2) {
      return {
        error: '检测到旧版二进制 .xls (BIFF8) 文件。请直接在 Excel 中全选表格复制并粘贴到左侧输入框，或将文件另存为 .xlsx / .csv 后上传。'
      };
    }

    const text = new TextDecoder('utf-8').decode(buf);
    return parseText(text, overrideMapping);
  }

  // ---------- Sample Datasets ----------

  const DEMO_QUANTSTUDIO = `* Block Type = 96-Well 0.2-mL Block
* Chemistry = SYBR_GREEN
* Experiment File Name = 20261213_Inflammation_qPCR.eds
* Experiment Name = Cytokine_Panel_01
* Instrument Type = QuantStudio 5 System

Well\tWell Position\tOmit\tSample Name\tTarget Name\tTask\tReporter\tQuencher\tCT\tCt Mean\tCt SD
1\tA1\tFALSE\tCtrl-1\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.12\t18.15\t0.04
2\tA2\tFALSE\tCtrl-1\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.18\t18.15\t0.04
3\tA3\tFALSE\tCtrl-2\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.25\t18.29\t0.05
4\tA4\tFALSE\tCtrl-2\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.32\t18.29\t0.05
5\tA5\tFALSE\tCtrl-3\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.08\t18.11\t0.04
6\tA6\tFALSE\tCtrl-3\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.14\t18.11\t0.04
7\tA7\tFALSE\tCtrl-4\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.30\t18.28\t0.03
8\tA8\tFALSE\tCtrl-4\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.26\t18.28\t0.03
9\tA9\tFALSE\tCtrl-5\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.19\t18.21\t0.03
10\tA10\tFALSE\tCtrl-5\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.23\t18.21\t0.03
11\tB1\tFALSE\tModel-1\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.22\t18.25\t0.04
12\tB2\tFALSE\tModel-1\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.28\t18.25\t0.04
13\tB3\tFALSE\tModel-2\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.15\t18.19\t0.06
14\tB4\tFALSE\tModel-2\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.23\t18.19\t0.06
15\tB5\tFALSE\tModel-3\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.35\t18.31\t0.06
16\tB6\tFALSE\tModel-3\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.27\t18.31\t0.06
17\tB7\tFALSE\tModel-4\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.10\t18.14\t0.06
18\tB8\tFALSE\tModel-4\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.18\t18.14\t0.06
19\tB9\tFALSE\tModel-5\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.28\t18.26\t0.03
20\tB10\tFALSE\tModel-5\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.24\t18.26\t0.03
21\tC1\tFALSE\tDrug-1\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.16\t18.18\t0.03
22\tC2\tFALSE\tDrug-1\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.20\t18.18\t0.03
23\tC3\tFALSE\tDrug-2\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.29\t18.26\t0.04
24\tC4\tFALSE\tDrug-2\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.23\t18.26\t0.04
25\tC5\tFALSE\tDrug-3\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.11\t18.15\t0.06
26\tC6\tFALSE\tDrug-3\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.19\t18.15\t0.06
27\tC7\tFALSE\tDrug-4\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.24\t18.22\t0.03
28\tC8\tFALSE\tDrug-4\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.20\t18.22\t0.03
29\tC9\tFALSE\tDrug-5\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.31\t18.28\t0.04
30\tC10\tFALSE\tDrug-5\tGAPDH\tUNKNOWN\tSYBR\tNone\t18.25\t18.28\t0.04
31\tD1\tFALSE\tCtrl-1\tIL6\tUNKNOWN\tSYBR\tNone\t26.15\t26.18\t0.04
32\tD2\tFALSE\tCtrl-1\tIL6\tUNKNOWN\tSYBR\tNone\t26.21\t26.18\t0.04
33\tD3\tFALSE\tCtrl-2\tIL6\tUNKNOWN\tSYBR\tNone\t26.42\t26.39\t0.04
34\tD4\tFALSE\tCtrl-2\tIL6\tUNKNOWN\tSYBR\tNone\t26.36\t26.39\t0.04
35\tD5\tFALSE\tCtrl-3\tIL6\tUNKNOWN\tSYBR\tNone\t25.98\t26.02\t0.06
36\tD6\tFALSE\tCtrl-3\tIL6\tUNKNOWN\tSYBR\tNone\t26.06\t26.02\t0.06
37\tD7\tFALSE\tCtrl-4\tIL6\tUNKNOWN\tSYBR\tNone\t26.35\t26.32\t0.04
38\tD8\tFALSE\tCtrl-4\tIL6\tUNKNOWN\tSYBR\tNone\t26.29\t26.32\t0.04
39\tD9\tFALSE\tCtrl-5\tIL6\tUNKNOWN\tSYBR\tNone\t26.11\t26.14\t0.04
40\tD10\tFALSE\tCtrl-5\tIL6\tUNKNOWN\tSYBR\tNone\t26.17\t26.14\t0.04
41\tE1\tFALSE\tModel-1\tIL6\tUNKNOWN\tSYBR\tNone\t23.62\t23.65\t0.04
42\tE2\tFALSE\tModel-1\tIL6\tUNKNOWN\tSYBR\tNone\t23.68\t23.65\t0.04
43\tE3\tFALSE\tModel-2\tIL6\tUNKNOWN\tSYBR\tNone\t23.81\t23.85\t0.06
44\tE4\tFALSE\tModel-2\tIL6\tUNKNOWN\tSYBR\tNone\t23.89\t23.85\t0.06
45\tE5\tFALSE\tModel-3\tIL6\tUNKNOWN\tSYBR\tNone\t24.10\t24.06\t0.06
46\tE6\tFALSE\tModel-3\tIL6\tUNKNOWN\tSYBR\tNone\t24.02\t24.06\t0.06
47\tE7\tFALSE\tModel-4\tIL6\tUNKNOWN\tSYBR\tNone\t23.48\t23.51\t0.04
48\tE8\tFALSE\tModel-4\tIL6\tUNKNOWN\tSYBR\tNone\t23.54\t23.51\t0.04
49\tE9\tFALSE\tModel-5\tIL6\tUNKNOWN\tSYBR\tNone\t23.95\t23.92\t0.04
50\tE10\tFALSE\tModel-5\tIL6\tUNKNOWN\tSYBR\tNone\t23.89\t23.92\t0.04
51\tF1\tFALSE\tDrug-1\tIL6\tUNKNOWN\tSYBR\tNone\t25.12\t25.15\t0.04
52\tF2\tFALSE\tDrug-1\tIL6\tUNKNOWN\tSYBR\tNone\t25.18\t25.15\t0.04
53\tF3\tFALSE\tDrug-2\tIL6\tUNKNOWN\tSYBR\tNone\t25.44\t25.41\t0.04
54\tF4\tFALSE\tDrug-2\tIL6\tUNKNOWN\tSYBR\tNone\t25.38\t25.41\t0.04
55\tF5\tFALSE\tDrug-3\tIL6\tUNKNOWN\tSYBR\tNone\t24.95\t24.98\t0.04
56\tF6\tFALSE\tDrug-3\tIL6\tUNKNOWN\tSYBR\tNone\t25.01\t24.98\t0.04
57\tF7\tFALSE\tDrug-4\tIL6\tUNKNOWN\tSYBR\tNone\t25.30\t25.27\t0.04
58\tF8\tFALSE\tDrug-4\tIL6\tUNKNOWN\tSYBR\tNone\t25.24\t25.27\t0.04
59\tF9\tFALSE\tDrug-5\tIL6\tUNKNOWN\tSYBR\tNone\t25.55\t25.51\t0.06
60\tF10\tFALSE\tDrug-5\tIL6\tUNKNOWN\tSYBR\tNone\t25.47\t25.51\t0.06
61\tG1\tFALSE\tCtrl-1\tTNFa\tUNKNOWN\tSYBR\tNone\t24.55\t24.58\t0.04
62\tG2\tFALSE\tCtrl-1\tTNFa\tUNKNOWN\tSYBR\tNone\t24.61\t24.58\t0.04
63\tG3\tFALSE\tCtrl-2\tTNFa\tUNKNOWN\tSYBR\tNone\t24.80\t24.76\t0.06
64\tG4\tFALSE\tCtrl-2\tTNFa\tUNKNOWN\tSYBR\tNone\t24.72\t24.76\t0.06
65\tG5\tFALSE\tCtrl-3\tTNFa\tUNKNOWN\tSYBR\tNone\t24.41\t24.45\t0.06
66\tG6\tFALSE\tCtrl-3\tTNFa\tUNKNOWN\tSYBR\tNone\t24.49\t24.45\t0.06
67\tG7\tFALSE\tCtrl-4\tTNFa\tUNKNOWN\tSYBR\tNone\t24.69\t24.66\t0.04
68\tG8\tFALSE\tCtrl-4\tTNFa\tUNKNOWN\tSYBR\tNone\t24.63\t24.66\t0.04
69\tG9\tFALSE\tCtrl-5\tTNFa\tUNKNOWN\tSYBR\tNone\t24.52\t24.55\t0.04
70\tG10\tFALSE\tCtrl-5\tTNFa\tUNKNOWN\tSYBR\tNone\t24.58\t24.55\t0.04
71\tH1\tFALSE\tModel-1\tTNFa\tUNKNOWN\tSYBR\tNone\t22.90\t22.93\t0.04
72\tH2\tFALSE\tModel-1\tTNFa\tUNKNOWN\tSYBR\tNone\t22.96\t22.93\t0.04
73\tH3\tFALSE\tModel-2\tTNFa\tUNKNOWN\tSYBR\tNone\t23.08\t23.12\t0.06
74\tH4\tFALSE\tModel-2\tTNFa\tUNKNOWN\tSYBR\tNone\t23.16\t23.12\t0.06
75\tH5\tFALSE\tModel-3\tTNFa\tUNKNOWN\tSYBR\tNone\t23.35\t23.31\t0.06
76\tH6\tFALSE\tModel-3\tTNFa\tUNKNOWN\tSYBR\tNone\t23.27\t23.31\t0.06
77\tH7\tFALSE\tModel-4\tTNFa\tUNKNOWN\tSYBR\tNone\t22.84\t22.88\t0.06
78\tH8\tFALSE\tModel-4\tTNFa\tUNKNOWN\tSYBR\tNone\t22.92\t22.88\t0.06
79\tH9\tFALSE\tModel-5\tTNFa\tUNKNOWN\tSYBR\tNone\t23.19\t23.16\t0.04
80\tH10\tFALSE\tModel-5\tTNFa\tUNKNOWN\tSYBR\tNone\t23.13\t23.16\t0.04
81\tH11\tFALSE\tDrug-1\tTNFa\tUNKNOWN\tSYBR\tNone\t24.15\t24.18\t0.04
82\tH12\tFALSE\tDrug-1\tTNFa\tUNKNOWN\tSYBR\tNone\t24.21\t24.18\t0.04
83\tI1\tFALSE\tDrug-2\tTNFa\tUNKNOWN\tSYBR\tNone\t24.48\t24.44\t0.06
84\tI2\tFALSE\tDrug-2\tTNFa\tUNKNOWN\tSYBR\tNone\t24.40\t24.44\t0.06
85\tI3\tFALSE\tDrug-3\tTNFa\tUNKNOWN\tSYBR\tNone\t24.02\t24.06\t0.06
86\tI4\tFALSE\tDrug-3\tTNFa\tUNKNOWN\tSYBR\tNone\t24.10\t24.06\t0.06
87\tI5\tFALSE\tDrug-4\tTNFa\tUNKNOWN\tSYBR\tNone\t24.34\t24.31\t0.04
88\tI6\tFALSE\tDrug-4\tTNFa\tUNKNOWN\tSYBR\tNone\t24.28\t24.31\t0.04
89\tI7\tFALSE\tDrug-5\tTNFa\tUNKNOWN\tSYBR\tNone\t24.60\t24.56\t0.06
90\tI8\tFALSE\tDrug-5\tTNFa\tUNKNOWN\tSYBR\tNone\t24.52\t24.56\t0.06
91\tI9\tFALSE\tCtrl-1\tNLRP3\tUNKNOWN\tSYBR\tNone\t27.10\t27.14\t0.06
92\tI10\tFALSE\tCtrl-1\tNLRP3\tUNKNOWN\tSYBR\tNone\t27.18\t27.14\t0.06
93\tI11\tFALSE\tCtrl-2\tNLRP3\tUNKNOWN\tSYBR\tNone\t27.35\t27.32\t0.04
94\tI12\tFALSE\tCtrl-2\tNLRP3\tUNKNOWN\tSYBR\tNone\t27.29\t27.32\t0.04
95\tJ1\tFALSE\tCtrl-3\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.95\t26.98\t0.04
96\tJ2\tFALSE\tCtrl-3\tNLRP3\tUNKNOWN\tSYBR\tNone\t27.01\t26.98\t0.04
97\tJ3\tFALSE\tCtrl-4\tNLRP3\tUNKNOWN\tSYBR\tNone\t27.22\t27.20\t0.03
98\tJ4\tFALSE\tCtrl-4\tNLRP3\tUNKNOWN\tSYBR\tNone\t27.18\t27.20\t0.03
99\tJ5\tFALSE\tCtrl-5\tNLRP3\tUNKNOWN\tSYBR\tNone\t27.14\t27.16\t0.03
100\tJ6\tFALSE\tCtrl-5\tNLRP3\tUNKNOWN\tSYBR\tNone\t27.18\t27.16\t0.03
101\tJ7\tFALSE\tModel-1\tNLRP3\tUNKNOWN\tSYBR\tNone\t25.45\t25.48\t0.04
102\tJ8\tFALSE\tModel-1\tNLRP3\tUNKNOWN\tSYBR\tNone\t25.51\t25.48\t0.04
103\tJ9\tFALSE\tModel-2\tNLRP3\tUNKNOWN\tSYBR\tNone\t25.70\t25.74\t0.06
104\tJ10\tFALSE\tModel-2\tNLRP3\tUNKNOWN\tSYBR\tNone\t25.78\t25.74\t0.06
105\tJ11\tFALSE\tModel-3\tNLRP3\tUNKNOWN\tSYBR\tNone\t25.88\t25.84\t0.06
106\tJ12\tFALSE\tModel-3\tNLRP3\tUNKNOWN\tSYBR\tNone\t25.80\t25.84\t0.06
107\tK1\tFALSE\tModel-4\tNLRP3\tUNKNOWN\tSYBR\tNone\t25.35\t25.39\t0.06
108\tK2\tFALSE\tModel-4\tNLRP3\tUNKNOWN\tSYBR\tNone\t25.43\t25.39\t0.06
109\tK3\tFALSE\tModel-5\tNLRP3\tUNKNOWN\tSYBR\tNone\t25.66\t25.63\t0.04
110\tK4\tFALSE\tModel-5\tNLRP3\tUNKNOWN\tSYBR\tNone\t25.60\t25.63\t0.04
111\tK5\tFALSE\tDrug-1\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.55\t26.58\t0.04
112\tK6\tFALSE\tDrug-1\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.61\t26.58\t0.04
113\tK7\tFALSE\tDrug-2\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.82\t26.78\t0.06
114\tK8\tFALSE\tDrug-2\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.74\t26.78\t0.06
115\tK9\tFALSE\tDrug-3\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.40\t26.44\t0.06
116\tK10\tFALSE\tDrug-3\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.48\t26.44\t0.06
117\tK11\tFALSE\tDrug-4\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.70\t26.67\t0.04
118\tK12\tFALSE\tDrug-4\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.64\t26.67\t0.04
119\tL1\tFALSE\tDrug-5\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.90\t26.86\t0.06
120\tL2\tFALSE\tDrug-5\tNLRP3\tUNKNOWN\tSYBR\tNone\t26.82\t26.86\t0.06
121\tL3\tFALSE\tNTC\tIL6\tNTC\tSYBR\tNone\tUndetermined\t\t`;

  const DEMO_TWOGROUP_WIDE = `Sample\tGroup\tACTB\tCOL1A1\tMMP9\tTGFB1
NC-1\tControl\t17.42\t21.85\t24.60\t23.10
NC-2\tControl\t17.55\t22.10\t24.85\t23.35
NC-3\tControl\t17.38\t21.70\t24.45\t22.95
NC-4\tControl\t17.61\t22.05\t24.92\t23.22
NC-5\tControl\t17.49\t21.90\t24.71\t23.18
NC-6\tControl\t17.44\t21.96\t24.63\t23.04
OE-1\tTreat\t17.48\t19.95\t23.10\t21.85
OE-2\tTreat\t17.52\t20.20\t23.35\t22.05
OE-3\tTreat\t17.39\t19.80\t22.95\t21.70
OE-4\tTreat\t17.58\t20.15\t23.28\t21.95
OE-5\tTreat\t17.45\t20.05\t23.18\t21.88
OE-6\tTreat\t17.51\t20.10\t23.22\t22.12`;

  return {
    parseText,
    parseGrid,
    parseFile,
    inferGroupFromSample,
    HOUSEKEEPING_HINTS,
    DEMO_QUANTSTUDIO,
    DEMO_TWOGROUP_WIDE
  };
}));
