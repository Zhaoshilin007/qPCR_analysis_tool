/**
 * qPCR Calculation & Statistical Analysis Engine (Zero-dependency, browser & Node compatible)
 * Implements:
 * - Technical replicate aggregation & SD outlier flagging
 * - 2^(-ΔΔCt) and 2^(-ΔCt) normalization (single or multi-reference geometric mean)
 * - Student's t-test, Welch's t-test, Paired t-test
 * - Mann-Whitney U (Wilcoxon rank-sum) with exact DP (small samples, no ties) & tie-corrected normal approx
 * - Wilcoxon signed-rank with exact DP (small samples, no ties) & tie-corrected normal approx
 * - One-way ANOVA & Kruskal-Wallis H test + Dunn's / pairwise post-hoc
 * - Multiple testing correction: Benjamini-Hochberg (FDR), Bonferroni, Holm
 */

(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory();
  } else {
    root.QPCRStats = factory();
  }
}(typeof self !== 'undefined' ? self : this, function () {
  'use strict';

  const EPS = 1e-12;

  // ---------- Special Mathematical Functions ----------

  function logGamma(z) {
    const g = 7;
    const p = [
      0.99999999999980993,
      676.5203681218851,
      -1259.1392167224028,
      771.32342877765313,
      -176.61502916214059,
      12.507343278686905,
      -0.13857109526572012,
      9.9843695780195716e-6,
      1.5056327351493116e-7
    ];
    if (z < 0.5) {
      return Math.log(Math.PI / Math.sin(Math.PI * z)) - logGamma(1 - z);
    }
    z -= 1;
    let x = p[0];
    for (let i = 1; i < g + 2; i++) {
      x += p[i] / (z + i);
    }
    const t = z + g + 0.5;
    return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
  }

  function betacf(a, b, x) {
    const MAXIT = 300;
    const FPMIN = 1e-30;
    const qab = a + b;
    const qap = a + 1;
    const qam = a - 1;
    let c = 1;
    let d = 1 - (qab * x) / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d;
    let h = d;
    for (let m = 1; m <= MAXIT; m++) {
      const m2 = 2 * m;
      let aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
      d = 1 + aa * d;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c;
      if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      h *= d * c;
      aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
      d = 1 + aa * d;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c;
      if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      const del = d * c;
      h *= del;
      if (Math.abs(del - 1) < 3e-14) break;
    }
    return h;
  }

  function regIncompleteBeta(x, a, b) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    const bt = Math.exp(
      logGamma(a + b) - logGamma(a) - logGamma(b) + a * Math.log(x) + b * Math.log(1 - x)
    );
    if (x < (a + 1) / (a + b + 2)) {
      return (bt * betacf(a, b, x)) / a;
    }
    return 1 - (bt * betacf(b, a, 1 - x)) / b;
  }

  function regIncompleteGammaQ(a, x) {
    if (x <= 0) return 1;
    if (x < a + 1) {
      // Series representation for P(a, x), return 1 - P
      let ap = a;
      let sum = 1 / a;
      let del = sum;
      for (let n = 1; n <= 300; n++) {
        ap += 1;
        del *= x / ap;
        sum += del;
        if (Math.abs(del) < Math.abs(sum) * 3e-14) break;
      }
      const p = sum * Math.exp(-x + a * Math.log(x) - logGamma(a));
      return Math.max(0, Math.min(1, 1 - p));
    }
    // Continued fraction for Q(a, x)
    const FPMIN = 1e-30;
    let b = x + 1 - a;
    let c = 1 / FPMIN;
    let d = 1 / b;
    let h = d;
    for (let i = 1; i <= 300; i++) {
      const an = -i * (i - a);
      b += 2;
      d = an * d + b;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      c = b + an / c;
      if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      const del = d * c;
      h *= del;
      if (Math.abs(del - 1) < 3e-14) break;
    }
    return Math.max(0, Math.min(1, Math.exp(-x + a * Math.log(x) - logGamma(a)) * h));
  }

  // High-precision erfc approximation (Numerical Recipes)
  function erfc(x) {
    const z = Math.abs(x);
    const t = 1 / (1 + 0.5 * z);
    const ans =
      t *
      Math.exp(
        -z * z -
          1.26551223 +
          t *
            (1.00002368 +
              t *
                (0.37409196 +
                  t *
                    (0.09678418 +
                      t *
                        (-0.18628806 +
                          t *
                            (0.27886807 +
                              t *
                                (-1.13520398 +
                                  t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))))
      );
    return x >= 0 ? ans : 2 - ans;
  }

  function normalCDF(z) {
    return 0.5 * erfc(-z / Math.SQRT2);
  }

  function studentTPValue(t, df) {
    if (!Number.isFinite(t) || df <= 0) return NaN;
    if (t === 0) return 1;
    const x = df / (df + t * t);
    return Math.min(1, Math.max(0, regIncompleteBeta(x, df / 2, 0.5)));
  }

  function fPValue(fStat, df1, df2) {
    if (!Number.isFinite(fStat) || df1 <= 0 || df2 <= 0) return NaN;
    if (fStat <= 0) return 1;
    const x = df2 / (df2 + df1 * fStat);
    return Math.min(1, Math.max(0, regIncompleteBeta(x, df2 / 2, df1 / 2)));
  }

  function chiSqPValue(chi2, df) {
    if (!Number.isFinite(chi2) || df <= 0) return NaN;
    if (chi2 <= 0) return 1;
    return regIncompleteGammaQ(df / 2, chi2 / 2);
  }

  // ---------- Descriptive Statistics ----------

  function cleanNumbers(arr) {
    return (arr || []).filter((v) => typeof v === 'number' && Number.isFinite(v));
  }

  function mean(arr) {
    if (!arr.length) return NaN;
    let s = 0;
    for (let i = 0; i < arr.length; i++) s += arr[i];
    return s / arr.length;
  }

  function variance(arr, ddof = 1) {
    const n = arr.length;
    if (n <= ddof) return n === 1 && ddof === 1 ? 0 : NaN;
    const m = mean(arr);
    let ss = 0;
    for (let i = 0; i < n; i++) {
      const d = arr[i] - m;
      ss += d * d;
    }
    return ss / (n - ddof);
  }

  function sd(arr) {
    return Math.sqrt(variance(arr, 1));
  }

  function sem(arr) {
    if (!arr.length) return NaN;
    return sd(arr) / Math.sqrt(arr.length);
  }

  function quantile(sorted, p) {
    const n = sorted.length;
    if (!n) return NaN;
    if (n === 1) return sorted[0];
    const pos = (n - 1) * p;
    const lo = Math.floor(pos);
    const hi = Math.ceil(pos);
    const frac = pos - lo;
    return sorted[lo] * (1 - frac) + sorted[hi] * frac;
  }

  function describe(rawArr) {
    const arr = cleanNumbers(rawArr);
    const n = arr.length;
    if (!n) {
      return { n: 0, mean: NaN, sd: NaN, sem: NaN, median: NaN, q1: NaN, q3: NaN, iqr: NaN, min: NaN, max: NaN };
    }
    const sorted = arr.slice().sort((a, b) => a - b);
    const m = mean(arr);
    const s = n > 1 ? sd(arr) : 0;
    const q1 = quantile(sorted, 0.25);
    const med = quantile(sorted, 0.5);
    const q3 = quantile(sorted, 0.75);
    return {
      n,
      mean: m,
      sd: s,
      sem: n > 0 ? s / Math.sqrt(n) : NaN,
      median: med,
      q1,
      q3,
      iqr: q3 - q1,
      min: sorted[0],
      max: sorted[n - 1]
    };
  }

  // ---------- Ranking Helper ----------

  function computeRanks(values) {
    const n = values.length;
    const indexed = values.map((v, i) => ({ v, i }));
    indexed.sort((a, b) => a.v - b.v);
    const ranks = new Array(n);
    const tieSizes = [];
    let i = 0;
    while (i < n) {
      let j = i + 1;
      while (j < n && Math.abs(indexed[j].v - indexed[i].v) <= EPS * Math.max(1, Math.abs(indexed[i].v))) {
        j++;
      }
      const count = j - i;
      if (count > 1) tieSizes.push(count);
      const avgRank = (i + 1 + j) / 2;
      for (let k = i; k < j; k++) {
        ranks[indexed[k].i] = avgRank;
      }
      i = j;
    }
    return { ranks, tieSizes };
  }

  // ---------- Two-Sample Parametric Tests ----------

  function studentTTest(xRaw, yRaw) {
    const x = cleanNumbers(xRaw);
    const y = cleanNumbers(yRaw);
    const n1 = x.length;
    const n2 = y.length;
    if (n1 < 2 || n2 < 2) {
      return { test: "Student's t-test", statName: 't', stat: NaN, df: NaN, p: NaN, note: '每组至少需要 2 个样本' };
    }
    const m1 = mean(x);
    const m2 = mean(y);
    const v1 = variance(x, 1);
    const v2 = variance(y, 1);
    const df = n1 + n2 - 2;
    const sp2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / df;
    const se = Math.sqrt(sp2 * (1 / n1 + 1 / n2));
    if (se === 0) {
      if (Math.abs(m1 - m2) <= EPS) {
        return { test: "Student's t-test", statName: 't', stat: 0, df, p: 1, note: '两组数值完全相同' };
      }
      return { test: "Student's t-test", statName: 't', stat: m1 > m2 ? Infinity : -Infinity, df, p: 0, note: '组内方差为 0' };
    }
    const t = (m1 - m2) / se;
    const p = studentTPValue(t, df);
    return { test: "Student's t-test", statName: 't', stat: t, df, p, note: '双侧等方差检验' };
  }

  function welchTTest(xRaw, yRaw) {
    const x = cleanNumbers(xRaw);
    const y = cleanNumbers(yRaw);
    const n1 = x.length;
    const n2 = y.length;
    if (n1 < 2 || n2 < 2) {
      return { test: "Welch's t-test", statName: 't', stat: NaN, df: NaN, p: NaN, note: '每组至少需要 2 个样本' };
    }
    const m1 = mean(x);
    const m2 = mean(y);
    const v1 = variance(x, 1);
    const v2 = variance(y, 1);
    const se1 = v1 / n1;
    const se2 = v2 / n2;
    const seSum = se1 + se2;
    if (seSum === 0) {
      if (Math.abs(m1 - m2) <= EPS) {
        return { test: "Welch's t-test", statName: 't', stat: 0, df: n1 + n2 - 2, p: 1, note: '两组数值完全相同' };
      }
      return { test: "Welch's t-test", statName: 't', stat: m1 > m2 ? Infinity : -Infinity, df: n1 + n2 - 2, p: 0, note: '组内方差为 0' };
    }
    const t = (m1 - m2) / Math.sqrt(seSum);
    const df = (seSum * seSum) / ((se1 * se1) / (n1 - 1) + (se2 * se2) / (n2 - 1));
    const p = studentTPValue(t, df);
    return { test: "Welch's t-test", statName: 't', stat: t, df, p, note: '双侧异方差检验' };
  }

  function pairedTTest(xRaw, yRaw) {
    const len = Math.min(xRaw.length, yRaw.length);
    const diffs = [];
    for (let i = 0; i < len; i++) {
      if (Number.isFinite(xRaw[i]) && Number.isFinite(yRaw[i])) {
        diffs.push(xRaw[i] - yRaw[i]);
      }
    }
    const n = diffs.length;
    if (n < 2 || xRaw.length !== yRaw.length) {
      return {
        test: 'Paired t-test',
        statName: 't',
        stat: NaN,
        df: NaN,
        p: NaN,
        note: xRaw.length !== yRaw.length ? '配对检验要求两组样本数一致' : '至少需要 2 对有效样本'
      };
    }
    const md = mean(diffs);
    const vd = variance(diffs, 1);
    const df = n - 1;
    const se = Math.sqrt(vd / n);
    if (se === 0) {
      return {
        test: 'Paired t-test',
        statName: 't',
        stat: md === 0 ? 0 : md > 0 ? Infinity : -Infinity,
        df,
        p: Math.abs(md) <= EPS ? 1 : 0,
        note: '配对差值无波动'
      };
    }
    const t = md / se;
    const p = studentTPValue(t, df);
    return { test: 'Paired t-test', statName: 't', stat: t, df, p, note: '配对双侧 t 检验' };
  }

  // ---------- Two-Sample Non-Parametric Tests ----------

  function exactMannWhitneyP(uMin, n1, n2) {
    const N = n1 + n2;
    const rTarget = uMin + (n1 * (n1 + 1)) / 2;
    const dpR = Array.from({ length: n1 + 1 }, () => new Float64Array(rTarget + 1));
    dpR[0][0] = 1;
    for (let r = 1; r <= N; r++) {
      const maxK = Math.min(n1, r);
      for (let k = maxK; k >= 1; k--) {
        for (let s = rTarget; s >= r; s--) {
          dpR[k][s] += dpR[k - 1][s - r];
        }
      }
    }
    let tailCount = 0;
    for (let s = 0; s <= rTarget; s++) tailCount += dpR[n1][s];
    // Total combinations C(N, n1)
    let total = 1;
    for (let i = 1; i <= n1; i++) {
      total = (total * (N - n1 + i)) / i;
    }
    const oneTail = tailCount / total;
    return Math.min(1, Math.max(0, 2 * oneTail));
  }

  function mannWhitneyU(xRaw, yRaw) {
    const x = cleanNumbers(xRaw);
    const y = cleanNumbers(yRaw);
    const n1 = x.length;
    const n2 = y.length;
    if (n1 < 1 || n2 < 1) {
      return { test: 'Wilcoxon rank-sum (Mann-Whitney U)', statName: 'U', stat: NaN, p: NaN, note: '样本量不足' };
    }
    const combined = x.concat(y);
    const N = combined.length;
    const { ranks, tieSizes } = computeRanks(combined);
    let r1 = 0;
    for (let i = 0; i < n1; i++) r1 += ranks[i];
    const u1 = r1 - (n1 * (n1 + 1)) / 2;
    const u2 = n1 * n2 - u1;
    const uMin = Math.min(u1, u2);

    if (tieSizes.length === 0 && N <= 24) {
      const p = exactMannWhitneyP(Math.round(uMin), n1, n2);
      return {
        test: 'Wilcoxon rank-sum (Mann-Whitney U)',
        statName: 'U',
        stat: uMin,
        u1,
        u2,
        p,
        note: 'Exact 双侧检验'
      };
    }

    let tieTerm = 0;
    for (let i = 0; i < tieSizes.length; i++) {
      const t = tieSizes[i];
      tieTerm += t * t * t - t;
    }
    const mu = (n1 * n2) / 2;
    const sigma = Math.sqrt(((n1 * n2) / 12) * (N + 1 - tieTerm / (N * (N - 1))));
    if (sigma === 0 || !Number.isFinite(sigma)) {
      return { test: 'Wilcoxon rank-sum (Mann-Whitney U)', statName: 'U', stat: uMin, u1, u2, p: 1, note: '所有数值相同' };
    }
    const z = Math.max(0, (Math.abs(u1 - mu) - 0.5) / sigma);
    const p = Math.min(1, Math.max(0, 2 * (1 - normalCDF(z))));
    return {
      test: 'Wilcoxon rank-sum (Mann-Whitney U)',
      statName: 'U',
      stat: uMin,
      u1,
      u2,
      z,
      p,
      note: tieSizes.length > 0 ? '正态近似 (含结校正与连续性校正)' : '正态近似 (连续性校正)'
    };
  }

  function exactSignedRankP(wMin, n) {
    const maxS = (n * (n + 1)) / 2;
    const dp = new Float64Array(wMin + 1);
    dp[0] = 1;
    for (let r = 1; r <= n; r++) {
      for (let s = wMin; s >= r; s--) {
        dp[s] += dp[s - r];
      }
    }
    let tailCount = 0;
    for (let s = 0; s <= wMin; s++) tailCount += dp[s];
    const total = Math.pow(2, n);
    return Math.min(1, Math.max(0, (2 * tailCount) / total));
  }

  function wilcoxonSignedRank(xRaw, yRaw) {
    if (xRaw.length !== yRaw.length) {
      return { test: 'Wilcoxon signed-rank', statName: 'W', stat: NaN, p: NaN, note: '配对检验要求两组样本数一致' };
    }
    const diffs = [];
    let hasZero = false;
    for (let i = 0; i < xRaw.length; i++) {
      if (Number.isFinite(xRaw[i]) && Number.isFinite(yRaw[i])) {
        const d = xRaw[i] - yRaw[i];
        if (Math.abs(d) <= EPS) {
          hasZero = true;
        } else {
          diffs.push(d);
        }
      }
    }
    const n = diffs.length;
    if (n === 0) {
      return { test: 'Wilcoxon signed-rank', statName: 'W', stat: 0, p: 1, note: '所有配对差值为 0' };
    }
    const absDiffs = diffs.map((d) => Math.abs(d));
    const { ranks, tieSizes } = computeRanks(absDiffs);
    let wPlus = 0;
    for (let i = 0; i < n; i++) {
      if (diffs[i] > 0) wPlus += ranks[i];
    }
    const totalRank = (n * (n + 1)) / 2;
    const wMinus = totalRank - wPlus;
    const wMin = Math.min(wPlus, wMinus);

    if (!hasZero && tieSizes.length === 0 && n <= 20) {
      const p = exactSignedRankP(Math.round(wMin), n);
      return { test: 'Wilcoxon signed-rank', statName: 'W', stat: wMin, wPlus, p, note: 'Exact 配对检验' };
    }

    let tieTerm = 0;
    for (let i = 0; i < tieSizes.length; i++) {
      const t = tieSizes[i];
      tieTerm += t * t * t - t;
    }
    const mu = (n * (n + 1)) / 4;
    const sigmaSq = (n * (n + 1) * (2 * n + 1)) / 24 - tieTerm / 48;
    const sigma = Math.sqrt(Math.max(0, sigmaSq));
    if (sigma === 0) {
      return { test: 'Wilcoxon signed-rank', statName: 'W', stat: wMin, wPlus, p: 1, note: '无法计算方差' };
    }
    const z = Math.max(0, (Math.abs(wPlus - mu) - 0.5) / sigma);
    const p = Math.min(1, Math.max(0, 2 * (1 - normalCDF(z))));
    return {
      test: 'Wilcoxon signed-rank',
      statName: 'W',
      stat: wMin,
      wPlus,
      z,
      p,
      note: '配对正态近似 (含结/零值与连续性校正)'
    };
  }

  // ---------- Multi-Group Omnibus & Post-hoc Tests ----------

  function oneWayAnova(groupArrays) {
    const groups = groupArrays.map(cleanNumbers).filter((g) => g.length > 0);
    const k = groups.length;
    if (k < 2) return { test: 'One-way ANOVA', statName: 'F', stat: NaN, df1: NaN, df2: NaN, p: NaN };
    let N = 0;
    let grandSum = 0;
    for (const g of groups) {
      N += g.length;
      for (const v of g) grandSum += v;
    }
    if (N <= k) {
      return { test: 'One-way ANOVA', statName: 'F', stat: NaN, df1: k - 1, df2: N - k, p: NaN, note: '样本量不足' };
    }
    const grandMean = grandSum / N;
    let ssBetween = 0;
    let ssWithin = 0;
    for (const g of groups) {
      const m = mean(g);
      ssBetween += g.length * (m - grandMean) * (m - grandMean);
      for (const v of g) {
        ssWithin += (v - m) * (v - m);
      }
    }
    const df1 = k - 1;
    const df2 = N - k;
    const msBetween = ssBetween / df1;
    const msWithin = ssWithin / df2;
    if (msWithin === 0) {
      const p = ssBetween === 0 ? 1 : 0;
      return { test: 'One-way ANOVA', statName: 'F', stat: ssBetween === 0 ? 0 : Infinity, df1, df2, p };
    }
    const fStat = msBetween / msWithin;
    const p = fPValue(fStat, df1, df2);
    return { test: 'One-way ANOVA', statName: 'F', stat: fStat, df1, df2, p, note: '组间单因素方差分析' };
  }

  function kruskalWallis(groupArrays) {
    const groups = groupArrays.map(cleanNumbers).filter((g) => g.length > 0);
    const k = groups.length;
    if (k < 2) return { test: 'Kruskal-Wallis', statName: 'H', stat: NaN, df: NaN, p: NaN };
    const flat = [];
    const lengths = [];
    for (const g of groups) {
      lengths.push(g.length);
      for (const v of g) flat.push(v);
    }
    const N = flat.length;
    if (N <= k) {
      return { test: 'Kruskal-Wallis', statName: 'H', stat: NaN, df: k - 1, p: NaN };
    }
    const { ranks, tieSizes } = computeRanks(flat);
    let offset = 0;
    let sumR2n = 0;
    const meanRanks = [];
    for (let g = 0; g < k; g++) {
      const ng = lengths[g];
      let rg = 0;
      for (let i = 0; i < ng; i++) rg += ranks[offset + i];
      offset += ng;
      sumR2n += (rg * rg) / ng;
      meanRanks.push(rg / ng);
    }
    const hRaw = (12 / (N * (N + 1))) * sumR2n - 3 * (N + 1);
    let tieSum = 0;
    for (let i = 0; i < tieSizes.length; i++) {
      const t = tieSizes[i];
      tieSum += t * t * t - t;
    }
    const denom = 1 - tieSum / (N * N * N - N);
    const H = denom > 0 ? hRaw / denom : 0;
    const df = k - 1;
    const p = chiSqPValue(H, df);
    return {
      test: 'Kruskal-Wallis',
      statName: 'H',
      stat: H,
      df,
      p,
      N,
      tieSum,
      meanRanks,
      lengths,
      note: '多组非参数秩和检验'
    };
  }

  function dunnPairwiseP(kwResult, idx1, idx2) {
    const { N, tieSum, meanRanks, lengths } = kwResult;
    const n1 = lengths[idx1];
    const n2 = lengths[idx2];
    const diff = Math.abs(meanRanks[idx1] - meanRanks[idx2]);
    const a = (N * (N + 1)) / 12 - tieSum / (12 * (N - 1));
    const se = Math.sqrt(Math.max(0, a * (1 / n1 + 1 / n2)));
    if (se === 0) return { statName: 'z', stat: 0, p: 1, test: "Dunn's test" };
    const z = diff / se;
    const p = Math.min(1, Math.max(0, 2 * (1 - normalCDF(z))));
    return { test: "Dunn's test", statName: 'z', stat: z, p, note: 'Kruskal-Wallis 事后检验' };
  }

  // ---------- Multiple Testing Correction ----------

  function adjustPValues(pValues, method = 'BH') {
    const m = pValues.length;
    if (m === 0) return [];
    const validIndices = [];
    for (let i = 0; i < m; i++) {
      if (Number.isFinite(pValues[i])) validIndices.push(i);
    }
    const k = validIndices.length;
    const out = pValues.slice();
    if (method === 'none' || k <= 1) return out;

    if (method === 'bonferroni') {
      for (const idx of validIndices) {
        out[idx] = Math.min(1, pValues[idx] * k);
      }
      return out;
    }

    if (method === 'holm') {
      const sorted = validIndices.slice().sort((a, b) => pValues[a] - pValues[b]);
      let prev = 0;
      for (let rank = 0; rank < k; rank++) {
        const idx = sorted[rank];
        const adj = Math.min(1, Math.max(prev, pValues[idx] * (k - rank)));
        out[idx] = adj;
        prev = adj;
      }
      return out;
    }

    // Benjamini-Hochberg (BH-FDR)
    const sorted = validIndices.slice().sort((a, b) => pValues[a] - pValues[b]);
    const adjVals = new Array(k);
    for (let i = 0; i < k; i++) {
      adjVals[i] = Math.min(1, (pValues[sorted[i]] * k) / (i + 1));
    }
    for (let i = k - 2; i >= 0; i--) {
      adjVals[i] = Math.min(adjVals[i], adjVals[i + 1]);
    }
    for (let i = 0; i < k; i++) {
      out[sorted[i]] = adjVals[i];
    }
    return out;
  }

  function formatSigStar(p) {
    if (!Number.isFinite(p)) return 'NA';
    if (p < 0.0001) return '****';
    if (p < 0.001) return '***';
    if (p < 0.01) return '**';
    if (p < 0.05) return '*';
    return 'ns';
  }

  // ---------- Brown-Forsythe Test (for auto test recommendation) ----------

  function brownForsytheP(groupArrays) {
    const groups = groupArrays.map(cleanNumbers).filter((g) => g.length >= 2);
    if (groups.length < 2) return NaN;
    const absDevs = groups.map((g) => {
      const sorted = g.slice().sort((a, b) => a - b);
      const med = quantile(sorted, 0.5);
      return g.map((v) => Math.abs(v - med));
    });
    return oneWayAnova(absDevs).p;
  }

  // ---------- End-to-End qPCR Normalization & Comparison Pipeline ----------

  /**
   * rows: [{ sample, group, target, ct, omit, task, well }]
   * options:
   *  - mode: 'ddct' | 'dct' | 'direct'
   *  - refGenes: string[]
   *  - controlGroup: string
   *  - sdThreshold: number (default 0.5)
   *  - excludeOmit: boolean (default true)
   *  - excludeNtc: boolean (default true)
   *  - testMethod: 'auto' | 'student' | 'welch' | 'paired_t' | 'wilcoxon' | 'paired_wilcoxon' | 'anova_student' | 'kruskal_dunn'
   *  - testScale: 'linear' | 'log2' (for ddct mode: 2^(-ddCt) vs -ddCt)
   *  - comparisonMode: 'vs_control' | 'all_pairs'
   *  - pAdjust: 'BH' | 'holm' | 'bonferroni' | 'none'
   *  - groupOrder: string[]
   */
  function isNtcRecord(r) {
    const taskLower = String(r.task || '').trim().toLowerCase();
    const sampleLower = String(r.sample || '').trim().toLowerCase();
    return (
      taskLower === 'ntc' ||
      sampleLower === 'ntc' ||
      sampleLower.startsWith('ntc-') ||
      sampleLower.startsWith('ntc_') ||
      sampleLower === 'h2o' ||
      sampleLower === 'ddh2o' ||
      sampleLower === 'water' ||
      sampleLower === 'blank'
    );
  }

  function runQpcrAnalysis(rows, options) {
    const opts = Object.assign(
      {
        mode: 'ddct',
        refGenes: [],
        controlGroup: '',
        sdThreshold: 0.5,
        excludeOmit: true,
        excludeNtc: true,
        excludedRowIds: [],
        testMethod: 'welch',
        testScale: 'linear',
        comparisonMode: 'vs_control',
        pAdjust: 'BH',
        groupOrder: []
      },
      options || {}
    );

    const excludedSet = opts.excludedRowIds instanceof Set ? opts.excludedRowIds : new Set(opts.excludedRowIds || []);
    const warnings = [];
    const filtered = [];
    let skippedUndetermined = 0;
    let skippedOmit = 0;
    let skippedNtc = 0;
    let manualExcludedCount = 0;

    rows.forEach((r, idx) => {
      const rowId = r._rowId !== undefined ? r._rowId : idx;
      if (opts.excludeOmit && r.omit) {
        skippedOmit++;
        return;
      }
      if (opts.excludeNtc && isNtcRecord(r)) {
        skippedNtc++;
        return;
      }
      if (!Number.isFinite(r.ct)) {
        skippedUndetermined++;
        return;
      }
      if (!r.sample || !r.target) return;
      const isManualExcluded = excludedSet.has(rowId);
      if (isManualExcluded) manualExcludedCount++;
      filtered.push({ ...r, _rowId: rowId, _excluded: isManualExcluded });
    });

    if (skippedUndetermined > 0) {
      warnings.push(`已自动忽略 ${skippedUndetermined} 条 Undetermined / 无效数值记录。`);
    }
    if (skippedNtc > 0) {
      warnings.push(`已排除 ${skippedNtc} 条 NTC 阴性对照孔。`);
    }
    if (manualExcludedCount > 0) {
      warnings.push(`已手动剔除 ${manualExcludedCount} 个复孔，所有统计结果与图表已同步重算。`);
    }

    // Step 1: Aggregate technical replicates per (sample, target)
    const techMap = new Map();
    const sampleGroupMap = new Map();
    const allTargetsSet = new Set();
    const allGroupsSet = new Set();

    for (const r of filtered) {
      const grp = r.group || 'Unassigned';
      sampleGroupMap.set(r.sample, grp);
      allTargetsSet.add(r.target);
      allGroupsSet.add(grp);
      const key = `${r.sample}\u0000${r.target}`;
      if (!techMap.has(key)) {
        techMap.set(key, { sample: r.sample, group: grp, target: r.target, wells: [] });
      }
      techMap.get(key).wells.push({
        rowId: r._rowId,
        well: r.well || '',
        ct: r.ct,
        excluded: r._excluded
      });
    }

    const techReplicates = [];
    const sampleTargetCt = new Map(); // sample -> Map(target -> meanCt)
    const highSdKeys = new Set();
    let highSdCount = 0;

    for (const [key, entry] of techMap.entries()) {
      const activeVals = entry.wells.filter((w) => !w.excluded).map((w) => w.ct);
      const m = activeVals.length ? mean(activeVals) : NaN;
      const s = activeVals.length > 1 ? sd(activeVals) : 0;
      const highSd = activeVals.length > 1 && s > opts.sdThreshold;
      const hasExtremeCt = opts.mode !== 'direct' && activeVals.some((v) => v < 10 || v > 39);
      const isSingle = activeVals.length === 1 && entry.wells.length > 1;
      const allExcluded = activeVals.length === 0;
      if (highSd) {
        highSdCount++;
        highSdKeys.add(key);
      }
      techReplicates.push({
        sample: entry.sample,
        group: entry.group,
        target: entry.target,
        nTech: activeVals.length,
        totalWells: entry.wells.length,
        wells: entry.wells,
        rawValues: activeVals,
        meanCt: m,
        sdCt: s,
        highSd,
        hasExtremeCt,
        isSingle,
        allExcluded
      });
      if (activeVals.length > 0) {
        if (!sampleTargetCt.has(entry.sample)) {
          sampleTargetCt.set(entry.sample, new Map());
        }
        sampleTargetCt.get(entry.sample).set(entry.target, m);
      }
    }

    if (highSdCount > 0 && opts.mode !== 'direct') {
      warnings.push(`检测到 ${highSdCount} 个复孔组合 Ct SD > ${opts.sdThreshold}，可在“技术复孔质控 (QC)”页签逐孔剔除异常孔。`);
    }

    // Determine ordered groups
    let groups = Array.from(allGroupsSet);
    if (opts.groupOrder && opts.groupOrder.length) {
      const orderSet = new Set(opts.groupOrder);
      const ordered = opts.groupOrder.filter((g) => allGroupsSet.has(g));
      const rest = groups.filter((g) => !orderSet.has(g));
      groups = ordered.concat(rest);
    }
    const controlGroup = groups.includes(opts.controlGroup) ? opts.controlGroup : groups[0] || '';

    const refSet = new Set(opts.mode === 'direct' ? [] : opts.refGenes || []);
    const allTargets = Array.from(allTargetsSet);
    const targetGenes = opts.mode === 'direct' ? allTargets : allTargets.filter((t) => !refSet.has(t));

    // Step 2: Compute Reference Ct per sample (mean of ref gene Cts = geometric mean of 2^-Ct)
    const sampleRefCt = new Map();
    if (opts.mode !== 'direct') {
      for (const [sample, tMap] of sampleTargetCt.entries()) {
        const refs = [];
        for (const refGene of refSet) {
          if (tMap.has(refGene)) refs.push(tMap.get(refGene));
        }
        if (refs.length === refSet.size && refs.length > 0) {
          sampleRefCt.set(sample, mean(refs));
        }
      }
      if (refSet.size === 0) {
        warnings.push('尚未选择内参基因（Reference Gene），将无法进行 ΔCt 归一化。');
      }
    }

    // Step 3: Per-sample normalized values
    const sampleExpression = []; // { sample, group, target, ct, refCt, deltaCt, deltaDeltaCt, relExpr, negDdCt, statValue }
    const geneGroupData = new Map(); // target -> Map(group -> [{ sample, plotVal, statVal, deltaCt, deltaDeltaCt, relExpr }])

    for (const target of targetGenes) {
      const gMap = new Map();
      for (const g of groups) gMap.set(g, []);

      // First compute deltaCt for each sample
      const tempRows = [];
      for (const [sample, tMap] of sampleTargetCt.entries()) {
        if (!tMap.has(target)) continue;
        const val = tMap.get(target);
        const group = sampleGroupMap.get(sample);

        if (opts.mode === 'direct') {
          tempRows.push({ sample, group, target, rawVal: val, deltaCt: val });
        } else {
          if (!sampleRefCt.has(sample)) continue;
          const refCt = sampleRefCt.get(sample);
          const deltaCt = val - refCt;
          tempRows.push({ sample, group, target, ct: val, refCt, deltaCt });
        }
      }

      // Control group mean deltaCt
      const ctrlDeltaCts = tempRows.filter((r) => r.group === controlGroup).map((r) => r.deltaCt);
      const ctrlMeanDeltaCt = ctrlDeltaCts.length ? mean(ctrlDeltaCts) : 0;

      for (const r of tempRows) {
        let deltaDeltaCt = NaN;
        let relExpr = NaN;
        let negDdCt = NaN;
        let statVal = NaN;
        let plotVal = NaN;

        if (opts.mode === 'direct') {
          relExpr = r.rawVal;
          plotVal = r.rawVal;
          statVal = r.rawVal;
        } else if (opts.mode === 'dct') {
          relExpr = Math.pow(2, -r.deltaCt);
          negDdCt = -r.deltaCt;
          plotVal = relExpr;
          statVal = opts.testScale === 'log2' ? negDdCt : relExpr;
        } else {
          // ddct
          deltaDeltaCt = r.deltaCt - ctrlMeanDeltaCt;
          relExpr = Math.pow(2, -deltaDeltaCt);
          negDdCt = -deltaDeltaCt;
          plotVal = relExpr;
          statVal = opts.testScale === 'log2' ? negDdCt : relExpr;
        }

        const record = {
          sample: r.sample,
          group: r.group,
          target: r.target,
          ct: r.ct,
          refCt: r.refCt,
          deltaCt: opts.mode === 'direct' ? NaN : r.deltaCt,
          deltaDeltaCt,
          relExpr,
          negDdCt,
          plotVal,
          statVal
        };
        sampleExpression.push(record);
        if (gMap.has(r.group)) gMap.get(r.group).push(record);
      }

      geneGroupData.set(target, gMap);
    }

    // Step 4: Statistical Comparisons per Target Gene
    const groupStats = [];
    const comparisons = [];
    const omnibusResults = [];

    for (const target of targetGenes) {
      const gMap = geneGroupData.get(target);
      const ctrlList = (gMap.get(controlGroup) || []).map((x) => x.plotVal);
      const ctrlMean = ctrlList.length ? mean(ctrlList) : NaN;

      for (const g of groups) {
        const items = gMap.get(g) || [];
        const plotVals = items.map((x) => x.plotVal);
        const statVals = items.map((x) => x.statVal);
        const desc = describe(plotVals);
        const statDesc = describe(statVals);
        const fcVsCtrl =
          Number.isFinite(ctrlMean) && ctrlMean !== 0 && Number.isFinite(desc.mean)
            ? desc.mean / ctrlMean
            : desc.mean;
        groupStats.push({
          target,
          group: g,
          isControl: g === controlGroup,
          ...desc,
          statMean: statDesc.mean,
          statSd: statDesc.sd,
          foldChange: fcVsCtrl,
          log2FC: fcVsCtrl > 0 ? Math.log2(fcVsCtrl) : NaN
        });
      }

      // Build pair list
      const pairs = [];
      if (groups.length >= 2) {
        if (opts.comparisonMode === 'all_pairs') {
          for (let i = 0; i < groups.length; i++) {
            for (let j = i + 1; j < groups.length; j++) {
              pairs.push([groups[i], groups[j]]);
            }
          }
        } else {
          for (const g of groups) {
            if (g !== controlGroup) pairs.push([controlGroup, g]);
          }
        }
      }

      // Omnibus if >2 groups
      const groupStatArrays = groups.map((g) => (gMap.get(g) || []).map((x) => x.statVal));
      let kwRes = null;
      let anovaRes = null;
      if (groups.length >= 3) {
        anovaRes = oneWayAnova(groupStatArrays);
        kwRes = kruskalWallis(groupStatArrays);
        const useKw = opts.testMethod === 'kruskal_dunn' || opts.testMethod === 'wilcoxon';
        omnibusResults.push({
          target,
          anova: anovaRes,
          kruskal: kwRes,
          primary: useKw ? kwRes : anovaRes
        });
      }

      // Determine actual test for auto mode per gene
      let resolvedMethod = opts.testMethod;
      if (resolvedMethod === 'auto') {
        const minN = Math.min(...groupStatArrays.map((a) => a.length));
        if (groups.length >= 3) {
          const bfP = brownForsytheP(groupStatArrays);
          resolvedMethod = minN < 4 ? 'kruskal_dunn' : Number.isFinite(bfP) && bfP < 0.05 ? 'welch' : 'anova_student';
        } else {
          const bfP = brownForsytheP(groupStatArrays);
          resolvedMethod = minN < 4 ? 'wilcoxon' : Number.isFinite(bfP) && bfP < 0.05 ? 'welch' : 'student';
        }
      }

      const rawCompsForGene = [];
      for (const [gA, gB] of pairs) {
        const itemsA = gMap.get(gA) || [];
        const itemsB = gMap.get(gB) || [];
        const valsA = itemsA.map((x) => x.statVal);
        const valsB = itemsB.map((x) => x.statVal);
        const plotA = itemsA.map((x) => x.plotVal);
        const plotB = itemsB.map((x) => x.plotVal);

        let res;
        if (resolvedMethod === 'student' || resolvedMethod === 'anova_student') {
          res = studentTTest(valsA, valsB);
        } else if (resolvedMethod === 'welch') {
          res = welchTTest(valsA, valsB);
        } else if (resolvedMethod === 'paired_t') {
          res = pairedTTest(valsA, valsB);
        } else if (resolvedMethod === 'wilcoxon') {
          res = mannWhitneyU(valsA, valsB);
        } else if (resolvedMethod === 'paired_wilcoxon') {
          res = wilcoxonSignedRank(valsA, valsB);
        } else if (resolvedMethod === 'kruskal_dunn') {
          if (kwRes && groups.length >= 3) {
            const i1 = groups.indexOf(gA);
            const i2 = groups.indexOf(gB);
            res = dunnPairwiseP(kwRes, i1, i2);
          } else {
            res = mannWhitneyU(valsA, valsB);
          }
        } else {
          res = welchTTest(valsA, valsB);
        }

        const mPlotA = mean(plotA);
        const mPlotB = mean(plotB);
        const fc = Number.isFinite(mPlotA) && mPlotA !== 0 ? mPlotB / mPlotA : NaN;
        const log2FC = Number.isFinite(fc) && fc > 0 ? Math.log2(fc) : NaN;

        rawCompsForGene.push({
          target,
          group1: gA,
          group2: gB,
          n1: valsA.length,
          n2: valsB.length,
          mean1: mPlotA,
          mean2: mPlotB,
          foldChange: fc,
          log2FC,
          testName: res.test,
          statName: res.statName,
          stat: res.stat,
          df: res.df,
          pValue: res.p,
          note: res.note || ''
        });
      }

      // Apply multiple testing correction within this gene (when >= 2 comparisons, or as configured)
      const pList = rawCompsForGene.map((c) => c.pValue);
      const pAdjList = adjustPValues(pList, opts.pAdjust);
      for (let i = 0; i < rawCompsForGene.length; i++) {
        const c = rawCompsForGene[i];
        c.pAdjusted = pAdjList[i];
        c.pDisplay = rawCompsForGene.length > 1 && opts.pAdjust !== 'none' ? c.pAdjusted : c.pValue;
        c.sig = formatSigStar(c.pDisplay);
        comparisons.push(c);
      }
    }

    return {
      warnings,
      groups,
      controlGroup,
      allTargets,
      targetGenes,
      refGenes: Array.from(refSet),
      highSdCount,
      manualExcludedCount,
      highSdKeys: Array.from(highSdKeys),
      techReplicates,
      sampleExpression,
      geneGroupData,
      groupStats,
      omnibusResults,
      comparisons
    };
  }

  return {
    logGamma,
    regIncompleteBeta,
    regIncompleteGammaQ,
    normalCDF,
    studentTPValue,
    fPValue,
    chiSqPValue,
    mean,
    variance,
    sd,
    sem,
    describe,
    studentTTest,
    welchTTest,
    pairedTTest,
    mannWhitneyU,
    wilcoxonSignedRank,
    oneWayAnova,
    kruskalWallis,
    adjustPValues,
    formatSigStar,
    isNtcRecord,
    runQpcrAnalysis
  };
}));
