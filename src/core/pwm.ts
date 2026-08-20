/**
 * Position weight matrices: log-odds scoring against a background composition.
 *
 * Scores are reported three ways, because they answer different questions:
 *   raw        - bits, comparable only within one matrix
 *   normalised - (raw - min) / (max - min) in [0,1], comparable to published
 *                thresholds that are quoted on a 0-1 scale
 *   percentile - where the score falls in the host's real splice sites
 */

import { BASES, baseIndex, type Base } from './sequence.ts';

export type CountMatrix = number[][]; // [position][A,C,G,T]

export interface PwmOptions {
  pseudocount?: number;
}

export class Pwm {
  readonly length: number;
  /** log2(p / q) per position and base. */
  private readonly weights: number[][];
  readonly minScore: number;
  readonly maxScore: number;
  /** minScore with -Infinity columns replaced by their worst finite weight. */
  private readonly finiteMinScore: number;

  readonly counts: CountMatrix;
  readonly background: Record<Base, number>;

  constructor(counts: CountMatrix, background: Record<Base, number>, options: PwmOptions = {}) {
    this.counts = counts;
    this.background = background;
    const pseudocount = options.pseudocount ?? 0.25;
    if (counts.length === 0) throw new Error('Pwm: empty count matrix');
    this.length = counts.length;
    this.weights = counts.map((row, i) => {
      if (row.length !== 4) throw new Error(`Pwm: row ${i} must have 4 entries`);
      const total = row.reduce((a, b) => a + b, 0) + 4 * pseudocount;
      return row.map((c, b) => Math.log2((c + pseudocount) / total / background[BASES[b]!]));
    });
    let min = 0;
    let max = 0;
    let finiteMin = 0;
    for (const row of this.weights) {
      min += Math.min(...row);
      max += Math.max(...row);
      const finite = row.filter(Number.isFinite);
      finiteMin += finite.length > 0 ? Math.min(...finite) : 0;
    }
    this.minScore = min;
    this.maxScore = max;
    this.finiteMinScore = finiteMin;
  }

  /** Raw log-odds score in bits. Returns null if the window has a non-ACGT base. */
  score(window: string): number | null {
    if (window.length !== this.length) return null;
    let sum = 0;
    for (let i = 0; i < this.length; i++) {
      const b = baseIndex(window[i]!);
      if (b < 0) return null;
      sum += this.weights[i]![b]!;
    }
    return sum;
  }

  /**
   * Map a raw score onto [0,1] against the matrix's theoretical extremes.
   * With a zero pseudocount an unobserved base carries a weight of -Infinity, which makes
   * the lower extreme meaningless; the range is clamped to the worst finite weight so the
   * normalised scale stays usable.
   */
  normalise(raw: number): number {
    const span = this.maxScore - this.finiteMinScore;
    if (!(span > 0)) return 1;
    return Math.min(1, Math.max(0, (raw - this.finiteMinScore) / span));
  }

  scoreNormalised(window: string): number | null {
    const raw = this.score(window);
    return raw === null ? null : this.normalise(raw);
  }

  /** Information content in bits per position, relative to the background. */
  informationContent(pseudocount = 0.25): number[] {
    return this.counts.map((row) => {
      const total = row.reduce((a, b) => a + b, 0) + 4 * pseudocount;
      let ic = 0;
      for (let b = 0; b < 4; b++) {
        const p = (row[b]! + pseudocount) / total;
        if (p === 0) continue; // 0 * log(0) is 0 by convention
        ic += p * Math.log2(p / this.background[BASES[b]!]);
      }
      return ic;
    });
  }

  /** Most probable base per position, upper case when it exceeds `threshold`. */
  consensus(threshold = 0.5): string {
    return this.counts
      .map((row) => {
        const total = row.reduce((a, b) => a + b, 0) || 1;
        let best = 0;
        for (let b = 1; b < 4; b++) if (row[b]! > row[best]!) best = b;
        const letter = BASES[best]!;
        return row[best]! / total >= threshold ? letter : letter.toLowerCase();
      })
      .join('');
  }
}

/** Tally aligned, equal-length windows into a count matrix. Non-ACGT windows are skipped. */
export function countWindows(windows: Iterable<string>, length: number): { counts: CountMatrix; used: number } {
  const counts: CountMatrix = Array.from({ length }, () => [0, 0, 0, 0]);
  let used = 0;
  outer: for (const window of windows) {
    if (window.length !== length) continue;
    const indices: number[] = [];
    for (let i = 0; i < length; i++) {
      const b = baseIndex(window[i]!);
      if (b < 0) continue outer;
      indices.push(b);
    }
    for (let i = 0; i < length; i++) counts[i]![indices[i]!]!++;
    used++;
  }
  return { counts, used };
}

/** Quantile of a sorted-ascending array, using nearest-rank. */
export function quantile(sorted: readonly number[], p: number): number {
  if (sorted.length === 0) return NaN;
  const rank = Math.min(sorted.length - 1, Math.max(0, Math.ceil((p / 100) * sorted.length) - 1));
  return sorted[rank]!;
}

export function quantiles(values: number[], points: readonly number[]): Record<string, number> {
  const sorted = [...values].sort((a, b) => a - b);
  const out: Record<string, number> = {};
  for (const p of points) out[`p${p}`] = round4(quantile(sorted, p));
  return out;
}

export function round4(x: number): number {
  return Math.round(x * 1e4) / 1e4;
}
