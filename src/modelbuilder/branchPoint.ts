/**
 * Branch-point motif discovery by expectation maximisation.
 *
 * Green algae have no established branch-point consensus and annotations carry no
 * branch-point position, so the motif is learned de novo from the 3' end of real introns
 * under a one-occurrence-per-sequence model. Several seeded restarts are run and the best
 * likelihood wins, which keeps the result deterministic for a given seed.
 */

import { BASES, baseIndex } from '../core/sequence.ts';
import type { CountMatrix } from '../core/pwm.ts';

export interface BranchPointResult {
  counts: CountMatrix;
  /** Offset of the most adenosine-rich motif position, the presumptive branched A. */
  branchAOffset: number;
  /** Mean start offset of the motif within the search window. */
  meanOffset: number;
  logLikelihood: number;
  nSequences: number;
}

export function learnBranchPoint(
  windows: readonly string[],
  motifLength: number,
  options: { restarts?: number; iterations?: number; seed?: number; pseudocount?: number } = {},
): BranchPointResult | null {
  const restarts = options.restarts ?? 5;
  const iterations = options.iterations ?? 60;
  const pseudocount = options.pseudocount ?? 0.25;

  const encoded: number[][] = [];
  for (const window of windows) {
    const row: number[] = [];
    let ok = true;
    for (const ch of window) {
      const b = baseIndex(ch);
      if (b < 0) { ok = false; break; }
      row.push(b);
    }
    if (ok && row.length >= motifLength) encoded.push(row);
  }
  if (encoded.length === 0) return null;

  const width = encoded[0]!.length;
  const starts = width - motifLength + 1;
  const background = backgroundOf(encoded);

  let best: { probs: number[][]; counts: CountMatrix; logLikelihood: number; meanOffset: number } | null = null;

  for (let restart = 0; restart < restarts; restart++) {
    const random = mulberry32((options.seed ?? 1) * 1000 + restart);
    let probs = randomProbs(motifLength, background, random);
    let logLikelihood = -Infinity;
    let counts: CountMatrix = [];
    let meanOffset = 0;

    for (let iteration = 0; iteration < iterations; iteration++) {
      counts = Array.from({ length: motifLength }, () => [0, 0, 0, 0]);
      let ll = 0;
      let offsetSum = 0;

      for (const seq of encoded) {
        const posterior = new Array<number>(starts);
        let total = 0;
        for (let s = 0; s < starts; s++) {
          let logRatio = 0;
          for (let k = 0; k < motifLength; k++) {
            const b = seq[s + k]!;
            logRatio += Math.log(probs[k]![b]! / background[b]!);
          }
          const weight = Math.exp(logRatio);
          posterior[s] = weight;
          total += weight;
        }
        if (!(total > 0) || !Number.isFinite(total)) continue;
        ll += Math.log(total / starts);
        for (let s = 0; s < starts; s++) {
          const z = posterior[s]! / total;
          if (z < 1e-12) continue;
          offsetSum += z * s;
          for (let k = 0; k < motifLength; k++) counts[k]![seq[s + k]!]! += z;
        }
      }

      probs = counts.map((row) => {
        const sum = row.reduce((a, b) => a + b, 0) + 4 * pseudocount;
        return row.map((c) => (c + pseudocount) / sum);
      });
      meanOffset = offsetSum / encoded.length;
      if (Math.abs(ll - logLikelihood) < 1e-6) { logLikelihood = ll; break; }
      logLikelihood = ll;
    }

    if (best === null || logLikelihood > best.logLikelihood) {
      best = { probs, counts, logLikelihood, meanOffset };
    }
  }
  if (best === null) return null;

  let branchAOffset = 0;
  for (let k = 1; k < motifLength; k++) {
    if (best.probs[k]![0]! > best.probs[branchAOffset]![0]!) branchAOffset = k;
  }

  return {
    counts: best.counts.map((row) => row.map((c) => Math.round(c * 100) / 100)),
    branchAOffset,
    meanOffset: Math.round(best.meanOffset * 100) / 100,
    logLikelihood: Math.round(best.logLikelihood * 100) / 100,
    nSequences: encoded.length,
  };
}

function backgroundOf(encoded: readonly number[][]): number[] {
  const counts = [1, 1, 1, 1];
  let total = 4;
  for (const seq of encoded) for (const b of seq) { counts[b]!++; total++; }
  return counts.map((c) => c / total);
}

function randomProbs(length: number, background: readonly number[], random: () => number): number[][] {
  return Array.from({ length }, () => {
    const row = BASES.map((_, b) => background[b]! + 0.35 * random());
    const sum = row.reduce((a, b) => a + b, 0);
    return row.map((v) => v / sum);
  });
}

/** Small deterministic PRNG, so a given seed always reproduces the same model. */
function mulberry32(seed: number): () => number {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6d2b79f5) >>> 0;
    let t = state;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
