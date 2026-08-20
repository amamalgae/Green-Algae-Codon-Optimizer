/** The host splice model: the portable, versioned data the whole tool runs on. */

import type { Base } from './sequence.ts';
import type { CountMatrix } from './pwm.ts';

export interface PwmSpec {
  /** [start, end) offsets relative to the intron, negative = exonic. Length must equal counts.length. */
  window: [number, number];
  /** Index within the window where the core dinucleotide starts. */
  coreOffset: number;
  /** Dinucleotides accepted at coreOffset. Windows matching none are never scored. */
  coreMotifs: string[];
  counts: CountMatrix;
  pseudocount: number;
}

export interface BranchPointSpec {
  length: number;
  /** [start, end] relative to the last intron base, both negative. */
  searchWindow: [number, number];
  branchAOffset: number;
  counts: CountMatrix;
  pseudocount: number;
}

export interface CalibrationEntry {
  trueQuantiles: Record<string, number>;
  decoyQuantiles: Record<string, number>;
  recommendedThreshold: number;
  fpPerKb: number;
  /**
   * Probability that a real site outscores a random decoy. This is the single number that
   * says how much the matrix is worth; a PWM near 0.5 cannot separate anything.
   */
  auc: number;
  /** Threshold and cost at a range of sensitivities, so the operating point is a visible choice. */
  thresholdCurve: Array<{ sensitivity: number; threshold: number; fpPerKb: number }>;
  nTrue: number;
  nDecoy: number;
}

export interface SpliceModel {
  schemaVersion: 1;
  id: string;
  organism: string;
  provenance: {
    source: string;
    nIntrons: number;
    nCds: number;
    builtAt: string;
    builtBy: string;
    note?: string;
  };
  background: Record<Base, number>;
  donor: PwmSpec;
  acceptor: PwmSpec;
  branchPoint?: BranchPointSpec;
  polyPyrimidine?: { window: [number, number]; minPyrimidineFraction: number };
  intronLength: {
    min: number; p1: number; p5: number; median: number; p95: number; p99: number; max: number;
  };
  calibration: {
    donor: CalibrationEntry;
    acceptor: CalibrationEntry;
    branchPoint?: CalibrationEntry;
  };
  codonUsage: Record<string, number>;
  polyASignals?: string[];
  extraForbiddenMotifs?: string[];
}

/** Structural checks that the JSON Schema cannot express (cross-field consistency). */
export function validateModel(model: SpliceModel): void {
  const problems: string[] = [];
  if (model.schemaVersion !== 1) problems.push(`unsupported schemaVersion ${model.schemaVersion}`);
  for (const name of ['donor', 'acceptor'] as const) {
    const spec = model[name];
    const width = spec.window[1] - spec.window[0];
    if (width !== spec.counts.length) {
      problems.push(`${name}: window width ${width} != counts length ${spec.counts.length}`);
    }
    if (spec.coreOffset < 0 || spec.coreOffset + 2 > spec.counts.length) {
      problems.push(`${name}: coreOffset ${spec.coreOffset} outside window`);
    }
    if (spec.coreMotifs.length === 0) problems.push(`${name}: coreMotifs is empty`);
  }
  // Backgrounds are stored rounded for readability, so the tolerance has to allow for that
  // while still catching a genuinely unnormalised composition.
  const total = Object.values(model.background).reduce((a, b) => a + b, 0);
  if (Math.abs(total - 1) > 1e-3) problems.push(`background sums to ${total}, expected 1`);
  if (problems.length > 0) throw new Error(`invalid splice model "${model.id}":\n  ${problems.join('\n  ')}`);
}
