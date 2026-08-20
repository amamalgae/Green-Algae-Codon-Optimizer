/**
 * Builds cryptic introns from paired donor and acceptor hits.
 *
 * Lone hits are too numerous to act on: even at 80% sensitivity the calibration puts
 * roughly two donors per kb in ordinary coding sequence. What matters is whether a pair
 * could actually be spliced out, so candidates must also satisfy the host's intron length
 * distribution, carry a branch point and a polypyrimidine tract, and the consequence of
 * removing them is reported rather than left implied.
 */

import { Pwm } from './pwm.ts';
import { translate } from './sequence.ts';
import type { SpliceModel } from './model.ts';
import type { CompiledModel, SiteHit } from './scanSplice.ts';

export interface Domain {
  name: string;
  /** 1-based inclusive residue positions. */
  start: number;
  end: number;
}

export interface Layout {
  combined: string;
  /** Index of the CDS within `combined`; non-zero when 5' context was supplied. */
  cdsStart: number;
  cdsEnd: number;
  domains?: Domain[];
}

export type ConsequenceKind = 'in-frame-deletion' | 'frameshift' | 'start-lost' | 'outside-cds';

export interface Consequence {
  kind: ConsequenceKind;
  removedNt: number;
  /** 1-based inclusive residues removed, for an in-frame deletion. */
  lostResidues: [number, number] | null;
  /** 1-based residue of the first premature stop, for a frameshift. */
  prematureStopAt: number | null;
  /** Length of the protein still produced, as a fraction of the intact one. */
  productFraction: number;
  affectedDomains: string[];
}

export interface CrypticIntron {
  donor: SiteHit;
  acceptor: SiteHit;
  /** Inclusive bounds within `combined`. */
  start: number;
  end: number;
  length: number;
  branchPoint: { normalised: number; offsetFrom3Prime: number; window: string } | null;
  pyrimidineFraction: number;
  lengthPrior: number;
  score: number;
  consequence: Consequence;
}

export interface PairWeights {
  donor: number;
  acceptor: number;
  branchPoint: number;
  polyPyrimidine: number;
  length: number;
}

/**
 * The branch-point term is deliberately light: the motif learned from A. protothecoides
 * carries only about 3 bits, so it can support a ranking but must not drive one.
 */
export const DEFAULT_PAIR_WEIGHTS: PairWeights = {
  donor: 0.35, acceptor: 0.35, branchPoint: 0.10, polyPyrimidine: 0.10, length: 0.10,
};

export interface PairOptions {
  weights?: Partial<PairWeights>;
  /** Minimum composite score to report. */
  minScore?: number;
  maxCandidates?: number;
}

export function findCrypticIntrons(
  layout: Layout,
  hits: readonly SiteHit[],
  compiled: CompiledModel,
  options: PairOptions = {},
): CrypticIntron[] {
  const weights = { ...DEFAULT_PAIR_WEIGHTS, ...options.weights };
  const model = compiled.model;
  const donors = hits.filter((h) => h.type === 'donor').sort((a, b) => a.boundary - b.boundary);
  const acceptors = hits.filter((h) => h.type === 'acceptor').sort((a, b) => a.boundary - b.boundary);
  const branchPwm = model.branchPoint
    ? new Pwm(model.branchPoint.counts, model.background, { pseudocount: model.branchPoint.pseudocount })
    : null;

  const { min, max } = model.intronLength;
  const candidates: CrypticIntron[] = [];

  for (const donor of donors) {
    for (const acceptor of acceptors) {
      const length = acceptor.boundary - donor.boundary + 1;
      if (length < min) continue;
      if (length > max) break; // acceptors are sorted, so everything further is longer still
      const prior = lengthPrior(length, model.intronLength);
      if (prior === 0) continue;

      const intron = layout.combined.slice(donor.boundary, acceptor.boundary + 1);
      const branchPoint = branchPwm === null ? null : bestBranchPoint(intron, branchPwm, model);
      const pyrimidineFraction = pyrimidines(intron, model);

      const score =
        weights.donor * donor.normalised +
        weights.acceptor * acceptor.normalised +
        weights.branchPoint * (branchPoint?.normalised ?? 0) +
        weights.polyPyrimidine * Math.min(1, pyrimidineFraction / Math.max(0.01, model.polyPyrimidine?.minPyrimidineFraction ?? 0.5)) +
        weights.length * prior;

      if (options.minScore !== undefined && score < options.minScore) continue;

      candidates.push({
        donor,
        acceptor,
        start: donor.boundary,
        end: acceptor.boundary,
        length,
        branchPoint,
        pyrimidineFraction: round4(pyrimidineFraction),
        lengthPrior: prior,
        score: round4(score),
        consequence: consequenceOf(layout, donor.boundary, acceptor.boundary),
      });
    }
  }

  candidates.sort((a, b) => b.score - a.score);
  return options.maxCandidates === undefined ? candidates : candidates.slice(0, options.maxCandidates);
}

/** Full weight inside the bulk of the host distribution, tapering through its tails. */
export function lengthPrior(length: number, distribution: SpliceModel['intronLength']): number {
  const { min, p1, p5, p95, p99, max } = distribution;
  if (length < min || length > max) return 0;
  if (length >= p5 && length <= p95) return 1;
  if (length >= p1 && length <= p99) return 0.5;
  return 0.2;
}

function bestBranchPoint(
  intron: string,
  pwm: Pwm,
  model: SpliceModel,
): { normalised: number; offsetFrom3Prime: number; window: string } | null {
  const spec = model.branchPoint;
  if (spec === undefined) return null;
  const [from, to] = spec.searchWindow;
  const start = Math.max(0, intron.length + from);
  const end = Math.min(intron.length, intron.length + to + 1);
  let best: { normalised: number; offsetFrom3Prime: number; window: string } | null = null;
  for (let i = start; i + pwm.length <= end; i++) {
    const window = intron.slice(i, i + pwm.length);
    const raw = pwm.score(window);
    if (raw === null) continue;
    const normalised = pwm.normalise(raw);
    if (best === null || normalised > best.normalised) {
      best = { normalised: round4(normalised), offsetFrom3Prime: i - intron.length, window };
    }
  }
  return best;
}

function pyrimidines(intron: string, model: SpliceModel): number {
  const [from, to] = model.polyPyrimidine?.window ?? [-25, -5];
  const region = intron.slice(Math.max(0, intron.length + from), Math.max(0, intron.length + to));
  if (region.length === 0) return 0;
  let count = 0;
  for (const ch of region) if (ch === 'C' || ch === 'T') count++;
  return count / region.length;
}

/** What the transcript encodes if this intron is spliced out. */
export function consequenceOf(layout: Layout, start: number, end: number): Consequence {
  const removedNt = end - start + 1;
  const reference = proteinOf(layout.combined, layout.cdsStart);
  const spliced = layout.combined.slice(0, start) + layout.combined.slice(end + 1);
  const removedBeforeCds = Math.max(0, Math.min(end + 1, layout.cdsStart) - Math.min(start, layout.cdsStart));
  const newCdsStart = layout.cdsStart - removedBeforeCds;

  if (end < layout.cdsStart || start >= layout.cdsEnd) {
    return {
      kind: 'outside-cds', removedNt, lostResidues: null, prematureStopAt: null,
      productFraction: 1, affectedDomains: [],
    };
  }
  if (start <= layout.cdsStart + 2 && end >= layout.cdsStart) {
    return {
      kind: 'start-lost', removedNt, lostResidues: null, prematureStopAt: null,
      productFraction: 0, affectedDomains: [],
    };
  }

  const product = proteinOf(spliced, newCdsStart);
  const productFraction = reference.length === 0 ? 0 : round4(product.length / reference.length);

  if (removedNt % 3 !== 0) {
    // The frame breaks at the junction, so translation runs into the first stop it meets.
    const stopResidue = product.length + 1;
    return {
      kind: 'frameshift', removedNt, lostResidues: null, prematureStopAt: stopResidue,
      productFraction,
      affectedDomains: domainsOverlapping(layout, product.length + 1, reference.length),
    };
  }

  const firstLost = Math.floor((start - layout.cdsStart) / 3) + 1;
  const lastLost = Math.ceil((end + 1 - layout.cdsStart) / 3);
  return {
    kind: 'in-frame-deletion', removedNt, lostResidues: [firstLost, lastLost], prematureStopAt: null,
    productFraction,
    affectedDomains: domainsOverlapping(layout, firstLost, lastLost),
  };
}

/** Translation from `start` to the first stop codon, exclusive of the stop. */
function proteinOf(seq: string, start: number): string {
  const protein = translate(seq.slice(start));
  const stop = protein.indexOf('*');
  return stop === -1 ? protein : protein.slice(0, stop);
}

function domainsOverlapping(layout: Layout, from: number, to: number): string[] {
  return (layout.domains ?? [])
    .filter((domain) => domain.start <= to && domain.end >= from)
    .map((domain) => domain.name);
}

function round4(x: number): number {
  return Math.round(x * 1e4) / 1e4;
}
