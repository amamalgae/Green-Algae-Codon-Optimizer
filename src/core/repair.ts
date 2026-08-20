/**
 * Minimal-edit repair: removes cryptic splice sites by synonymous substitution.
 *
 * The input has already been codon-optimised by something else, so the goal is not to
 * re-optimise it. Every edit is the smallest synonymous change that drops one site below
 * threshold without creating another, and the protein is asserted unchanged before the
 * result is returned.
 */

import { CODON_TABLE, SYNONYMOUS, gcFraction, translate } from './sequence.ts';
import { cai, countCodons, relativeAdaptiveness } from './codonUsage.ts';
import { findMotifs, longestHomopolymer, longestRepeat, windowedGc, DEFAULT_ENZYMES } from './constraints.ts';
import { scanSites, type CompiledModel } from './scanSplice.ts';
import { analyze, type AnalysisInput, type Analysis } from './analyze.ts';
import type { SpliceModel } from './model.ts';
import type { CrypticIntron } from './pairIntron.ts';
import type { PairOptions } from './pairIntron.ts';
import type { ScanOptions } from './scanSplice.ts';

export interface CostWeights {
  ntChanged: number;
  caiDrop: number;
  gcExtreme: number;
  repeat: number;
  homopolymer: number;
  forbidden: number;
  fivePrime: number;
}

export const DEFAULT_COST_WEIGHTS: CostWeights = {
  ntChanged: 1, caiDrop: 40, gcExtreme: 60, repeat: 4, homopolymer: 8, forbidden: 500, fivePrime: 25,
};

export interface RepairOptions extends ScanOptions, PairOptions {
  /** Lowest relative adaptiveness a substituted codon may have, in either host. */
  rareCodonFloor?: number;
  /** Codons at the 5' end are expensive to touch: the input's folding was tuned there. */
  fivePrimeProtectedNt?: number;
  maxCodonsPerEdit?: number;
  maxIterations?: number;
  /** Cost weights for choosing between acceptable edits. Pairing weights stay under `weights`. */
  costWeights?: Partial<CostWeights>;
  enzymes?: Record<string, string>;
  forbiddenMotifs?: Record<string, string>;
  /** Also repair strong lone donors, not only paired cryptic introns. */
  includeLoneDonors?: boolean;
}

export interface AppliedEdit {
  /** 0-based codon index within the CDS. */
  codonIndex: number;
  from: string;
  to: string;
  aminoAcid: string;
  ntChanged: number;
  cost: number;
  reason: string;
}

export interface Unfixable {
  reason: string;
  description: string;
}

export interface RepairResult {
  sequence: string;
  edits: AppliedEdit[];
  unfixable: Unfixable[];
  iterations: number;
  before: Analysis;
  after: Analysis;
}

export function repair(input: AnalysisInput, model: SpliceModel, options: RepairOptions = {}): RepairResult {
  const before = analyze(input, model, options);
  const original = input.cds.toUpperCase();
  const weights = { ...DEFAULT_COST_WEIGHTS, ...options.costWeights };
  const floor = options.rareCodonFloor ?? 0.1;
  const fivePrime = options.fivePrimeProtectedNt ?? 45;
  const maxCodons = options.maxCodonsPerEdit ?? 3;
  const maxIterations = options.maxIterations ?? 20;
  const enzymes = options.enzymes ?? DEFAULT_ENZYMES;
  const forbidden = options.forbiddenMotifs ?? motifsFromModel(model);
  const w = relativeAdaptiveness(model.codonUsage);

  const noEdit = new Set<number>();
  for (const region of [...(input.protectedRegions ?? []), ...(input.lockedRegions ?? [])]) {
    for (let codon = Math.floor(region.start / 3); codon <= Math.floor((region.end - 1) / 3); codon++) noEdit.add(codon);
  }

  let cds = original;
  const edits: AppliedEdit[] = [];
  const unfixable: Unfixable[] = [];
  const givenUp = new Set<string>();
  let iterations = 0;

  for (; iterations < maxIterations; iterations++) {
    const analysis = analyze({ ...input, cds }, model, options);
    const targets = selectTargets(analysis, options.includeLoneDonors ?? true)
      .filter((target) => !givenUp.has(target.key));
    const target = targets[0];
    if (target === undefined) break;

    const found = searchMinimalEdit({
      cds, layout: analysis.layout, compiled: analysis.compiled, target,
      noEdit, floor, fivePrime, maxCodons, weights, enzymes, forbidden, w,
    });
    if (found === null) {
      givenUp.add(target.key);
      unfixable.push({ reason: target.key, description: target.describe(cds, noEdit) });
      continue;
    }
    cds = found.sequence;
    edits.push(...found.edits);
  }

  const after = analyze({ ...input, cds }, model, options);
  if (translate(cds) !== translate(original)) {
    throw new Error('repair changed the protein sequence; refusing to return the result');
  }
  return { sequence: cds, edits, unfixable, iterations, before, after };
}

interface Target {
  key: string;
  /** Candidate windows to break, cheapest first. Each is [start, end) in combined coords. */
  windows: Array<{ start: number; end: number; label: string }>;
  describe: (cds: string, noEdit: ReadonlySet<number>) => string;
}

function selectTargets(analysis: Analysis, includeLoneDonors: boolean): Target[] {
  const targets: Target[] = [];
  for (const intron of analysis.crypticIntrons) {
    targets.push({
      key: `intron:${intron.start}-${intron.end}`,
      // The donor window is 9 nt against the acceptor's 23, so it is nearly always cheaper.
      windows: [
        { start: intron.donor.windowStart, end: intron.donor.windowStart + intron.donor.window.length, label: 'donor' },
        { start: intron.acceptor.windowStart, end: intron.acceptor.windowStart + intron.acceptor.window.length, label: 'acceptor' },
      ],
      describe: describer(intron),
    });
  }
  if (includeLoneDonors) {
    const paired = new Set(analysis.crypticIntrons.map((intron) => intron.donor.boundary));
    for (const hit of analysis.hits) {
      if (hit.type !== 'donor' || paired.has(hit.boundary)) continue;
      targets.push({
        key: `donor:${hit.boundary}`,
        windows: [{ start: hit.windowStart, end: hit.windowStart + hit.window.length, label: 'donor' }],
        describe: () => `lone donor at nt ${hit.boundary} (${hit.window}), ${hit.percentile}th percentile of real host donors`,
      });
    }
  }
  return targets;
}

function describer(intron: CrypticIntron): Target['describe'] {
  return (cds: string, noEdit: ReadonlySet<number>): string => {
    const span = cds.slice(intron.donor.windowStart, intron.donor.windowStart + intron.donor.window.length);
    const codons = span.match(/.{1,3}/g)?.join(' ') ?? span;
    const locked = [...noEdit].length > 0 ? ' (some overlapping codons are locked)' : '';
    return `cryptic intron ${intron.start}-${intron.end} (${intron.length} nt, ${intron.consequence.kind}): ` +
      `no synonymous change breaks it${locked}; donor context ${codons}`;
  };
}

interface BestEdit {
  sequence: string;
  edits: AppliedEdit[];
  cost: number;
}

interface SearchInput {
  cds: string;
  layout: Analysis['layout'];
  compiled: CompiledModel;
  target: Target;
  noEdit: ReadonlySet<number>;
  floor: number;
  fivePrime: number;
  maxCodons: number;
  weights: CostWeights;
  enzymes: Record<string, string>;
  forbidden: Record<string, string>;
  w: Record<string, number>;
}

function searchMinimalEdit(input: SearchInput): { sequence: string; edits: AppliedEdit[] } | null {
  for (const window of input.target.windows) {
    const found = breakWindow(input, window);
    if (found !== null) return found;
  }
  return null;
}

function breakWindow(
  input: SearchInput,
  window: { start: number; end: number; label: string },
): { sequence: string; edits: AppliedEdit[] } | null {
  const { cds, layout, compiled } = input;
  const cdsFrom = Math.max(0, window.start - layout.cdsStart);
  const cdsTo = Math.min(cds.length, window.end - layout.cdsStart);
  if (cdsTo <= cdsFrom) return null;

  const codonIndices: number[] = [];
  for (let codon = Math.floor(cdsFrom / 3); codon <= Math.floor((cdsTo - 1) / 3); codon++) {
    if (!input.noEdit.has(codon) && codon * 3 + 3 <= cds.length) codonIndices.push(codon);
  }
  if (codonIndices.length === 0) return null;

  const baseline = describeLocal(cds, input);

  // Try one codon, then two, then three: the smallest edit that works wins outright, and
  // cost only decides between edits of the same size.
  for (let k = 1; k <= Math.min(input.maxCodons, codonIndices.length); k++) {
    const accepted: BestEdit[] = [];
    for (const subset of combinations(codonIndices, k)) {
      const choices = subset.map((codon) => alternatives(cds.slice(codon * 3, codon * 3 + 3), input.floor, input.w));
      if (choices.some((list) => list.length === 0)) continue;
      for (const combo of product(choices)) {
        const candidate = replaceCodons(cds, subset, combo);
        if (!breaksSite(candidate, layout, compiled, window)) continue;
        if (introducesSite(candidate, layout, compiled, window)) continue;
        const cost = costOf(candidate, cds, subset, input, baseline);
        accepted.push({
          sequence: candidate,
          cost,
          edits: subset.map((codon, i) => ({
            codonIndex: codon,
            from: cds.slice(codon * 3, codon * 3 + 3),
            to: combo[i]!,
            aminoAcid: CODON_TABLE[combo[i]!] ?? 'X',
            ntChanged: differences(cds.slice(codon * 3, codon * 3 + 3), combo[i]!),
            cost: Math.round(cost * 100) / 100,
            reason: `break ${window.label} at nt ${window.start}`,
          })),
        });
      }
    }
    if (accepted.length === 0) continue;
    // Deterministic tie-break: lowest cost, then earliest codon, then codon order.
    accepted.sort((a, b) => (a.cost - b.cost) || (a.edits[0]!.codonIndex - b.edits[0]!.codonIndex)
      || a.edits[0]!.to.localeCompare(b.edits[0]!.to));
    const winner = accepted[0]!;
    return { sequence: winner.sequence, edits: winner.edits };
  }
  return null;
}

/** The site the edit is aimed at must fall below threshold. */
function breaksSite(
  cds: string,
  layout: Analysis['layout'],
  compiled: CompiledModel,
  window: { start: number; end: number; label: string },
): boolean {
  const combined = rebuild(layout, cds);
  const site = window.label === 'donor' ? compiled.donor : compiled.acceptor;
  const text = combined.slice(window.start, window.end);
  const core = text.slice(site.spec.coreOffset, site.spec.coreOffset + 2);
  if (!site.spec.coreMotifs.includes(core)) return true; // the core dinucleotide is gone
  const raw = site.pwm.score(text);
  return raw === null || site.pwm.normalise(raw) < site.threshold;
}

/** No new site above threshold may appear anywhere the edit could have reached. */
function introducesSite(
  cds: string,
  layout: Analysis['layout'],
  compiled: CompiledModel,
  window: { start: number; end: number; label: string },
): boolean {
  const combined = rebuild(layout, cds);
  const reach = Math.max(compiled.donor.pwm.length, compiled.acceptor.pwm.length);
  const from = Math.max(0, window.start - reach);
  const to = Math.min(combined.length, window.end + reach);
  const region = combined.slice(from, to);
  return scanSites(region, compiled).length > 0;
}

function rebuild(layout: Analysis['layout'], cds: string): string {
  return layout.combined.slice(0, layout.cdsStart) + cds + layout.combined.slice(layout.cdsEnd);
}

interface LocalBaseline {
  cai: number;
  gc: ReturnType<typeof windowedGc>;
  homopolymer: number;
  repeat: number;
  motifs: number;
}

function describeLocal(cds: string, input: SearchInput): LocalBaseline {
  return {
    cai: cai(cds, input.w),
    gc: windowedGc(cds),
    homopolymer: longestHomopolymer(cds).length,
    repeat: longestRepeat(cds).length,
    motifs: findMotifs(cds, input.enzymes).length + findMotifs(cds, input.forbidden, false).length,
  };
}

function costOf(
  candidate: string,
  previous: string,
  subset: readonly number[],
  input: SearchInput,
  baseline: LocalBaseline,
): number {
  const { weights } = input;
  let cost = 0;
  for (const codon of subset) {
    cost += weights.ntChanged * differences(previous.slice(codon * 3, codon * 3 + 3), candidate.slice(codon * 3, codon * 3 + 3));
    if (codon * 3 < input.fivePrime) cost += weights.fivePrime;
  }
  cost += weights.caiDrop * Math.max(0, baseline.cai - cai(candidate, input.w));

  const gc = windowedGc(candidate);
  cost += weights.gcExtreme * (Math.max(0, gc.max - Math.max(0.75, baseline.gc.max)) + Math.max(0, Math.min(0.25, baseline.gc.min) - gc.min));
  cost += weights.homopolymer * Math.max(0, longestHomopolymer(candidate).length - baseline.homopolymer);
  cost += weights.repeat * Math.max(0, longestRepeat(candidate).length - baseline.repeat);
  const motifs = findMotifs(candidate, input.enzymes).length + findMotifs(candidate, input.forbidden, false).length;
  cost += weights.forbidden * Math.max(0, motifs - baseline.motifs);
  return cost;
}

function alternatives(codon: string, floor: number, w: Record<string, number>): string[] {
  const aa = CODON_TABLE[codon];
  if (aa === undefined) return [];
  return (SYNONYMOUS[aa] ?? []).filter((other) => other !== codon && (w[other] ?? 0) >= floor);
}

function replaceCodons(cds: string, indices: readonly number[], codons: readonly string[]): string {
  const parts = [...cds];
  indices.forEach((codon, i) => {
    const replacement = codons[i]!;
    for (let j = 0; j < 3; j++) parts[codon * 3 + j] = replacement[j]!;
  });
  return parts.join('');
}

function differences(a: string, b: string): number {
  let n = 0;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) n++;
  return n;
}

function* combinations<T>(items: readonly T[], k: number): Generator<T[]> {
  const indices = Array.from({ length: k }, (_, i) => i);
  if (k > items.length) return;
  for (;;) {
    yield indices.map((i) => items[i]!);
    let position = k - 1;
    while (position >= 0 && indices[position] === items.length - k + position) position--;
    if (position < 0) return;
    indices[position]!++;
    for (let i = position + 1; i < k; i++) indices[i] = indices[i - 1]! + 1;
  }
}

function* product(lists: readonly string[][]): Generator<string[]> {
  if (lists.length === 0) return;
  const counters = new Array<number>(lists.length).fill(0);
  for (;;) {
    yield lists.map((list, i) => list[counters[i]!]!);
    let position = lists.length - 1;
    while (position >= 0 && counters[position]! + 1 >= lists[position]!.length) {
      counters[position] = 0;
      position--;
    }
    if (position < 0) return;
    counters[position]!++;
  }
}

function motifsFromModel(model: SpliceModel): Record<string, string> {
  const motifs: Record<string, string> = { polyT: 'TTTTTTT' };
  (model.polyASignals ?? []).forEach((motif, i) => { motifs[`polyA${i + 1}`] = motif; });
  (model.extraForbiddenMotifs ?? []).forEach((motif, i) => { motifs[`forbidden${i + 1}`] = motif; });
  return motifs;
}

/** Convenience for reporting: codon usage of a sequence against the host table. */
export function caiOf(cds: string, model: SpliceModel): number {
  return Math.round(cai(cds, relativeAdaptiveness(model.codonUsage)) * 1e4) / 1e4;
}

export { countCodons, gcFraction };
