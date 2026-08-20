/** Synthesis and sequence-quality checks, reported before and after every repair. */

import { gcFraction, reverseComplement } from './sequence.ts';

const IUPAC: Record<string, string> = {
  A: 'A', C: 'C', G: 'G', T: 'T', R: '[AG]', Y: '[CT]', S: '[CG]', W: '[AT]',
  K: '[GT]', M: '[AC]', B: '[CGT]', D: '[AGT]', H: '[ACT]', V: '[ACG]', N: '[ACGT]',
};

/** A modest default set of common cloning enzymes; the real list belongs to the user. */
export const DEFAULT_ENZYMES: Record<string, string> = {
  BsaI: 'GGTCTC', BsmBI: 'CGTCTC', BbsI: 'GAAGAC', SapI: 'GCTCTTC',
  EcoRI: 'GAATTC', BamHI: 'GGATCC', HindIII: 'AAGCTT', XbaI: 'TCTAGA',
  XhoI: 'CTCGAG', NotI: 'GCGGCCGC', NdeI: 'CATATG', SpeI: 'ACTAGT',
};

export function iupacToRegExp(motif: string): RegExp {
  const body = [...motif.toUpperCase()].map((ch) => IUPAC[ch] ?? ch).join('');
  return new RegExp(`(?=(${body}))`, 'g');
}

export interface MotifHit {
  name: string;
  motif: string;
  position: number;
  strand: '+' | '-';
}

/** Motif search on both strands, for things like restriction sites that are strand-agnostic. */
export function findMotifs(seq: string, motifs: Record<string, string>, bothStrands = true): MotifHit[] {
  const hits: MotifHit[] = [];
  const reverse = bothStrands ? reverseComplement(seq).toUpperCase() : '';
  for (const [name, motif] of Object.entries(motifs)) {
    for (const match of seq.matchAll(iupacToRegExp(motif))) {
      hits.push({ name, motif, position: match.index, strand: '+' });
    }
    if (!bothStrands) continue;
    for (const match of reverse.matchAll(iupacToRegExp(motif))) {
      // Translate back to a coordinate on the given strand.
      hits.push({ name, motif, position: seq.length - match.index - motif.length, strand: '-' });
    }
  }
  return hits.sort((a, b) => a.position - b.position);
}

export function longestHomopolymer(seq: string): { base: string; length: number; position: number } {
  let best = { base: seq[0] ?? '', length: seq.length === 0 ? 0 : 1, position: 0 };
  let run = 1;
  for (let i = 1; i < seq.length; i++) {
    run = seq[i] === seq[i - 1] ? run + 1 : 1;
    if (run > best.length) best = { base: seq[i]!, length: run, position: i - run + 1 };
  }
  return best;
}

export interface WindowedGc {
  min: number;
  max: number;
  minAt: number;
  maxAt: number;
  window: number;
}

export function windowedGc(seq: string, window = 50): WindowedGc {
  if (seq.length < window) {
    const gc = gcFraction(seq);
    return { min: gc, max: gc, minAt: 0, maxAt: 0, window };
  }
  let gc = 0;
  for (let i = 0; i < window; i++) if (seq[i] === 'G' || seq[i] === 'C') gc++;
  let min = gc;
  let max = gc;
  let minAt = 0;
  let maxAt = 0;
  for (let i = window; i < seq.length; i++) {
    if (seq[i] === 'G' || seq[i] === 'C') gc++;
    if (seq[i - window] === 'G' || seq[i - window] === 'C') gc--;
    if (gc < min) { min = gc; minAt = i - window + 1; }
    if (gc > max) { max = gc; maxAt = i - window + 1; }
  }
  return { min: min / window, max: max / window, minAt, maxAt, window };
}

/**
 * Longest substring occurring more than once, found by binary search over length with a
 * hash set per length. A ZFN repeats its scaffold by design, so this is reported rather
 * than penalised outright.
 */
export function longestRepeat(seq: string, inverted = false): { length: number; sequence: string; positions: number[] } {
  const target = inverted ? reverseComplement(seq).toUpperCase() : seq;
  const occurrences = (length: number): { sequence: string; positions: number[] } | null => {
    const seen = new Map<string, number>();
    for (let i = 0; i + length <= seq.length; i++) {
      const key = seq.slice(i, i + length);
      if (!seen.has(key)) seen.set(key, i);
    }
    for (let i = 0; i + length <= target.length; i++) {
      const key = target.slice(i, i + length);
      const first = seen.get(key);
      if (first === undefined) continue;
      const other = inverted ? seq.length - i - length : i;
      if (!inverted && other === first) continue;
      return { sequence: key, positions: [first, other] };
    }
    return null;
  };

  let low = 1;
  let high = seq.length;
  let best: { sequence: string; positions: number[] } = { sequence: '', positions: [] };
  while (low <= high) {
    const mid = (low + high) >> 1;
    const found = occurrences(mid);
    if (found === null) high = mid - 1;
    else { best = found; low = mid + 1; }
  }
  return { length: best.sequence.length, sequence: best.sequence, positions: best.positions };
}

export interface ConstraintReport {
  length: number;
  gc: number;
  windowedGc: WindowedGc;
  longestHomopolymer: { base: string; length: number; position: number };
  longestDirectRepeat: number;
  longestInvertedRepeat: number;
  restrictionSites: MotifHit[];
  forbiddenMotifs: MotifHit[];
}

export interface ConstraintOptions {
  enzymes?: Record<string, string>;
  forbiddenMotifs?: Record<string, string>;
  gcWindow?: number;
}

export function describeConstraints(seq: string, options: ConstraintOptions = {}): ConstraintReport {
  return {
    length: seq.length,
    gc: Math.round(gcFraction(seq) * 1e4) / 1e4,
    windowedGc: windowedGc(seq, options.gcWindow ?? 50),
    longestHomopolymer: longestHomopolymer(seq),
    longestDirectRepeat: longestRepeat(seq).length,
    longestInvertedRepeat: longestRepeat(seq, true).length,
    restrictionSites: findMotifs(seq, options.enzymes ?? {}),
    forbiddenMotifs: findMotifs(seq, options.forbiddenMotifs ?? {}, false),
  };
}
