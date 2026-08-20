/** Codon usage tables, relative adaptiveness and CAI. */

import { CODON_TABLE, CODONS, SYNONYMOUS, translate } from './sequence.ts';

export type CodonUsage = Record<string, number>;

export function countCodons(cdsSequences: Iterable<string>): CodonUsage {
  const counts: CodonUsage = Object.fromEntries(CODONS.map((c) => [c, 0]));
  for (const cds of cdsSequences) {
    for (let i = 0; i + 2 < cds.length; i += 3) {
      const codon = cds.slice(i, i + 3).toUpperCase();
      if (codon in counts) counts[codon]!++;
    }
  }
  return counts;
}

/**
 * w(codon) = frequency of the codon / frequency of the most used synonym.
 * Stop codons are excluded from CAI, following the usual convention.
 */
export function relativeAdaptiveness(usage: CodonUsage): Record<string, number> {
  const w: Record<string, number> = {};
  for (const [aa, synonyms] of Object.entries(SYNONYMOUS)) {
    const max = Math.max(...synonyms.map((c) => usage[c] ?? 0));
    for (const codon of synonyms) w[codon] = max > 0 ? (usage[codon] ?? 0) / max : 0;
    if (aa === '*') for (const codon of synonyms) w[codon] = 1;
  }
  return w;
}

/** Geometric mean of w over non-stop, non-single-choice codons. */
export function cai(cds: string, w: Record<string, number>): number {
  let sum = 0;
  let n = 0;
  for (let i = 0; i + 2 < cds.length; i += 3) {
    const codon = cds.slice(i, i + 3).toUpperCase();
    const aa = CODON_TABLE[codon];
    if (aa === undefined || aa === '*') continue;
    if ((SYNONYMOUS[aa]?.length ?? 0) < 2) continue;
    const weight = w[codon] ?? 0;
    // A codon unseen in the reference set would send the geometric mean to zero;
    // floor it so one rare codon does not erase the rest of the signal.
    sum += Math.log(Math.max(weight, 1e-4));
    n++;
  }
  return n === 0 ? 0 : Math.exp(sum / n);
}

/** True when the CDS is a clean, translatable coding sequence. */
export function isCleanCds(cds: string): boolean {
  if (cds.length < 6 || cds.length % 3 !== 0) return false;
  const protein = translate(cds);
  if (protein.includes('X')) return false;
  return !protein.slice(0, -1).includes('*');
}
