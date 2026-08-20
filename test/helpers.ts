import { readFileSync } from 'node:fs';
import { CODON_TABLE, CODONS } from '../src/core/sequence.ts';
import type { SpliceModel } from '../src/core/model.ts';

/** The shipping A. protothecoides model, so tests exercise the real matrices. */
export function hostModel(): SpliceModel {
  return JSON.parse(readFileSync(new URL('../models/apro-utex250a.json', import.meta.url), 'utf8')) as SpliceModel;
}

export function seeded(seed: number): () => number {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6d2b79f5) >>> 0;
    let t = state;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

const SENSE_CODONS = CODONS.filter((codon) => CODON_TABLE[codon] !== '*');

/** A random but valid CDS: ATG start, no internal stop, TAA end. */
export function randomCds(codonCount: number, seed: number): string {
  const random = seeded(seed);
  const body = Array.from({ length: codonCount }, () => SENSE_CODONS[Math.floor(random() * SENSE_CODONS.length)]!);
  return `ATG${body.join('')}TAA`;
}
