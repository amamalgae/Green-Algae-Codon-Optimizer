/**
 * Common annotation model shared by the GenBank and GFF3 readers.
 *
 * Coordinates are 1-based inclusive genomic, as in both source formats.
 * `exons` is always sorted ascending by genomic position regardless of strand.
 */

import { reverseComplement } from '../core/sequence.ts';

export type Strand = '+' | '-';

export interface Transcript {
  id: string;
  seqId: string;
  strand: Strand;
  exons: Array<[number, number]>;
  /** True when the source feature carried a partial (<, >) boundary. */
  partial: boolean;
}

export interface Intron {
  seqId: string;
  strand: Strand;
  /** Genomic bounds, 1-based inclusive, ascending regardless of strand. */
  start: number;
  end: number;
}

export function intronsOf(transcript: Transcript): Intron[] {
  const out: Intron[] = [];
  for (let i = 0; i + 1 < transcript.exons.length; i++) {
    const end = transcript.exons[i]![1];
    const start = transcript.exons[i + 1]![0];
    if (start - end < 2) continue; // abutting or overlapping exons carry no intron
    out.push({ seqId: transcript.seqId, strand: transcript.strand, start: end + 1, end: start - 1 });
  }
  return out;
}

/** Introns from many transcripts, deduplicated so shared introns of isoforms count once. */
export function uniqueIntrons(transcripts: Iterable<Transcript>): Intron[] {
  const seen = new Map<string, Intron>();
  for (const transcript of transcripts) {
    for (const intron of intronsOf(transcript)) {
      seen.set(`${intron.seqId}:${intron.start}-${intron.end}:${intron.strand}`, intron);
    }
  }
  return [...seen.values()];
}

/**
 * Genomic slice in transcript orientation.
 * Returns null when the requested range falls outside the sequence.
 */
export function slice(seq: string, start: number, end: number, strand: Strand): string | null {
  if (start < 1 || end > seq.length || end < start) return null;
  const s = seq.slice(start - 1, end);
  return strand === '+' ? s.toUpperCase() : reverseComplement(s).toUpperCase();
}

export function intronSequence(seq: string, intron: Intron): string | null {
  return slice(seq, intron.start, intron.end, intron.strand);
}

/**
 * Donor window: `exonic` bases of the upstream exon plus `intronic` bases of the intron,
 * in transcript orientation.
 */
export function donorWindow(seq: string, intron: Intron, exonic: number, intronic: number): string | null {
  return intron.strand === '+'
    ? slice(seq, intron.start - exonic, intron.start + intronic - 1, '+')
    : slice(seq, intron.end - intronic + 1, intron.end + exonic, '-');
}

/**
 * Acceptor window: `intronic` bases at the 3' end of the intron plus `exonic` bases of the
 * downstream exon, in transcript orientation.
 */
export function acceptorWindow(seq: string, intron: Intron, intronic: number, exonic: number): string | null {
  return intron.strand === '+'
    ? slice(seq, intron.end - intronic + 1, intron.end + exonic, '+')
    : slice(seq, intron.start - exonic, intron.start + intronic - 1, '-');
}

/** Spliced sequence of a transcript in transcript orientation. */
export function splicedSequence(seq: string, transcript: Transcript): string | null {
  const parts: string[] = [];
  for (const [start, end] of transcript.exons) {
    const part = slice(seq, start, end, '+');
    if (part === null) return null;
    parts.push(part);
  }
  const joined = parts.join('');
  return transcript.strand === '+' ? joined : reverseComplement(joined).toUpperCase();
}
