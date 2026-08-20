/**
 * GenBank flat-file feature reader.
 *
 * Reads the FEATURES table only. Records in the CON division carry annotation without an
 * ORIGIN block, so sequence must be supplied separately from the matching FASTA; the
 * accession on the VERSION line is what links the two.
 */

import { parseLocation } from './location.ts';
import type { Transcript } from './annotation.ts';

export interface GenbankRecord {
  accession: string;
  organism: string;
  /** Length from the LOCUS line, for cross-checking against the FASTA. */
  length: number;
  hasSequence: boolean;
  transcripts: Transcript[];
  codingTranscripts: Transcript[];
}

const FEATURE_KEY = /^ {5}(\S+)\s+(.*)$/;
const CONTINUATION = /^ {21}(?!\/)(.*)$/;
const QUALIFIER = /^ {21}\/(\w+)(?:=(.*))?$/;

export function parseGenbank(text: string): GenbankRecord {
  const lines = text.split('\n');
  let accession = '';
  let organism = '';
  let length = 0;
  let hasSequence = false;
  let inFeatures = false;

  const transcripts: Transcript[] = [];
  const codingTranscripts: Transcript[] = [];

  let key: string | null = null;
  let location = '';
  let qualifiers: Record<string, string> = {};
  let counter = 0;

  const flush = (): void => {
    if (key === null) return;
    if (key === 'mRNA' || key === 'CDS') {
      const parsed = parseLocation(location);
      if (!parsed.remote && parsed.spans.length > 0) {
        const id = qualifiers['locus_tag'] ?? qualifiers['protein_id'] ?? `${key}_${++counter}`;
        const transcript: Transcript = {
          id: `${id}#${key}#${parsed.spans[0]![0]}`,
          seqId: accession,
          strand: parsed.complement ? '-' : '+',
          exons: parsed.spans,
          partial: parsed.partial,
        };
        (key === 'mRNA' ? transcripts : codingTranscripts).push(transcript);
      }
    }
    key = null;
    location = '';
    qualifiers = {};
  };

  for (const line of lines) {
    if (line.startsWith('VERSION')) accession = line.slice(7).trim().split(/\s+/)[0] ?? '';
    else if (line.startsWith('LOCUS')) {
      const bp = /\s(\d+)\s+bp/.exec(line);
      if (bp) length = Number(bp[1]);
    } else if (line.startsWith('  ORGANISM')) organism ||= line.slice(10).trim();
    else if (line.startsWith('FEATURES')) inFeatures = true;
    else if (line.startsWith('ORIGIN')) {
      hasSequence = true;
      flush();
      inFeatures = false;
    } else if (line.startsWith('CONTIG') || line.startsWith('//')) {
      flush();
      inFeatures = false;
    } else if (inFeatures) {
      const feature = FEATURE_KEY.exec(line);
      if (feature) {
        flush();
        key = feature[1]!;
        location = feature[2]!;
        continue;
      }
      const qualifier = QUALIFIER.exec(line);
      if (qualifier) {
        qualifiers[qualifier[1]!] = (qualifier[2] ?? '').replace(/^"|"$/g, '');
        continue;
      }
      const continuation = CONTINUATION.exec(line);
      if (continuation && Object.keys(qualifiers).length === 0) location += continuation[1]!;
    }
  }
  flush();

  return { accession, organism, length, hasSequence, transcripts, codingTranscripts };
}
