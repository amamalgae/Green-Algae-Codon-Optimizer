/** GFF3 reader. Groups exon (or CDS, when no exon rows exist) features by their Parent. */

import type { Strand, Transcript } from './annotation.ts';

export function parseGff3(text: string): Transcript[] {
  const byParent = new Map<string, { seqId: string; strand: Strand; exons: Array<[number, number]> }>();
  const cdsByParent = new Map<string, { seqId: string; strand: Strand; exons: Array<[number, number]> }>();

  for (const line of text.split('\n')) {
    if (line.length === 0 || line.startsWith('#')) continue;
    const fields = line.split('\t');
    if (fields.length < 9) continue;
    const type = fields[2];
    if (type !== 'exon' && type !== 'CDS') continue;
    const target = type === 'exon' ? byParent : cdsByParent;
    const seqId = fields[0]!;
    const start = Number(fields[3]);
    const end = Number(fields[4]);
    const strand: Strand = fields[6] === '-' ? '-' : '+';
    for (const parent of parents(fields[8]!)) {
      let entry = target.get(parent);
      if (entry === undefined) {
        entry = { seqId, strand, exons: [] };
        target.set(parent, entry);
      }
      entry.exons.push([start, end]);
    }
  }

  const source = byParent.size > 0 ? byParent : cdsByParent;
  return [...source.entries()].map(([id, entry]) => ({
    id,
    seqId: entry.seqId,
    strand: entry.strand,
    exons: entry.exons.sort((a, b) => a[0] - b[0]),
    partial: false,
  }));
}

function parents(attributes: string): string[] {
  for (const pair of attributes.split(';')) {
    const [name, value] = pair.split('=');
    if (name?.trim() === 'Parent' && value) return value.split(',').map((p) => p.trim());
  }
  return [];
}
