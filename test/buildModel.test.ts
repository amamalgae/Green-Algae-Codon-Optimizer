import { describe, expect, it } from 'vitest';
import { buildModel } from '../src/modelbuilder/buildModel.ts';
import { validateModel } from '../src/core/model.ts';
import type { Transcript } from '../src/modelbuilder/annotation.ts';
import { reverseComplement } from '../src/core/sequence.ts';

/**
 * A synthetic genome whose introns follow a known consensus, so the builder can be checked
 * against the answer instead of against itself.
 */
function syntheticGenome(geneCount: number): {
  sequences: Map<string, string>;
  transcripts: Transcript[];
} {
  const random = seeded(7);
  const pick = <T>(items: readonly T[]): T => items[Math.floor(random() * items.length)]!;
  const codons = ['GCC', 'GAG', 'AAG', 'CTG', 'ACC', 'TCC', 'CAG', 'CGC', 'GGC', 'ATC'];
  const chromosome: string[] = [];
  const transcripts: Transcript[] = [];
  let written = 0;

  for (let gene = 0; gene < geneCount; gene++) {
    chromosome.push('N'.repeat(50)); // padding keeps windows away from the sequence edge
    written += 50;

    // Lay the gene out in transcript orientation first, then place it on either strand.
    const parts: string[] = [];
    const localExons: Array<[number, number]> = [];
    let local = 1;
    const emit = (text: string): void => { parts.push(text); local += text.length; };
    for (let exon = 0; exon < 3; exon++) {
      const start = local;
      emit((exon === 0 ? 'ATG' : '') + Array.from({ length: 12 }, () => pick(codons)).join('') + (exon === 2 ? 'TAA' : ''));
      localExons.push([start, local - 1]);
      if (exon < 2) {
        // donor GT(A|G)AGT ... polypyrimidine ... AG, the shape the builder should recover
        emit(`GT${pick(['A', 'G'])}AGT${Array.from({ length: 30 }, () => pick(['C', 'T', 'C', 'T', 'A'])).join('')}CTGACTTTTTTTTTCCCCAG`);
      }
    }

    const block = parts.join('');
    const minus = gene % 2 === 1;
    chromosome.push(minus ? reverseComplement(block).toUpperCase() : block);
    const exons = localExons
      .map(([s, e]): [number, number] => (minus
        ? [written + block.length - e + 1, written + block.length - s + 1]
        : [written + s, written + e]))
      .sort((a, b) => a[0] - b[0]);
    written += block.length;

    transcripts.push({ id: `g${gene}`, seqId: 'chr1', strand: minus ? '-' : '+', exons, partial: false });
  }
  return { sequences: new Map([['chr1', chromosome.join('')]]), transcripts };
}

function seeded(seed: number): () => number {
  let state = seed >>> 0;
  return () => {
    state = (state + 0x6d2b79f5) >>> 0;
    let t = state;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

describe('buildModel', () => {
  const { sequences, transcripts } = syntheticGenome(400);
  const { model, report } = buildModel({
    id: 'synthetic', organism: 'test', source: 'synthetic', seed: 1,
    sequences, transcripts, codingTranscripts: transcripts,
  });

  it('produces a model that passes structural validation', () => {
    expect(() => validateModel(model)).not.toThrow();
  });

  it('finds every planted intron', () => {
    expect(report.intronsFound).toBe(800);
    expect(report.intronsCanonical).toBe(800);
  });

  it('recovers the donor consensus that was planted', () => {
    // window is 3 exonic + 6 intronic; the core GT sits at index 3
    expect(report.donorConsensus.slice(3, 5).toUpperCase()).toBe('GT');
    expect(report.donorConsensus.slice(5, 8).toUpperCase()).toMatch(/^[AG]AG$/);
  });

  it('recovers the AG at the acceptor core', () => {
    expect(report.acceptorConsensus.slice(18, 20).toUpperCase()).toBe('AG');
  });

  it('separates real sites from decoys', () => {
    expect(model.calibration.donor.auc).toBeGreaterThan(0.9);
    expect(model.calibration.acceptor.auc).toBeGreaterThan(0.9);
  });

  it('trades sensitivity against false positives monotonically', () => {
    const curve = model.calibration.donor.thresholdCurve;
    for (let i = 1; i < curve.length; i++) {
      expect(curve[i]!.sensitivity).toBeLessThan(curve[i - 1]!.sensitivity);
      expect(curve[i]!.threshold).toBeGreaterThanOrEqual(curve[i - 1]!.threshold);
      expect(curve[i]!.fpPerKb).toBeLessThanOrEqual(curve[i - 1]!.fpPerKb);
    }
  });

  it('measures the intron length distribution in order', () => {
    const { min, p1, p5, median, p95, p99, max } = model.intronLength;
    expect(min).toBeLessThanOrEqual(p1);
    expect(p1).toBeLessThanOrEqual(p5);
    expect(p5).toBeLessThanOrEqual(median);
    expect(median).toBeLessThanOrEqual(p95);
    expect(p95).toBeLessThanOrEqual(p99);
    expect(p99).toBeLessThanOrEqual(max);
  });

  it('is deterministic for a given seed', () => {
    const again = buildModel({
      id: 'synthetic', organism: 'test', source: 'synthetic', seed: 1,
      sequences, transcripts, codingTranscripts: transcripts,
    }).model;
    expect(JSON.stringify(again.donor)).toBe(JSON.stringify(model.donor));
    expect(JSON.stringify(again.branchPoint)).toBe(JSON.stringify(model.branchPoint));
  });

  it('refuses a genome with no canonical introns', () => {
    expect(() => buildModel({
      id: 'empty', organism: 'test', source: 'synthetic',
      sequences: new Map([['chr1', 'A'.repeat(1000)]]),
      transcripts: [], codingTranscripts: [],
    })).toThrow(/no usable coding sequences/);
  });
});

describe('validateModel', () => {
  it('rejects a background that is not a composition', async () => {
    const { validateModel: validate } = await import('../src/core/model.ts');
    const { model } = buildModel({
      id: 'x', organism: 't', source: 's',
      ...syntheticGenome(50), codingTranscripts: syntheticGenome(50).transcripts,
    });
    const broken = { ...model, background: { A: 0.5, C: 0.5, G: 0.5, T: 0.5 } };
    expect(() => validate(broken)).toThrow(/background sums to 2/);
  });

  it('rejects a window whose width disagrees with its count matrix', async () => {
    const { validateModel: validate } = await import('../src/core/model.ts');
    const { model } = buildModel({
      id: 'x', organism: 't', source: 's',
      ...syntheticGenome(50), codingTranscripts: syntheticGenome(50).transcripts,
    });
    const broken = { ...model, donor: { ...model.donor, window: [-3, 99] as [number, number] } };
    expect(() => validate(broken)).toThrow(/window width/);
  });
});
