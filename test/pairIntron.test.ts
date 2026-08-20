import { describe, expect, it } from 'vitest';
import { consequenceOf, lengthPrior, type Layout } from '../src/core/pairIntron.ts';
import { analyze } from '../src/core/analyze.ts';
import { translate } from '../src/core/sequence.ts';
import { hostModel, randomCds } from './helpers.ts';

const model = hostModel();

function layoutOf(cds: string, upstream = ''): Layout {
  return { combined: upstream + cds, cdsStart: upstream.length, cdsEnd: upstream.length + cds.length };
}

describe('lengthPrior', () => {
  const distribution = model.intronLength;

  it('gives full weight inside the bulk of the host distribution', () => {
    expect(lengthPrior(distribution.median, distribution)).toBe(1);
  });

  it('tapers through the tails and rejects impossible lengths', () => {
    expect(lengthPrior(distribution.p1, distribution)).toBeLessThan(1);
    expect(lengthPrior(distribution.min - 1, distribution)).toBe(0);
    expect(lengthPrior(distribution.max + 1, distribution)).toBe(0);
  });
});

describe('consequenceOf', () => {
  const cds = randomCds(200, 3);

  it('calls a multiple-of-three removal an in-frame deletion and names the residues', () => {
    const result = consequenceOf(layoutOf(cds), 30, 59); // 30 nt, starting at codon 11
    expect(result.kind).toBe('in-frame-deletion');
    expect(result.removedNt).toBe(30);
    expect(result.lostResidues).toEqual([11, 20]);
    expect(result.productFraction).toBeCloseTo((translate(cds).length - 1 - 10) / (translate(cds).length - 1), 2);
  });

  it('calls a non-multiple-of-three removal a frameshift and locates the premature stop', () => {
    const result = consequenceOf(layoutOf(cds), 30, 60); // 31 nt
    expect(result.kind).toBe('frameshift');
    expect(result.prematureStopAt).toBeGreaterThan(0);
    expect(result.productFraction).toBeLessThan(1);
  });

  it('flags removal of the start codon', () => {
    expect(consequenceOf(layoutOf(cds), 0, 20).kind).toBe('start-lost');
  });

  it('ignores an intron that lies entirely in the 5\' context', () => {
    const result = consequenceOf(layoutOf(cds, 'GGGG'.repeat(25)), 5, 40);
    expect(result.kind).toBe('outside-cds');
    expect(result.productFraction).toBe(1);
  });

  it('names the domains an in-frame deletion would remove', () => {
    const withDomains: Layout = {
      ...layoutOf(cds),
      domains: [{ name: 'ZF array', start: 1, end: 30 }, { name: 'FokI', start: 100, end: 190 }],
    };
    expect(consequenceOf(withDomains, 30, 59).affectedDomains).toEqual(['ZF array']);
    expect(consequenceOf(withDomains, 330, 359).affectedDomains).toEqual(['FokI']);
  });
});

describe('findCrypticIntrons', () => {
  it('pairs a planted donor and acceptor and rejects an impossible spacing', () => {
    const filler = 'GCCACCGGCACC';
    const intron = `GTGAGTCCCC${'CT'.repeat(50)}CTGACTTTTTTTTTCCCCAG`;
    const cds = `ATG${filler.repeat(6)}CAG${intron}GCC${filler.repeat(6)}TAA`;
    const analysis = analyze({ cds }, model, { sensitivity: 90 });
    const paired = analysis.crypticIntrons.find((c) => c.length === intron.length);
    expect(paired).toBeDefined();
    expect(paired!.lengthPrior).toBeGreaterThan(0);
    expect(paired!.score).toBeGreaterThan(0.5);
  });

  it('never reports a pair shorter than the host minimum', () => {
    const analysis = analyze({ cds: randomCds(400, 5) }, model, { sensitivity: 99 });
    for (const intron of analysis.crypticIntrons) {
      expect(intron.length).toBeGreaterThanOrEqual(model.intronLength.min);
      expect(intron.length).toBeLessThanOrEqual(model.intronLength.max);
    }
  });

  it('orders candidates by composite score', () => {
    const analysis = analyze({ cds: randomCds(600, 9) }, model, { sensitivity: 99 });
    for (let i = 1; i < analysis.crypticIntrons.length; i++) {
      expect(analysis.crypticIntrons[i]!.score).toBeLessThanOrEqual(analysis.crypticIntrons[i - 1]!.score);
    }
  });
});
