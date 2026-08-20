import { describe, expect, it } from 'vitest';
import { cai, countCodons, isCleanCds, relativeAdaptiveness } from '../src/core/codonUsage.ts';
import { SYNONYMOUS, translate } from '../src/core/sequence.ts';

describe('codon usage', () => {
  it('counts codons in frame', () => {
    const counts = countCodons(['ATGATGAAA']);
    expect(counts['ATG']).toBe(2);
    expect(counts['AAA']).toBe(1);
  });

  it('gives the most used synonym a relative adaptiveness of 1', () => {
    const w = relativeAdaptiveness({ ...countCodons([]), AAA: 25, AAG: 75 });
    expect(w['AAG']).toBe(1);
    expect(w['AAA']).toBeCloseTo(1 / 3, 6);
  });

  it('scores a CDS built from optimal codons near 1', () => {
    const usage = { ...countCodons([]), AAG: 100, AAA: 1, GAG: 100, GAA: 1 };
    const w = relativeAdaptiveness(usage);
    expect(cai('AAGGAGAAGGAG', w)).toBeCloseTo(1, 6);
    expect(cai('AAAGAAAAAGAA', w)).toBeLessThan(0.02);
  });

  it('ignores methionine and tryptophan, which have no synonyms', () => {
    expect(SYNONYMOUS['M']).toHaveLength(1);
    const w = relativeAdaptiveness(countCodons(['ATGTGG']));
    expect(cai('ATGTGG', w)).toBe(0);
  });

  it('accepts a clean CDS and rejects frameshifted or prematurely stopped ones', () => {
    expect(isCleanCds('ATGAAATAA')).toBe(true);
    expect(isCleanCds('ATGAAATA')).toBe(false);
    expect(isCleanCds('ATGTAAAAATAA')).toBe(false);
    expect(translate('ATGAAATAA')).toBe('MK*');
  });
});
