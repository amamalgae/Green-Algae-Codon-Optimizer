import { describe, expect, it } from 'vitest';
import {
  DEFAULT_ENZYMES, describeConstraints, findMotifs, iupacToRegExp,
  longestHomopolymer, longestRepeat, windowedGc,
} from '../src/core/constraints.ts';

describe('motif search', () => {
  it('expands IUPAC codes', () => {
    expect(iupacToRegExp('GGWCC').source).toContain('[AT]');
  });

  it('finds overlapping occurrences', () => {
    expect([...'AAAA'.matchAll(iupacToRegExp('AA'))]).toHaveLength(3);
  });

  it('finds a site on the reverse strand at the right coordinate', () => {
    // GAATTC is its own reverse complement, so a one-sided motif is a clearer test.
    const hits = findMotifs('AAAAGGTCTCAAAA', { BsaI: DEFAULT_ENZYMES['BsaI']! });
    expect(hits.filter((h) => h.strand === '+')).toHaveLength(1);
    expect(hits.find((h) => h.strand === '+')!.position).toBe(4);
    const reverse = findMotifs('AAAAGAGACCAAAA', { BsaI: DEFAULT_ENZYMES['BsaI']! });
    expect(reverse.filter((h) => h.strand === '-')).toHaveLength(1);
    expect(reverse.find((h) => h.strand === '-')!.position).toBe(4);
  });

  it('searches one strand when asked', () => {
    expect(findMotifs('GAGACC', { BsaI: 'GGTCTC' }, false)).toHaveLength(0);
  });
});

describe('longestHomopolymer', () => {
  it('measures the longest run and where it starts', () => {
    expect(longestHomopolymer('ACGTTTTTTACG')).toMatchObject({ base: 'T', length: 6, position: 3 });
  });

  it('handles a uniform sequence and an empty one', () => {
    expect(longestHomopolymer('AAAA').length).toBe(4);
    expect(longestHomopolymer('').length).toBe(0);
  });
});

describe('windowedGc', () => {
  it('finds the most and least GC-rich window', () => {
    const seq = `${'A'.repeat(50)}${'G'.repeat(50)}`;
    const gc = windowedGc(seq, 50);
    expect(gc.min).toBeCloseTo(0, 6);
    expect(gc.max).toBeCloseTo(1, 6);
    expect(gc.minAt).toBe(0);
    expect(gc.maxAt).toBe(50);
  });

  it('falls back to whole-sequence GC when shorter than the window', () => {
    expect(windowedGc('GGCC', 50).max).toBeCloseTo(1, 6);
  });
});

describe('longestRepeat', () => {
  it('finds the longest repeated substring', () => {
    expect(longestRepeat('ACGTACGTTTAACGTACGT').length).toBeGreaterThanOrEqual(8);
  });

  it('finds an inverted repeat', () => {
    // CCCCGGGG contains a 4 nt stem: CCCC pairs with GGGG.
    expect(longestRepeat('TTTTCCCCGGGGTTTT', true).length).toBeGreaterThanOrEqual(4);
  });

  it('reports nothing repeated in a sequence with no duplicates', () => {
    expect(longestRepeat('ACGT').length).toBeLessThanOrEqual(1);
  });
});

describe('describeConstraints', () => {
  it('summarises a sequence', () => {
    const report = describeConstraints('ATGGGTCTCAAAAAAAAGCGTAAAGTGTTC', { enzymes: DEFAULT_ENZYMES });
    expect(report.length).toBe(30);
    expect(report.restrictionSites.some((h) => h.name === 'BsaI')).toBe(true);
    expect(report.longestHomopolymer.length).toBe(8);
  });
});
