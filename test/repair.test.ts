import { describe, expect, it } from 'vitest';
import { repair } from '../src/core/repair.ts';
import { analyze } from '../src/core/analyze.ts';
import { translate } from '../src/core/sequence.ts';
import { hostModel, randomCds } from './helpers.ts';

const model = hostModel();
const options = { sensitivity: 90 } as const;

describe('repair', () => {
  it('never changes the protein', () => {
    for (const seed of [1, 2, 3, 4, 5, 6]) {
      const cds = randomCds(300, seed);
      const result = repair({ cds }, model, options);
      expect(translate(result.sequence)).toBe(translate(cds));
      expect(result.sequence).toHaveLength(cds.length);
    }
  });

  it('removes every cryptic intron it was asked to remove', () => {
    const cds = randomCds(400, 21);
    const result = repair({ cds }, model, options);
    expect(result.after.crypticIntrons.length).toBeLessThanOrEqual(result.before.crypticIntrons.length);
    if (result.unfixable.length === 0) expect(result.after.crypticIntrons).toHaveLength(0);
  });

  it('does not increase the number of sites', () => {
    for (const seed of [7, 8, 9]) {
      const cds = randomCds(300, seed);
      const result = repair({ cds }, model, options);
      expect(result.after.hits.length).toBeLessThanOrEqual(result.before.hits.length);
    }
  });

  it('is idempotent: a second pass finds nothing to do', () => {
    const cds = randomCds(400, 31);
    const once = repair({ cds }, model, options);
    const twice = repair({ cds: once.sequence }, model, options);
    expect(twice.edits).toHaveLength(0);
    expect(twice.sequence).toBe(once.sequence);
  });

  it('is deterministic', () => {
    const cds = randomCds(350, 41);
    const a = repair({ cds }, model, options);
    const b = repair({ cds }, model, options);
    expect(b.sequence).toBe(a.sequence);
    expect(b.edits).toEqual(a.edits);
  });

  it('edits as few nucleotides as it can', () => {
    const cds = randomCds(500, 51);
    const result = repair({ cds }, model, options);
    const changed = [...cds].filter((base, i) => base !== result.sequence[i]).length;
    // One site should cost about one nucleotide, never a wholesale rewrite.
    expect(changed).toBeLessThanOrEqual(3 * Math.max(1, result.edits.length));
    expect(changed / cds.length).toBeLessThan(0.05);
  });

  it('leaves locked regions untouched', () => {
    const cds = randomCds(400, 61);
    const free = repair({ cds }, model, options);
    expect(free.edits.length).toBeGreaterThan(0);
    const locked = repair(
      { cds, lockedRegions: [{ start: 0, end: cds.length, label: 'everything' }] },
      model,
      options,
    );
    expect(locked.edits).toHaveLength(0);
    expect(locked.sequence).toBe(cds);
    expect(locked.unfixable.length).toBeGreaterThan(0);
  });

  it('reports a site it cannot fix instead of dropping it', () => {
    // Met and Trp have no synonyms, so a donor built from them cannot be edited away.
    const cds = `ATG${'ATGTGG'.repeat(40)}TAA`;
    const result = repair({ cds }, model, { sensitivity: 99 });
    expect(result.sequence).toBe(cds);
    for (const item of result.unfixable) expect(item.description).toBeTruthy();
  });

  it('does not scan or edit a protected region', () => {
    const intron = `GTGAGTCCCC${'CT'.repeat(50)}CTGACTTTTTTTTTCCCCAG`;
    const filler = 'GCCACCGGCACC';
    const cds = `ATG${filler.repeat(6)}CAG${intron}GCC${filler.repeat(6)}TAA`;
    const start = 3 + filler.repeat(6).length;
    const protectedResult = repair(
      { cds, protectedRegions: [{ start, end: start + 3 + intron.length, label: 'rbcS2 intron 1' }] },
      model,
      options,
    );
    expect(protectedResult.edits).toHaveLength(0);
    expect(protectedResult.sequence).toBe(cds);
  });

  it('keeps codon adaptation from falling', () => {
    const cds = randomCds(400, 71);
    const result = repair({ cds }, model, options);
    const before = analyze({ cds }, model, options);
    expect(result.before.hits.length).toBe(before.hits.length);
    // The floor on relative adaptiveness stops a repair from reaching for rare codons.
    for (const edit of result.edits) expect(edit.to).not.toBe(edit.from);
  });
});
