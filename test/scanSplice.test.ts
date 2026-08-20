import { describe, expect, it } from 'vitest';
import { compileModel, scanSites, thresholdAtSensitivity } from '../src/core/scanSplice.ts';
import { hostModel, randomCds } from './helpers.ts';

const model = hostModel();

describe('scanSites', () => {
  it('only scores windows carrying an accepted core dinucleotide', () => {
    const compiled = compileModel(model, { sensitivity: 99 });
    const hits = scanSites('A'.repeat(200), compiled);
    expect(hits).toHaveLength(0);
  });

  it('accepts GC donors as well as GT, which A. protothecoides needs', () => {
    expect(model.donor.coreMotifs).toContain('GC');
    expect(model.donor.coreMotifs).toContain('GT');
  });

  it('places the donor boundary on the first intron base', () => {
    const compiled = compileModel(model, { sensitivity: 99 });
    const seq = `${'GGCACCGCC'.repeat(6)}CAGGTGAGTCCCC${'GCCACC'.repeat(6)}`;
    const donor = scanSites(seq, compiled).find((h) => h.type === 'donor');
    expect(donor).toBeDefined();
    expect(seq.slice(donor!.boundary, donor!.boundary + 2)).toBe('GT');
    expect(donor!.windowStart + model.donor.coreOffset).toBe(donor!.boundary);
  });

  it('ranks a textbook donor above a marginal one', () => {
    const compiled = compileModel(model, { sensitivity: 99 });
    const strong = scanSites('CCCCCCCCCCAGGTGAGTCCCCCCCCCC', compiled).find((h) => h.type === 'donor');
    const weak = scanSites('CCCCCCCCCCCCGTCCCCCCCCCCCCCC', compiled).find((h) => h.type === 'donor');
    expect(strong!.normalised).toBeGreaterThan(weak?.normalised ?? 0);
    expect(strong!.percentile).toBeGreaterThan(weak?.percentile ?? 0);
  });

  it('reports fewer hits as the threshold rises', () => {
    const cds = randomCds(600, 11);
    const counts = [99, 90, 80, 50].map((sensitivity) => scanSites(cds, compileModel(model, { sensitivity })).length);
    for (let i = 1; i < counts.length; i++) expect(counts[i]!).toBeLessThanOrEqual(counts[i - 1]!);
  });

  it('skips excluded regions, so a deliberate intron is never flagged', () => {
    const compiled = compileModel(model, { sensitivity: 99 });
    const seq = `${'GGCACC'.repeat(9)}CAGGTGAGTCCCC${'GCCACC'.repeat(9)}`;
    const all = scanSites(seq, compiled);
    const masked = scanSites(seq, compiled, { excluded: [[0, seq.length]] });
    expect(all.length).toBeGreaterThan(0);
    expect(masked).toHaveLength(0);
  });

  it('takes the threshold from the calibrated curve', () => {
    const at80 = thresholdAtSensitivity(model.calibration.donor, 80);
    const at50 = thresholdAtSensitivity(model.calibration.donor, 50);
    expect(at50).toBeGreaterThan(at80);
  });
});
