import { describe, expect, it } from 'vitest';
import { Pwm, countWindows, quantile } from '../src/core/pwm.ts';

const UNIFORM = { A: 0.25, C: 0.25, G: 0.25, T: 0.25 };

describe('Pwm', () => {
  it('scores a perfectly conserved column at its theoretical maximum', () => {
    // One position, every observation an A: p(A) -> 1, so log2(1/0.25) = 2 bits.
    const pwm = new Pwm([[1000, 0, 0, 0]], UNIFORM, { pseudocount: 0 });
    expect(pwm.score('A')).toBeCloseTo(2, 6);
  });

  it('normalises the best and worst windows to 1 and 0', () => {
    const pwm = new Pwm([[70, 10, 10, 10], [10, 70, 10, 10]], UNIFORM);
    expect(pwm.scoreNormalised('AC')).toBeCloseTo(1, 6);
    expect(pwm.scoreNormalised('CA')).toBeCloseTo(0, 6);
  });

  it('keeps the normalised scale usable when a base was never observed', () => {
    const pwm = new Pwm([[1000, 0, 0, 0]], UNIFORM, { pseudocount: 0 });
    const score = pwm.scoreNormalised('A');
    expect(score).not.toBeNull();
    expect(Number.isFinite(score!)).toBe(true);
    expect(score).toBeCloseTo(1, 6);
  });

  it('scores an uninformative column at zero bits', () => {
    const pwm = new Pwm([[25, 25, 25, 25]], UNIFORM, { pseudocount: 0 });
    for (const base of 'ACGT') expect(pwm.score(base)).toBeCloseTo(0, 6);
  });

  it('adds bits across positions', () => {
    const pwm = new Pwm([[100, 0, 0, 0], [0, 0, 0, 100]], UNIFORM, { pseudocount: 0 });
    expect(pwm.score('AT')).toBeCloseTo(4, 6);
  });

  it('rejects windows of the wrong length or with ambiguous bases', () => {
    const pwm = new Pwm([[10, 1, 1, 1], [1, 10, 1, 1]], UNIFORM);
    expect(pwm.score('A')).toBeNull();
    expect(pwm.score('AN')).toBeNull();
  });

  it('reports information content against the background, not against uniform', () => {
    const gcRich = { A: 0.1, C: 0.4, G: 0.4, T: 0.1 };
    const allC = new Pwm([[0, 100, 0, 0]], gcRich);
    const allA = new Pwm([[100, 0, 0, 0]], gcRich);
    // A conserved C is less surprising than a conserved A in a GC-rich genome.
    expect(allC.informationContent()[0]!).toBeLessThan(allA.informationContent()[0]!);
    // And 0 * log(0) must not leak a NaN into the result.
    expect(Number.isFinite(allC.informationContent(0)[0]!)).toBe(true);
  });

  it('writes the consensus with weak positions in lower case', () => {
    const pwm = new Pwm([[100, 0, 0, 0], [30, 25, 25, 20]], UNIFORM);
    expect(pwm.consensus(0.5)).toBe('Aa');
  });
});

describe('countWindows', () => {
  it('tallies aligned windows and skips ambiguous ones', () => {
    const { counts, used } = countWindows(['AC', 'AG', 'AN', 'A'], 2);
    expect(used).toBe(2);
    expect(counts[0]).toEqual([2, 0, 0, 0]);
    expect(counts[1]).toEqual([0, 1, 1, 0]);
  });
});

describe('quantile', () => {
  it('uses nearest rank on a sorted array', () => {
    const sorted = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10];
    expect(quantile(sorted, 50)).toBe(5);
    expect(quantile(sorted, 100)).toBe(10);
    expect(quantile(sorted, 1)).toBe(1);
  });
});
