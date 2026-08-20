import { describe, expect, it } from 'vitest';
import { parseLocation } from '../src/modelbuilder/location.ts';

describe('parseLocation', () => {
  it('reads a simple range', () => {
    expect(parseLocation('159..374')).toMatchObject({ spans: [[159, 374]], complement: false, partial: false });
  });

  it('reads join()', () => {
    expect(parseLocation('join(2618..3032,3133..3340)').spans).toEqual([[2618, 3032], [3133, 3340]]);
  });

  it('treats complement(join(...)) as one minus-strand feature', () => {
    const parsed = parseLocation('complement(join(8649..11233,11414..11721))');
    expect(parsed.complement).toBe(true);
    expect(parsed.spans).toEqual([[8649, 11233], [11414, 11721]]);
  });

  it('tolerates the whitespace of wrapped location lines', () => {
    expect(parseLocation('join(12220..12422,\n                     12543..12640)').spans)
      .toEqual([[12220, 12422], [12543, 12640]]);
  });

  it('flags partial boundaries and keeps the coordinates', () => {
    const parsed = parseLocation('<1..>99');
    expect(parsed.partial).toBe(true);
    expect(parsed.spans).toEqual([[1, 99]]);
  });

  it('flags locations that point at another record', () => {
    expect(parseLocation('join(JBMYHK010000001.1:1..913467)').remote).toBe(true);
  });

  it('returns spans sorted ascending regardless of input order', () => {
    expect(parseLocation('join(500..600,100..200)').spans).toEqual([[100, 200], [500, 600]]);
  });
});
