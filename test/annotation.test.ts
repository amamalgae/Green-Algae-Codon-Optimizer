import { describe, expect, it } from 'vitest';
import { reverseComplement } from '../src/core/sequence.ts';
import {
  acceptorWindow, donorWindow, intronSequence, splicedSequence, uniqueIntrons,
  type Transcript,
} from '../src/modelbuilder/annotation.ts';

const EXON1 = 'ATGCCCAAG';                                  //  9 nt
const INTRON = `GTAAGTCCCC${'T'.repeat(28)}CCAG`;            // 42 nt, GT..AG
const EXON2 = 'GGGTTTCCC';                                   //  9 nt
const PLUS = EXON1 + INTRON + EXON2;

const plusTranscript: Transcript = {
  id: 'plus', seqId: 'chr1', strand: '+', partial: false,
  exons: [[1, 9], [10 + INTRON.length, PLUS.length]],
};
// Same gene written on the other strand: the chromosome holds the reverse complement.
const minusTranscript: Transcript = {
  id: 'minus', seqId: 'chr1', strand: '-', partial: false,
  exons: [[1, EXON2.length], [EXON2.length + INTRON.length + 1, PLUS.length]],
};
const MINUS = reverseComplement(PLUS).toUpperCase();

describe('window extraction', () => {
  it('locates the intron on the plus strand', () => {
    const intron = uniqueIntrons([plusTranscript])[0]!;
    expect(intronSequence(PLUS, intron)).toBe(INTRON);
  });

  it('gives identical windows for a gene annotated on either strand', () => {
    const plus = uniqueIntrons([plusTranscript])[0]!;
    const minus = uniqueIntrons([minusTranscript])[0]!;
    expect(intronSequence(MINUS, minus)).toBe(INTRON);
    expect(donorWindow(MINUS, minus, 3, 6)).toBe(donorWindow(PLUS, plus, 3, 6));
    expect(acceptorWindow(MINUS, minus, 20, 3)).toBe(acceptorWindow(PLUS, plus, 20, 3));
  });

  it('builds the donor window from exonic then intronic bases', () => {
    const intron = uniqueIntrons([plusTranscript])[0]!;
    expect(donorWindow(PLUS, intron, 3, 6)).toBe(`${EXON1.slice(-3)}${INTRON.slice(0, 6)}`);
  });

  it('builds the acceptor window from intronic then exonic bases', () => {
    const intron = uniqueIntrons([plusTranscript])[0]!;
    expect(acceptorWindow(PLUS, intron, 20, 3)).toBe(`${INTRON.slice(-20)}${EXON2.slice(0, 3)}`);
  });

  it('returns null rather than a short window at a sequence edge', () => {
    const atStart: Transcript = { id: 'edge', seqId: 'chr1', strand: '+', partial: false, exons: [[1, 2], [50, 60]] };
    expect(donorWindow(PLUS, uniqueIntrons([atStart])[0]!, 3, 6)).toBeNull();
  });

  it('splices exons in transcript orientation', () => {
    expect(splicedSequence(PLUS, plusTranscript)).toBe(EXON1 + EXON2);
    expect(splicedSequence(MINUS, minusTranscript)).toBe(EXON1 + EXON2);
  });

  it('counts an intron shared by two isoforms once', () => {
    const isoform: Transcript = { ...plusTranscript, id: 'plus2' };
    expect(uniqueIntrons([plusTranscript, isoform])).toHaveLength(1);
  });

  it('ignores abutting exons that enclose no intron', () => {
    const abutting: Transcript = { id: 'a', seqId: 'chr1', strand: '+', partial: false, exons: [[1, 9], [10, 20]] };
    expect(uniqueIntrons([abutting])).toHaveLength(0);
  });
});
