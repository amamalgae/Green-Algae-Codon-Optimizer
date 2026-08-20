import { describe, expect, it } from 'vitest';
import { parseGenbank } from '../src/modelbuilder/genbank.ts';

// A CON-division record: annotation with no ORIGIN block, as distributed by NCBI for
// chromosome-level assemblies. Sequence has to come from the matching FASTA.
const RECORD = [
  'LOCUS       CM116589              913467 bp    DNA     linear   CON 17-JUN-2025',
  'DEFINITION  Test organism chromosome 1.',
  'ACCESSION   CM116589 JBMYHK010000000',
  'VERSION     CM116589.1',
  'SOURCE      Auxenochlorella protothecoides',
  '  ORGANISM  Auxenochlorella protothecoides',
  'FEATURES             Location/Qualifiers',
  '     source          1..913467',
  '                     /organism="Auxenochlorella protothecoides"',
  '     gene            2618..4349',
  '                     /locus_tag="TEST_00010"',
  '     mRNA            join(2618..3032,3133..3340,3457..3659,',
  '                     3811..4349)',
  '                     /locus_tag="TEST_00010"',
  '                     /product="hypothetical protein"',
  '     CDS             join(2641..3032,3133..3211)',
  '                     /locus_tag="TEST_00010"',
  '                     /translation="MMHRPAPVSPGKDWVPGAPALAAHLWQQASPPLGPPWSPSLNSQ',
  '                     YADEASTAAPGM"',
  '     gene            complement(8649..11728)',
  '                     /locus_tag="TEST_00015"',
  '     mRNA            complement(join(8649..11233,11414..11721))',
  '                     /locus_tag="TEST_00015"',
  'CONTIG      join(JBMYHK010000001.1:1..913467)',
  '//',
].join('\n');

describe('parseGenbank', () => {
  const record = parseGenbank(RECORD);

  it('reads the accession, organism and length', () => {
    expect(record.accession).toBe('CM116589.1');
    expect(record.organism).toBe('Auxenochlorella protothecoides');
    expect(record.length).toBe(913467);
  });

  it('reports that the record carries no sequence', () => {
    expect(record.hasSequence).toBe(false);
  });

  it('separates mRNA from CDS features', () => {
    expect(record.transcripts).toHaveLength(2);
    expect(record.codingTranscripts).toHaveLength(1);
  });

  it('joins a location that wraps onto a continuation line', () => {
    const transcript = record.transcripts.find((t) => t.id.startsWith('TEST_00010'))!;
    expect(transcript.exons).toEqual([[2618, 3032], [3133, 3340], [3457, 3659], [3811, 4349]]);
  });

  it('does not mistake a translation qualifier for a location continuation', () => {
    const cds = record.codingTranscripts[0]!;
    expect(cds.exons).toEqual([[2641, 3032], [3133, 3211]]);
  });

  it('reads the strand from complement()', () => {
    const minus = record.transcripts.find((t) => t.id.startsWith('TEST_00015'))!;
    expect(minus.strand).toBe('-');
    expect(minus.exons).toEqual([[8649, 11233], [11414, 11721]]);
  });

  it('ignores the CONTIG line, which points at another record', () => {
    expect(record.transcripts.every((t) => t.seqId === 'CM116589.1')).toBe(true);
  });
});
