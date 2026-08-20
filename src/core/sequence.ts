/** Nucleotide and codon primitives. Pure, dependency-free, browser-safe. */

export type Base = 'A' | 'C' | 'G' | 'T';
export const BASES: readonly Base[] = ['A', 'C', 'G', 'T'] as const;

/** Index of a base in BASES, or -1 for anything else (N, IUPAC codes, lower case). */
export function baseIndex(ch: string): number {
  switch (ch) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return -1;
  }
}

const COMPLEMENT: Record<string, string> = {
  A: 'T', C: 'G', G: 'C', T: 'A', N: 'N',
  a: 't', c: 'g', g: 'c', t: 'a', n: 'n',
};

export function reverseComplement(seq: string): string {
  let out = '';
  for (let i = seq.length - 1; i >= 0; i--) out += COMPLEMENT[seq[i]!] ?? 'N';
  return out;
}

/** Standard genetic code. Stop codons map to '*'. */
export const CODON_TABLE: Readonly<Record<string, string>> = Object.freeze(
  Object.fromEntries(
    (
      'TTT F,TTC F,TTA L,TTG L,CTT L,CTC L,CTA L,CTG L,ATT I,ATC I,ATA I,ATG M,' +
      'GTT V,GTC V,GTA V,GTG V,TCT S,TCC S,TCA S,TCG S,CCT P,CCC P,CCA P,CCG P,' +
      'ACT T,ACC T,ACA T,ACG T,GCT A,GCC A,GCA A,GCG A,TAT Y,TAC Y,TAA *,TAG *,' +
      'CAT H,CAC H,CAA Q,CAG Q,AAT N,AAC N,AAA K,AAG K,GAT D,GAC D,GAA E,GAG E,' +
      'TGT C,TGC C,TGA *,TGG W,CGT R,CGC R,CGA R,CGG R,AGT S,AGC S,AGA R,AGG R,' +
      'GGT G,GGC G,GGA G,GGG G'
    )
      .split(',')
      .map((entry) => entry.split(' ') as [string, string]),
  ),
);

export const CODONS: readonly string[] = Object.keys(CODON_TABLE);

/** amino acid -> its synonymous codons, in a fixed order for deterministic tie-breaks. */
export const SYNONYMOUS: Readonly<Record<string, readonly string[]>> = (() => {
  const map: Record<string, string[]> = {};
  for (const codon of CODONS) (map[CODON_TABLE[codon]!] ??= []).push(codon);
  for (const aa of Object.keys(map)) map[aa]!.sort();
  return Object.freeze(map);
})();

/** Translate a CDS. Codons containing anything but ACGT become 'X'. */
export function translate(cds: string): string {
  let protein = '';
  for (let i = 0; i + 2 < cds.length; i += 3) {
    protein += CODON_TABLE[cds.slice(i, i + 3).toUpperCase()] ?? 'X';
  }
  return protein;
}

export function gcFraction(seq: string): number {
  let gc = 0;
  let total = 0;
  for (const ch of seq.toUpperCase()) {
    const i = baseIndex(ch);
    if (i < 0) continue;
    total++;
    if (i === 1 || i === 2) gc++;
  }
  return total === 0 ? 0 : gc / total;
}

/** Nucleotide composition over ACGT only, normalised to sum 1. */
export function baseComposition(seqs: Iterable<string>): Record<Base, number> {
  const counts = [0, 0, 0, 0];
  let total = 0;
  for (const seq of seqs) {
    for (const ch of seq.toUpperCase()) {
      const i = baseIndex(ch);
      if (i < 0) continue;
      counts[i]!++;
      total++;
    }
  }
  if (total === 0) throw new Error('baseComposition: no ACGT bases found');
  return { A: counts[0]! / total, C: counts[1]! / total, G: counts[2]! / total, T: counts[3]! / total };
}

/** True when every character is an unambiguous ACGT base. */
export function isPureACGT(seq: string): boolean {
  for (const ch of seq) if (baseIndex(ch) < 0) return false;
  return true;
}
