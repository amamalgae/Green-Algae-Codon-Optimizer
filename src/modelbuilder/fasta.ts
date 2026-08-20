/** Minimal FASTA reader. Keyed by the first whitespace-delimited token of the header. */

export function parseFasta(text: string): Map<string, string> {
  const records = new Map<string, string>();
  let id: string | null = null;
  let chunks: string[] = [];
  for (const line of text.split('\n')) {
    if (line.startsWith('>')) {
      if (id !== null) records.set(id, chunks.join(''));
      id = line.slice(1).trim().split(/\s+/)[0] ?? '';
      chunks = [];
    } else if (id !== null) {
      chunks.push(line.trim());
    }
  }
  if (id !== null) records.set(id, chunks.join(''));
  return records;
}
