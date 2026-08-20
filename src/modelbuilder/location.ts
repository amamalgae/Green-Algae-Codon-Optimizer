/** GenBank/EMBL feature location parser. */

export interface ParsedLocation {
  spans: Array<[number, number]>;
  complement: boolean;
  partial: boolean;
  /** True when the location references another record, which we cannot resolve. */
  remote: boolean;
}

/**
 * Handles the forms that appear in genome annotations:
 * `12..34`, `join(...)`, `order(...)`, `complement(...)` at any level, and `<`/`>` partials.
 * A `complement` anywhere in the tree flips the whole location, which is correct for the
 * `complement(join(...))` form used by NCBI for minus-strand transcripts.
 */
export function parseLocation(raw: string): ParsedLocation {
  const text = raw.replace(/\s+/g, '');
  const spans: Array<[number, number]> = [];
  let complement = false;
  let partial = false;
  let remote = false;

  const walk = (expr: string): void => {
    const call = /^(complement|join|order)\((.*)\)$/.exec(expr);
    if (call) {
      if (call[1] === 'complement') complement = true;
      for (const part of splitTopLevel(call[2]!)) walk(part);
      return;
    }
    if (expr.includes(':')) {
      remote = true;
      return;
    }
    if (expr.includes('<') || expr.includes('>')) partial = true;
    const cleaned = expr.replace(/[<>]/g, '');
    const range = /^(\d+)\.\.(\d+)$/.exec(cleaned);
    if (range) {
      spans.push([Number(range[1]), Number(range[2])]);
      return;
    }
    if (/^\d+$/.test(cleaned)) {
      const point = Number(cleaned);
      spans.push([point, point]);
    }
  };

  walk(text);
  spans.sort((a, b) => a[0] - b[0]);
  return { spans, complement, partial, remote };
}

/** Split on commas that are not inside parentheses. */
function splitTopLevel(text: string): string[] {
  const parts: string[] = [];
  let depth = 0;
  let start = 0;
  for (let i = 0; i < text.length; i++) {
    const ch = text[i];
    if (ch === '(') depth++;
    else if (ch === ')') depth--;
    else if (ch === ',' && depth === 0) {
      parts.push(text.slice(start, i));
      start = i + 1;
    }
  }
  parts.push(text.slice(start));
  return parts.filter((p) => p.length > 0);
}
