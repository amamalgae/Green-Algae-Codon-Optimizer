#!/usr/bin/env node
/** Command line entry point. Shares src/core and src/modelbuilder with the web tool. */

import { readdirSync, readFileSync, statSync, writeFileSync, mkdirSync } from 'node:fs';
import { extname, join, dirname } from 'node:path';
import { parseFasta } from '../src/modelbuilder/fasta.ts';
import { parseGenbank } from '../src/modelbuilder/genbank.ts';
import { parseGff3 } from '../src/modelbuilder/gff3.ts';
import { buildModel } from '../src/modelbuilder/buildModel.ts';
import { validateModel } from '../src/core/model.ts';
import type { Transcript } from '../src/modelbuilder/annotation.ts';
import { analyze, validateCds, type AnalysisInput, type Analysis, type Region } from '../src/core/analyze.ts';
import { repair, caiOf } from '../src/core/repair.ts';
import { describeConstraints, DEFAULT_ENZYMES } from '../src/core/constraints.ts';
import type { Domain } from '../src/core/pairIntron.ts';
import type { SpliceModel } from '../src/core/model.ts';

const FASTA_EXT = new Set(['.fa', '.fasta', '.fna', '.fas']);
const GENBANK_EXT = new Set(['.gb', '.gbk', '.gbff', '.genbank']);
const GFF_EXT = new Set(['.gff', '.gff3']);

function expand(paths: string[], extensions: Set<string>): string[] {
  const files: string[] = [];
  for (const path of paths) {
    if (statSync(path).isDirectory()) {
      for (const name of readdirSync(path).sort()) {
        if (extensions.has(extname(name).toLowerCase())) files.push(join(path, name));
      }
    } else {
      files.push(path);
    }
  }
  return files;
}

function parseArgs(argv: string[]): Map<string, string[]> {
  const args = new Map<string, string[]>();
  let key: string | null = null;
  for (const token of argv) {
    if (token.startsWith('--')) {
      key = token.slice(2);
      if (!args.has(key)) args.set(key, []);
    } else if (key !== null) {
      args.get(key)!.push(token);
    }
  }
  return args;
}

function required(args: Map<string, string[]>, name: string): string {
  const value = args.get(name)?.[0];
  if (value === undefined) throw new Error(`missing required --${name}`);
  return value;
}

function buildModelCommand(argv: string[]): void {
  const args = parseArgs(argv);
  const genomePaths = args.get('genome') ?? [];
  const annotationPaths = args.get('annotation') ?? args.get('gff') ?? [];
  if (genomePaths.length === 0 || annotationPaths.length === 0) {
    throw new Error('build-model needs --genome <fasta|dir> and --annotation <genbank|gff3|dir>');
  }

  const sequences = new Map<string, string>();
  for (const file of expand(genomePaths, FASTA_EXT)) {
    for (const [id, seq] of parseFasta(readFileSync(file, 'utf8'))) sequences.set(id, seq.toUpperCase());
  }
  console.error(`genome: ${sequences.size} records, ${[...sequences.values()].reduce((n, s) => n + s.length, 0).toLocaleString()} nt`);

  const transcripts: Transcript[] = [];
  const codingTranscripts: Transcript[] = [];
  let organism = args.get('organism')?.join(' ') ?? '';

  for (const file of expand(annotationPaths, new Set([...GENBANK_EXT, ...GFF_EXT]))) {
    const text = readFileSync(file, 'utf8');
    if (GFF_EXT.has(extname(file).toLowerCase())) {
      transcripts.push(...parseGff3(text));
    } else {
      const record = parseGenbank(text);
      organism ||= record.organism;
      const expected = sequences.get(record.accession);
      if (expected === undefined) {
        console.error(`  warning: no FASTA record for ${record.accession} (${file})`);
      } else if (record.length > 0 && expected.length !== record.length) {
        console.error(`  warning: ${record.accession} length ${expected.length} != annotation ${record.length}`);
      }
      transcripts.push(...record.transcripts);
      codingTranscripts.push(...record.codingTranscripts);
    }
  }
  if (transcripts.length === 0) throw new Error('no transcripts parsed from the annotation');
  // GFF3 input has no separate CDS view, so reuse the transcripts for coding statistics.
  const coding = codingTranscripts.length > 0 ? codingTranscripts : transcripts;
  console.error(`annotation: ${transcripts.length} transcripts, ${coding.length} coding features`);

  const options_sensitivity = args.has('sensitivity') ? Number(args.get('sensitivity')![0]) : 95;
  const { model, report } = buildModel({
    id: required(args, 'id'),
    organism: organism || 'unknown',
    source: args.get('source')?.join(' ') ?? annotationPaths.join(', '),
    ...(args.has('note') ? { note: args.get('note')!.join(' ') } : {}),
    sequences,
    transcripts,
    codingTranscripts: coding,
    sensitivity: options_sensitivity,
    ...(args.has('seed') ? { seed: Number(args.get('seed')![0]) } : {}),
  });
  validateModel(model);

  const out = required(args, 'out');
  mkdirSync(dirname(out), { recursive: true });
  writeFileSync(out, `${JSON.stringify(model, null, 1)}\n`);

  const reportPath = args.get('report')?.[0];
  if (reportPath !== undefined) writeFileSync(reportPath, `${JSON.stringify(report, null, 2)}\n`);

  console.error('');
  console.error(`introns: ${report.intronsFound} found, ${report.intronsUsable} usable, ${report.intronsCanonical} canonical`);
  for (const { pair, count, fraction } of report.terminalDinucleotides) {
    console.error(`  ${pair}  ${count.toLocaleString()}  ${(fraction * 100).toFixed(2)}%`);
  }
  console.error(`CDS: ${report.cdsUsed} sequences, ${report.cdsBases.toLocaleString()} nt`);
  console.error(`donor consensus    ${report.donorConsensus}`);
  console.error(`acceptor consensus ${report.acceptorConsensus}`);
  for (const [name, entry] of Object.entries(model.calibration)) {
    if (entry === undefined) continue;
    console.error(
      `${name}: AUC ${entry.auc}  (n=${entry.nTrue} true / ${entry.nDecoy} decoy)  ` +
      `true median ${entry.trueQuantiles['p50']} vs decoy median ${entry.decoyQuantiles['p50']}`,
    );
    console.error(`  sensitivity  threshold  false positives/kb`);
    for (const point of entry.thresholdCurve) {
      const mark = point.sensitivity === options_sensitivity ? ' <- default' : '';
      console.error(`  ${String(point.sensitivity).padStart(10)}%  ${point.threshold.toFixed(4)}     ${point.fpPerKb.toFixed(2)}${mark}`);
    }
  }
  if (model.branchPoint && report.branchPointInformationContent) {
    const ic = report.branchPointInformationContent;
    const total = ic.reduce((a, b) => a + b, 0);
    console.error(
      `branch point: branched A at offset ${model.branchPoint.branchAOffset}, ` +
      `total information ${total.toFixed(2)} bits (${ic.map((v) => v.toFixed(2)).join(' ')})`,
    );
    if (total < 4) console.error('  warning: weak branch-point motif; keep its weight low when scanning');
  }
  for (const warning of report.warnings) console.error(`warning: ${warning}`);
  console.error(`\nwrote ${out}`);
}


// ---------------------------------------------------------------- scan / fix

function readSequence(path: string): string {
  const text = readFileSync(path, 'utf8');
  const body = text.startsWith('>') ? text.split('\n').slice(1).join('') : text;
  return body.replace(/\s/g, '').toUpperCase();
}

/** "100-450" in 1-based inclusive CDS coordinates becomes a 0-based half-open range. */
function parseRegion(text: string, label: string): Region {
  const match = /^(\d+)-(\d+)$/.exec(text.split(':')[0] ?? '');
  if (match === null) throw new Error(`cannot read --${label} "${text}"; expected start-end, e.g. 1-45`);
  const name = text.split(':')[1];
  return { start: Number(match[1]) - 1, end: Number(match[2]), ...(name === undefined ? {} : { label: name }) };
}

/** "100-200:FokI" in 1-based inclusive residue coordinates. */
function parseDomain(text: string): Domain {
  const [range, name] = text.split(':');
  const match = /^(\d+)-(\d+)$/.exec(range ?? '');
  if (match === null) throw new Error(`cannot read --domain "${text}"; expected start-end:name, e.g. 1-200:ZF array`);
  return { name: name ?? range!, start: Number(match[1]), end: Number(match[2]) };
}

/**
 * Above this the newly flagged sites score below almost every real host site while the
 * candidate count climbs by an order of magnitude. The web UI caps its slider here; the CLI
 * warns instead, so a deliberate exploration is still possible.
 */
const MAX_USEFUL_SENSITIVITY = 90;

interface Loaded {
  input: AnalysisInput;
  model: SpliceModel;
  sensitivity: number;
  name: string;
}

function loadScanInput(args: Map<string, string[]>): Loaded {
  const model = JSON.parse(readFileSync(required(args, 'model'), 'utf8')) as SpliceModel;
  validateModel(model);
  const path = required(args, 'in');
  const cds = readSequence(path);

  const problems = validateCds(cds);
  if (problems.length > 0) {
    console.error(`warning: ${path} is not a clean CDS:`);
    for (const problem of problems) console.error(`  - ${problem}`);
  }

  const input: AnalysisInput = {
    cds,
    ...(args.has('upstream') ? { upstream: readSequence(args.get('upstream')![0]!) } : {}),
    ...(args.has('downstream') ? { downstream: readSequence(args.get('downstream')![0]!) } : {}),
    ...(args.has('protect') ? { protectedRegions: args.get('protect')!.map((r) => parseRegion(r, 'protect')) } : {}),
    ...(args.has('lock') ? { lockedRegions: args.get('lock')!.map((r) => parseRegion(r, 'lock')) } : {}),
    ...(args.has('domain') ? { domains: args.get('domain')!.map(parseDomain) } : {}),
  };
  const sensitivity = args.has('sensitivity') ? Number(args.get('sensitivity')![0]) : 80;
  if (sensitivity > MAX_USEFUL_SENSITIVITY) {
    console.error(
      `warning: sensitivity ${sensitivity}% is above the useful ceiling of ${MAX_USEFUL_SENSITIVITY}%. ` +
      'The extra sites score below almost every real host site, so most edits from here are noise ' +
      'that costs codon adaptation and repeat length. See docs/sensitivity.md.',
    );
  }
  return { input, model, sensitivity, name: path };
}

function printAnalysis(analysis: Analysis, model: SpliceModel): void {
  const { thresholds } = analysis;
  console.error(
    `model ${model.id} (${model.organism})  sensitivity ${thresholds.sensitivity}%  ` +
    `donor >= ${thresholds.donor} (${thresholds.donorFpPerKb}/kb expected by chance)  ` +
    `acceptor >= ${thresholds.acceptor} (${thresholds.acceptorFpPerKb}/kb)`,
  );

  const donors = analysis.hits.filter((h) => h.type === 'donor');
  const acceptors = analysis.hits.filter((h) => h.type === 'acceptor');
  console.error(`\n${donors.length} donor-like, ${acceptors.length} acceptor-like, ${analysis.crypticIntrons.length} cryptic intron candidates`);

  if (analysis.hits.length > 0) {
    console.error('\n  type      nt  codon  window          score  percentile');
    for (const hit of analysis.hits) {
      const offset = hit.boundary - analysis.layout.cdsStart;
      const codon = offset >= 0 ? String(Math.floor(offset / 3) + 1) : '-';
      const spec = hit.type === 'donor' ? model.donor : model.acceptor;
      const shown = `${hit.window.slice(0, spec.coreOffset)}|${hit.window.slice(spec.coreOffset)}`;
      console.error(
        `  ${hit.type.padEnd(8)} ${String(offset).padStart(5)} ${codon.padStart(6)}  ${shown.padEnd(26)} ` +
        `${hit.normalised.toFixed(4)}  ${String(hit.percentile).padStart(5)}`,
      );
    }
  }

  if (analysis.crypticIntrons.length > 0) {
    console.error('\n  cryptic introns (highest composite score first)');
    for (const intron of analysis.crypticIntrons.slice(0, 20)) {
      const c = intron.consequence;
      const effect = c.kind === 'in-frame-deletion'
        ? `in-frame deletion of residues ${c.lostResidues?.[0]}-${c.lostResidues?.[1]}`
        : c.kind === 'frameshift' ? `frameshift, premature stop at residue ${c.prematureStopAt}` : c.kind;
      const domains = c.affectedDomains.length > 0 ? `  [${c.affectedDomains.join(', ')}]` : '';
      console.error(
        `  nt ${intron.start - analysis.layout.cdsStart}..${intron.end - analysis.layout.cdsStart} ` +
        `len ${intron.length}  score ${intron.score.toFixed(4)}  ` +
        `bp ${intron.branchPoint?.normalised.toFixed(2) ?? '-'}  py ${intron.pyrimidineFraction.toFixed(2)}  ` +
        `-> ${effect}, ${(c.productFraction * 100).toFixed(0)}% of the protein remains${domains}`,
      );
    }
  }
}

function scanCommand(argv: string[]): void {
  const args = parseArgs(argv);
  const { input, model, sensitivity } = loadScanInput(args);
  const analysis = analyze(input, model, { sensitivity });
  printAnalysis(analysis, model);
  const jsonPath = args.get('json')?.[0];
  if (jsonPath !== undefined) {
    writeFileSync(jsonPath, `${JSON.stringify({ model: model.id, sensitivity, ...analysis, compiled: undefined }, null, 2)}\n`);
    console.error(`\nwrote ${jsonPath}`);
  }
}

function fixCommand(argv: string[]): void {
  const args = parseArgs(argv);
  const { input, model, sensitivity, name } = loadScanInput(args);
  const result = repair(input, model, {
    sensitivity,
    ...(args.has('rare-codon-floor') ? { rareCodonFloor: Number(args.get('rare-codon-floor')![0]) } : {}),
    ...(args.has('protect-5prime') ? { fivePrimeProtectedNt: Number(args.get('protect-5prime')![0]) } : {}),
    ...(args.has('lone-donors') ? { includeLoneDonors: args.get('lone-donors')![0] !== 'false' } : {}),
  });

  const before = describeConstraints(input.cds, { enzymes: DEFAULT_ENZYMES });
  const after = describeConstraints(result.sequence, { enzymes: DEFAULT_ENZYMES });
  const changed = [...input.cds].filter((base, i) => base !== result.sequence[i]).length;

  console.error(`\n${result.edits.length} edits over ${result.iterations} iterations`);
  for (const edit of result.edits) {
    console.error(
      `  codon ${String(edit.codonIndex + 1).padStart(4)} ${edit.aminoAcid}  ${edit.from} -> ${edit.to}  ` +
      `${edit.ntChanged} nt   ${edit.reason}`,
    );
  }
  for (const item of result.unfixable) console.error(`  UNFIXABLE  ${item.description}`);

  const row = (label: string, b: string, a: string): void =>
    console.error(`  ${label.padEnd(24)} ${b.padStart(12)} -> ${a.padStart(12)}`);
  console.error('\n  metric                         before           after');
  row('donor-like sites', String(result.before.hits.filter((h) => h.type === 'donor').length),
    String(result.after.hits.filter((h) => h.type === 'donor').length));
  row('cryptic introns', String(result.before.crypticIntrons.length), String(result.after.crypticIntrons.length));
  row('CAI', caiOf(input.cds, model).toFixed(4), caiOf(result.sequence, model).toFixed(4));
  row('GC', before.gc.toFixed(4), after.gc.toFixed(4));
  row('GC in 50 nt windows', `${before.windowedGc.min.toFixed(2)}-${before.windowedGc.max.toFixed(2)}`,
    `${after.windowedGc.min.toFixed(2)}-${after.windowedGc.max.toFixed(2)}`);
  row('longest homopolymer', String(before.longestHomopolymer.length), String(after.longestHomopolymer.length));
  row('longest direct repeat', String(before.longestDirectRepeat), String(after.longestDirectRepeat));
  row('restriction sites', String(before.restrictionSites.length), String(after.restrictionSites.length));
  console.error(`\n  ${changed} of ${input.cds.length} nt changed (${(100 - (100 * changed) / input.cds.length).toFixed(2)}% identity), protein unchanged`);

  const out = required(args, 'out');
  mkdirSync(dirname(out), { recursive: true });
  const label = args.get('label')?.join(' ') ?? `${name} cryptic splice sites removed with ${model.id}`;
  writeFileSync(out, `>${label}\n${(result.sequence.match(/.{1,60}/g) ?? []).join('\n')}\n`);
  console.error(`\nwrote ${out}`);

  const reportPath = args.get('report')?.[0];
  if (reportPath !== undefined) {
    writeFileSync(reportPath, `${JSON.stringify({
      model: model.id, sensitivity, edits: result.edits, unfixable: result.unfixable,
      ntChanged: changed, before, after,
    }, null, 2)}\n`);
    console.error(`wrote ${reportPath}`);
  }
}

const [command, ...rest] = process.argv.slice(2);
try {
  if (command === 'build-model') buildModelCommand(rest);
  else if (command === 'scan') scanCommand(rest);
  else if (command === 'fix') fixCommand(rest);
  else {
    console.error([
      'usage:',
      '  algae-splice build-model --genome <fasta|dir> --annotation <genbank|gff3|dir> --id <id> --out <json>',
      '  algae-splice scan --model <json> --in <fasta> [--sensitivity 80] [--upstream <fasta>] [--downstream <fasta>]',
      '                    [--protect 1-45] [--lock 300-320] [--domain 1-200:ZF array] [--json <out>]',
      '  algae-splice fix  --model <json> --in <fasta> --out <fasta> [--report <json>] [scan options]',
    ].join('\n'));
    process.exit(1);
  }
} catch (error) {
  console.error(`error: ${error instanceof Error ? error.message : String(error)}`);
  process.exit(1);
}
