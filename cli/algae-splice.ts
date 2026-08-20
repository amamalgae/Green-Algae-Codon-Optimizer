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

const [command, ...rest] = process.argv.slice(2);
try {
  if (command === 'build-model') buildModelCommand(rest);
  else {
    console.error('usage: algae-splice build-model --genome <fasta|dir> --annotation <genbank|gff3|dir> --id <id> --out <json>');
    process.exit(1);
  }
} catch (error) {
  console.error(`error: ${error instanceof Error ? error.message : String(error)}`);
  process.exit(1);
}
