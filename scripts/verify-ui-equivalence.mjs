#!/usr/bin/env node
/**
 * Checks that the published page and the CLI produce byte-identical output.
 *
 * They share src/core, so they should never diverge — this catches the case where logic
 * leaks into the UI layer. Not wired into CI because it needs a browser; run it by hand
 * after touching web/ or src/core/.
 *
 *   npm run build
 *   npm install --no-save playwright
 *   node scripts/verify-ui-equivalence.mjs data/seq/ZFN01.fa [more.fa ...]
 *
 * Sequences are read locally and never leave the machine, exactly as in normal use.
 */

import { chromium } from 'playwright';
import { execFileSync } from 'node:child_process';
import { mkdtempSync, readFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

const SENSITIVITY = 80;
const MODEL = 'models/apro-utex250a.json';
const PAGE = new URL('../dist/index.html', import.meta.url).href;

const files = process.argv.slice(2);
if (files.length === 0) {
  console.error('usage: node scripts/verify-ui-equivalence.mjs <cds.fa> [...]');
  process.exit(1);
}

const bases = (text) => text.split('\n').filter((line) => !line.startsWith('>')).join('').replace(/\s/g, '').toUpperCase();

const browser = await chromium.launch(
  process.env.CHROMIUM_PATH ? { executablePath: process.env.CHROMIUM_PATH } : {},
);
let failures = 0;

for (const file of files) {
  const cds = bases(readFileSync(file, 'utf8'));

  const out = join(mkdtempSync(join(tmpdir(), 'algae-')), 'fixed.fa');
  execFileSync('node', [
    'cli/algae-splice.ts', 'fix', '--model', MODEL, '--in', file,
    '--out', out, '--sensitivity', String(SENSITIVITY),
  ], { stdio: 'ignore' });
  const fromCli = bases(readFileSync(out, 'utf8'));

  const page = await browser.newPage({ acceptDownloads: true });
  await page.goto(PAGE);
  const sensitivity = await page.locator('#sens').inputValue();
  const model = await page.locator('#model').inputValue();
  await page.fill('#cds', cds);
  await page.waitForTimeout(600);
  await page.getByRole('button', { name: /除去する/ }).click();
  await page.waitForTimeout(3000);
  const [download] = await Promise.all([
    page.waitForEvent('download'),
    page.getByRole('button', { name: '実行記録 JSON' }).click(),
  ]);
  const run = JSON.parse(readFileSync(await download.path(), 'utf8'));
  await page.close();

  // The page defaults must match what the CLI was told, or the comparison proves nothing.
  const defaultsMatch = Number(sensitivity) === SENSITIVITY && MODEL.includes(model);
  const identical = run.sequence === fromCli;
  if (!defaultsMatch || !identical) failures++;

  console.log(`${file}`);
  console.log(`  page defaults: model=${model} sensitivity=${sensitivity}% ${defaultsMatch ? 'ok' : 'MISMATCH with the CLI run'}`);
  console.log(`  edits=${run.edits.length} unfixable=${run.unfixable.length}`);
  console.log(`  UI output === CLI output : ${identical ? 'IDENTICAL' : 'DIFFERENT'} (${run.sequence.length} vs ${fromCli.length} nt)`);
  if (!identical) {
    const differing = [...run.sequence].flatMap((base, i) => (base === fromCli[i] ? [] : [i]));
    console.log(`  differing positions: ${differing.slice(0, 20).join(', ')}`);
  }
}

await browser.close();
console.log(failures === 0 ? '\nall sequences byte-identical' : `\n${failures} sequence(s) FAILED`);
process.exit(failures === 0 ? 0 : 1);
