/** Ties scanning and pairing together into one analysis of a CDS in its context. */

import { compileModel, scanSites, fpPerKbAtThreshold, DEFAULT_SENSITIVITY, type CompiledModel, type ScanOptions, type SiteHit } from './scanSplice.ts';
import { findCrypticIntrons, type CrypticIntron, type Domain, type Layout, type PairOptions } from './pairIntron.ts';
import { isPureACGT, translate } from './sequence.ts';
import type { SpliceModel } from './model.ts';

export interface Region {
  start: number;
  end: number;
  label?: string;
}

export interface AnalysisInput {
  cds: string;
  /** Read-only 5'/3' context. Scanned and paired against, but never edited. */
  upstream?: string;
  downstream?: string;
  /** CDS ranges excluded from scanning and editing, e.g. a deliberately inserted intron. 0-based, half-open. */
  protectedRegions?: Region[];
  /** CDS ranges that may be scanned but never edited, e.g. a cloning junction. 0-based, half-open. */
  lockedRegions?: Region[];
  domains?: Domain[];
}

export interface Analysis {
  layout: Layout;
  compiled: CompiledModel;
  hits: SiteHit[];
  crypticIntrons: CrypticIntron[];
  thresholds: { donor: number; acceptor: number; sensitivity: number; donorFpPerKb: number; acceptorFpPerKb: number };
  protein: string;
}

export function validateCds(cds: string): string[] {
  const problems: string[] = [];
  if (!isPureACGT(cds)) problems.push('sequence contains characters other than A, C, G and T');
  if (cds.length % 3 !== 0) problems.push(`length ${cds.length} is not a multiple of 3`);
  if (!cds.startsWith('ATG')) problems.push('does not start with ATG');
  const protein = translate(cds);
  const internalStop = protein.slice(0, -1).indexOf('*');
  if (internalStop !== -1) problems.push(`internal stop codon at residue ${internalStop + 1}`);
  return problems;
}

export function analyze(
  input: AnalysisInput,
  model: SpliceModel,
  options: ScanOptions & PairOptions = {},
): Analysis {
  const upstream = (input.upstream ?? '').toUpperCase();
  const downstream = (input.downstream ?? '').toUpperCase();
  const cds = input.cds.toUpperCase();
  const layout: Layout = {
    combined: upstream + cds + downstream,
    cdsStart: upstream.length,
    cdsEnd: upstream.length + cds.length,
    ...(input.domains === undefined ? {} : { domains: input.domains }),
  };

  const excluded = (input.protectedRegions ?? []).map(
    (region): [number, number] => [layout.cdsStart + region.start, layout.cdsStart + region.end],
  );
  const compiled = compileModel(model, options);
  const hits = scanSites(layout.combined, compiled, { ...options, excluded });
  const crypticIntrons = findCrypticIntrons(layout, hits, compiled, options);

  return {
    layout,
    compiled,
    hits,
    crypticIntrons,
    thresholds: {
      donor: compiled.donor.threshold,
      acceptor: compiled.acceptor.threshold,
      sensitivity: options.sensitivity ?? DEFAULT_SENSITIVITY,
      donorFpPerKb: fpPerKbAtThreshold(model.calibration.donor, compiled.donor.threshold),
      acceptorFpPerKb: fpPerKbAtThreshold(model.calibration.acceptor, compiled.acceptor.threshold),
    },
    protein: translate(cds),
  };
}

/** Half-open CDS ranges that the repair engine must not touch. */
export function editableMask(input: AnalysisInput): Array<[number, number]> {
  return [...(input.protectedRegions ?? []), ...(input.lockedRegions ?? [])].map(
    (region): [number, number] => [region.start, region.end],
  );
}
