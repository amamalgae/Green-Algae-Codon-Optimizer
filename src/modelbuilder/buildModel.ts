/**
 * Turns a genome plus its annotation into a host splice model.
 *
 * The calibration step is what makes the resulting scores interpretable: real host splice
 * sites give the true distribution, and windows in mature coding sequence that carry the
 * core dinucleotide but are not splice sites give the decoy distribution. A spliced CDS
 * contains no introns by construction, so it is exactly the right decoy set for scanning a
 * synthetic CDS.
 */

import { Pwm, countWindows, quantiles, round4, type CountMatrix } from '../core/pwm.ts';
import { baseComposition, isPureACGT, type Base } from '../core/sequence.ts';
import { countCodons, isCleanCds } from '../core/codonUsage.ts';
import type { CalibrationEntry, SpliceModel } from '../core/model.ts';
import {
  acceptorWindow, donorWindow, intronSequence, splicedSequence, uniqueIntrons,
  type Intron, type Transcript,
} from './annotation.ts';
import { learnBranchPoint } from './branchPoint.ts';

const QUANTILE_POINTS = [1, 5, 10, 25, 50, 75, 90, 95, 99] as const;
const SENSITIVITY_POINTS = [99, 95, 90, 80, 70, 60, 50] as const;

export interface BuildOptions {
  id: string;
  organism: string;
  source: string;
  note?: string;
  sequences: Map<string, string>;
  transcripts: Transcript[];
  codingTranscripts: Transcript[];
  donorExonic?: number;
  donorIntronic?: number;
  acceptorIntronic?: number;
  acceptorExonic?: number;
  donorCoreMotifs?: string[];
  acceptorCoreMotifs?: string[];
  branchPointLength?: number;
  branchPointSearch?: [number, number];
  /** Sensitivity to real splice sites the recommended threshold should retain, in percent. */
  sensitivity?: number;
  seed?: number;
}

export interface BuildReport {
  intronsFound: number;
  intronsUsable: number;
  intronsCanonical: number;
  terminalDinucleotides: Array<{ pair: string; count: number; fraction: number }>;
  cdsUsed: number;
  cdsBases: number;
  donorConsensus: string;
  acceptorConsensus: string;
  donorInformationContent: number[];
  acceptorInformationContent: number[];
  branchPointLogLikelihood: number | null;
  branchPointInformationContent: number[] | null;
  warnings: string[];
}

export function buildModel(options: BuildOptions): { model: SpliceModel; report: BuildReport } {
  const donorExonic = options.donorExonic ?? 3;
  const donorIntronic = options.donorIntronic ?? 6;
  const acceptorIntronic = options.acceptorIntronic ?? 20;
  const acceptorExonic = options.acceptorExonic ?? 3;
  const donorCoreMotifs = options.donorCoreMotifs ?? ['GT', 'GC'];
  const acceptorCoreMotifs = options.acceptorCoreMotifs ?? ['AG'];
  const branchPointLength = options.branchPointLength ?? 7;
  const branchPointSearch = options.branchPointSearch ?? [-40, -18];
  const sensitivity = options.sensitivity ?? 95;
  const warnings: string[] = [];

  // ---- coding sequences: background composition, codon usage, and the decoy set ----
  const cdsSequences: string[] = [];
  let cdsBases = 0;
  for (const transcript of options.codingTranscripts) {
    const seq = options.sequences.get(transcript.seqId);
    if (seq === undefined) continue;
    const cds = splicedSequence(seq, transcript);
    if (cds === null || !isPureACGT(cds) || !isCleanCds(cds)) continue;
    cdsSequences.push(cds);
    cdsBases += cds.length;
  }
  if (cdsSequences.length === 0) throw new Error('buildModel: no usable coding sequences');
  const background = baseComposition(cdsSequences) as Record<Base, number>;

  // ---- introns ----
  const introns = uniqueIntrons(options.transcripts);
  const terminalCounts = new Map<string, number>();
  const canonical: Array<{ intron: Intron; donor: string; acceptor: string; sequence: string }> = [];
  let usable = 0;

  for (const intron of introns) {
    const seq = options.sequences.get(intron.seqId);
    if (seq === undefined) continue;
    const sequence = intronSequence(seq, intron);
    const donor = donorWindow(seq, intron, donorExonic, donorIntronic);
    const acceptor = acceptorWindow(seq, intron, acceptorIntronic, acceptorExonic);
    if (sequence === null || donor === null || acceptor === null) continue;
    if (sequence.length < 4 || !isPureACGT(donor) || !isPureACGT(acceptor)) continue;
    usable++;
    const pair = `${sequence.slice(0, 2)}..${sequence.slice(-2)}`;
    terminalCounts.set(pair, (terminalCounts.get(pair) ?? 0) + 1);
    const donorCore = donor.slice(donorExonic, donorExonic + 2);
    const acceptorCore = acceptor.slice(acceptorIntronic - 2, acceptorIntronic);
    if (!donorCoreMotifs.includes(donorCore) || !acceptorCoreMotifs.includes(acceptorCore)) continue;
    canonical.push({ intron, donor, acceptor, sequence });
  }
  if (canonical.length === 0) throw new Error('buildModel: no canonical introns found');
  if (canonical.length < 300) {
    warnings.push(`only ${canonical.length} canonical introns; the matrices will be noisy`);
  }

  const donorLength = donorExonic + donorIntronic;
  const acceptorLength = acceptorIntronic + acceptorExonic;
  const donorCounts = countWindows(canonical.map((c) => c.donor), donorLength).counts;
  const acceptorCounts = countWindows(canonical.map((c) => c.acceptor), acceptorLength).counts;
  const donorPwm = new Pwm(donorCounts, background);
  const acceptorPwm = new Pwm(acceptorCounts, background);

  // ---- calibration ----
  const donorCalibration = calibrate(
    donorPwm, canonical.map((c) => c.donor), cdsSequences, donorExonic, donorCoreMotifs, cdsBases, sensitivity,
  );
  const acceptorCalibration = calibrate(
    acceptorPwm, canonical.map((c) => c.acceptor), cdsSequences, acceptorIntronic - 2, acceptorCoreMotifs,
    cdsBases, sensitivity,
  );

  // ---- intron length distribution ----
  const lengths = canonical.map((c) => c.sequence.length).sort((a, b) => a - b);
  const at = (p: number): number => lengths[Math.min(lengths.length - 1, Math.ceil((p / 100) * lengths.length) - 1)]!;

  // ---- branch point, learned from the 3' end of real introns ----
  const [bpFrom, bpTo] = branchPointSearch;
  const bpWindows: string[] = [];
  for (const { sequence } of canonical) {
    const start = sequence.length + bpFrom;
    const end = sequence.length + bpTo + 1;
    if (start < 0 || end - start < branchPointLength) continue;
    bpWindows.push(sequence.slice(start, end));
  }
  const branchPoint = learnBranchPoint(bpWindows, branchPointLength, { seed: options.seed ?? 1 });
  if (branchPoint === null) warnings.push('branch-point motif could not be learned; the term is omitted');

  // ---- polypyrimidine tract ----
  const pyrimidineFractions = canonical
    .map(({ sequence }) => {
      const region = sequence.slice(Math.max(0, sequence.length - 25), sequence.length - 5);
      if (region.length === 0) return null;
      let pyrimidines = 0;
      for (const ch of region) if (ch === 'C' || ch === 'T') pyrimidines++;
      return pyrimidines / region.length;
    })
    .filter((v): v is number => v !== null)
    .sort((a, b) => a - b);

  const model: SpliceModel = {
    schemaVersion: 1,
    id: options.id,
    organism: options.organism,
    provenance: {
      source: options.source,
      nIntrons: canonical.length,
      nCds: cdsSequences.length,
      builtAt: new Date().toISOString().slice(0, 10),
      builtBy: 'modelbuilder v0.1',
      ...(options.note === undefined ? {} : { note: options.note }),
    },
    background: mapValues(background, round4) as Record<Base, number>,
    donor: {
      window: [-donorExonic, donorIntronic],
      coreOffset: donorExonic,
      coreMotifs: donorCoreMotifs,
      counts: donorCounts,
      pseudocount: 0.25,
    },
    acceptor: {
      window: [-acceptorIntronic, acceptorExonic],
      coreOffset: acceptorIntronic - 2,
      coreMotifs: acceptorCoreMotifs,
      counts: acceptorCounts,
      pseudocount: 0.25,
    },
    ...(branchPoint === null ? {} : {
      branchPoint: {
        length: branchPointLength,
        searchWindow: branchPointSearch,
        branchAOffset: branchPoint.branchAOffset,
        counts: branchPoint.counts,
        pseudocount: 0.25,
      },
    }),
    polyPyrimidine: {
      window: [-25, -5],
      minPyrimidineFraction: round4(pyrimidineFractions[Math.floor(pyrimidineFractions.length * 0.25)] ?? 0.5),
    },
    intronLength: {
      min: lengths[0]!, p1: at(1), p5: at(5), median: at(50), p95: at(95), p99: at(99),
      max: lengths[lengths.length - 1]!,
    },
    calibration: { donor: donorCalibration, acceptor: acceptorCalibration },
    codonUsage: countCodons(cdsSequences),
  };

  const terminalDinucleotides = [...terminalCounts.entries()]
    .sort((a, b) => b[1] - a[1])
    .slice(0, 6)
    .map(([pair, count]) => ({ pair, count, fraction: round4(count / usable) }));

  return {
    model,
    report: {
      intronsFound: introns.length,
      intronsUsable: usable,
      intronsCanonical: canonical.length,
      terminalDinucleotides,
      cdsUsed: cdsSequences.length,
      cdsBases,
      donorConsensus: donorPwm.consensus(),
      acceptorConsensus: acceptorPwm.consensus(),
      donorInformationContent: donorPwm.informationContent().map(round4),
      acceptorInformationContent: acceptorPwm.informationContent().map(round4),
      branchPointLogLikelihood: branchPoint?.logLikelihood ?? null,
      branchPointInformationContent: branchPoint === null
        ? null
        : new Pwm(branchPoint.counts, background).informationContent().map(round4),
      warnings,
    },
  };
}

/**
 * Score real sites against decoys drawn from mature coding sequence, then set the threshold
 * that retains `sensitivity` percent of real sites and report the false-positive rate it costs.
 */
function calibrate(
  pwm: Pwm,
  trueWindows: readonly string[],
  cdsSequences: readonly string[],
  coreOffset: number,
  coreMotifs: readonly string[],
  cdsBases: number,
  sensitivity: number,
): CalibrationEntry {
  const trueScores: number[] = [];
  for (const window of trueWindows) {
    const score = pwm.scoreNormalised(window);
    if (score !== null) trueScores.push(score);
  }

  const decoyScores: number[] = [];
  for (const cds of cdsSequences) {
    for (let i = 0; i + pwm.length <= cds.length; i++) {
      if (!coreMotifs.includes(cds.slice(i + coreOffset, i + coreOffset + 2))) continue;
      const score = pwm.scoreNormalised(cds.slice(i, i + pwm.length));
      if (score !== null) decoyScores.push(score);
    }
  }

  const sortedTrue = [...trueScores].sort((a, b) => a - b);
  const sortedDecoy = [...decoyScores].sort((a, b) => a - b);
  const kb = cdsBases / 1000;

  const thresholdAt = (percent: number): number =>
    sortedTrue[Math.min(sortedTrue.length - 1, Math.max(0, Math.ceil(((100 - percent) / 100) * sortedTrue.length) - 1))] ?? 0;
  const decoysAtOrAbove = (threshold: number): number => sortedDecoy.length - lowerBound(sortedDecoy, threshold);

  const threshold = thresholdAt(sensitivity);

  return {
    trueQuantiles: quantiles(trueScores, QUANTILE_POINTS),
    decoyQuantiles: quantiles(decoyScores, QUANTILE_POINTS),
    recommendedThreshold: round4(threshold),
    fpPerKb: round4(decoysAtOrAbove(threshold) / kb),
    auc: round4(rankAuc(sortedTrue, sortedDecoy)),
    thresholdCurve: SENSITIVITY_POINTS.map((s) => {
      const t = thresholdAt(s);
      return { sensitivity: s, threshold: round4(t), fpPerKb: round4(decoysAtOrAbove(t) / kb) };
    }),
    nTrue: trueScores.length,
    nDecoy: decoyScores.length,
  };
}

/** First index whose value is >= target, in a sorted-ascending array. */
function lowerBound(sorted: readonly number[], target: number): number {
  let low = 0;
  let high = sorted.length;
  while (low < high) {
    const mid = (low + high) >>> 1;
    if (sorted[mid]! < target) low = mid + 1;
    else high = mid;
  }
  return low;
}

/**
 * Mann-Whitney AUC computed by merging two sorted arrays, so it stays linear even with
 * millions of decoys. Ties count as half, matching the usual definition.
 */
function rankAuc(sortedTrue: readonly number[], sortedDecoy: readonly number[]): number {
  if (sortedTrue.length === 0 || sortedDecoy.length === 0) return NaN;
  let wins = 0;
  let decoyIndex = 0;
  for (const score of sortedTrue) {
    while (decoyIndex < sortedDecoy.length && sortedDecoy[decoyIndex]! < score) decoyIndex++;
    let ties = 0;
    while (decoyIndex + ties < sortedDecoy.length && sortedDecoy[decoyIndex + ties] === score) ties++;
    wins += decoyIndex + ties / 2;
  }
  return wins / (sortedTrue.length * sortedDecoy.length);
}

function mapValues<T, U>(object: Record<string, T>, fn: (value: T) => U): Record<string, U> {
  return Object.fromEntries(Object.entries(object).map(([k, v]) => [k, fn(v)]));
}
