/**
 * Scans a sequence for splice-site-like windows under a host model.
 *
 * Splicing acts on the sense strand of the pre-mRNA, so this scans one strand only.
 * (Motif checks that are strand-agnostic, such as restriction sites, live in constraints.ts.)
 */

import { Pwm } from './pwm.ts';
import type { CalibrationEntry, PwmSpec, SpliceModel } from './model.ts';

export type SiteType = 'donor' | 'acceptor';

export interface SiteHit {
  type: SiteType;
  /**
   * Index of the intron boundary base: the first intron base for a donor, the last for an
   * acceptor. This is the coordinate a cryptic intron is built from.
   */
  boundary: number;
  /** Index where the scored window starts. */
  windowStart: number;
  window: string;
  core: string;
  raw: number;
  normalised: number;
  /** Where the score falls within the host's real sites, in percent. */
  percentile: number;
  /** normalised - threshold. Positive means flagged; comparable across models. */
  excess: number;
}

export interface ScanOptions {
  /** Explicit threshold on the normalised score. Overrides `sensitivity`. */
  donorThreshold?: number;
  acceptorThreshold?: number;
  /** Percent of real host sites the threshold should retain. */
  sensitivity?: number;
  /** Half-open [start, end) index ranges that are not scanned, e.g. a deliberate intron. */
  excluded?: Array<[number, number]>;
}

export const DEFAULT_SENSITIVITY = 80;

export interface CompiledModel {
  model: SpliceModel;
  donor: CompiledSite;
  acceptor: CompiledSite;
}

export interface CompiledSite {
  spec: PwmSpec;
  pwm: Pwm;
  threshold: number;
  percentileOf: (normalised: number) => number;
}

export function compileModel(model: SpliceModel, options: ScanOptions = {}): CompiledModel {
  const sensitivity = options.sensitivity ?? DEFAULT_SENSITIVITY;
  return {
    model,
    donor: compileSite(model.donor, model.calibration.donor, model.background, options.donorThreshold, sensitivity),
    acceptor: compileSite(model.acceptor, model.calibration.acceptor, model.background, options.acceptorThreshold, sensitivity),
  };
}

function compileSite(
  spec: PwmSpec,
  calibration: CalibrationEntry,
  background: SpliceModel['background'],
  explicit: number | undefined,
  sensitivity: number,
): CompiledSite {
  const pwm = new Pwm(spec.counts, background, { pseudocount: spec.pseudocount });
  return {
    spec,
    pwm,
    threshold: explicit ?? thresholdAtSensitivity(calibration, sensitivity),
    percentileOf: percentileInterpolator(calibration.trueQuantiles),
  };
}

/** Nearest point on the stored curve, so the reported cost matches what was calibrated. */
export function thresholdAtSensitivity(calibration: CalibrationEntry, sensitivity: number): number {
  let best = calibration.thresholdCurve[0];
  for (const point of calibration.thresholdCurve) {
    if (best === undefined || Math.abs(point.sensitivity - sensitivity) < Math.abs(best.sensitivity - sensitivity)) {
      best = point;
    }
  }
  return best?.threshold ?? calibration.recommendedThreshold;
}

export function fpPerKbAtThreshold(calibration: CalibrationEntry, threshold: number): number {
  let best = calibration.thresholdCurve[0];
  for (const point of calibration.thresholdCurve) {
    if (best === undefined || Math.abs(point.threshold - threshold) < Math.abs(best.threshold - threshold)) best = point;
  }
  return best?.fpPerKb ?? NaN;
}

/** Linear interpolation across the stored quantiles of the host's real sites. */
function percentileInterpolator(quantiles: Record<string, number>): (normalised: number) => number {
  const points = Object.entries(quantiles)
    .map(([key, value]) => ({ percentile: Number(key.slice(1)), score: value }))
    .sort((a, b) => a.score - b.score);
  return (normalised: number): number => {
    if (points.length === 0) return NaN;
    if (normalised <= points[0]!.score) return points[0]!.percentile;
    if (normalised >= points[points.length - 1]!.score) return points[points.length - 1]!.percentile;
    for (let i = 1; i < points.length; i++) {
      const low = points[i - 1]!;
      const high = points[i]!;
      if (normalised <= high.score) {
        const span = high.score - low.score;
        const fraction = span === 0 ? 0 : (normalised - low.score) / span;
        return Math.round((low.percentile + fraction * (high.percentile - low.percentile)) * 10) / 10;
      }
    }
    return points[points.length - 1]!.percentile;
  };
}

export function scanSites(seq: string, compiled: CompiledModel, options: ScanOptions = {}): SiteHit[] {
  const excluded = options.excluded ?? [];
  const hits: SiteHit[] = [];
  for (const type of ['donor', 'acceptor'] as const) {
    const site = compiled[type];
    const { spec, pwm } = site;
    const length = pwm.length;
    for (let start = 0; start + length <= seq.length; start++) {
      const core = seq.slice(start + spec.coreOffset, start + spec.coreOffset + 2);
      if (!spec.coreMotifs.includes(core)) continue;
      const boundary = type === 'donor' ? start + spec.coreOffset : start + spec.coreOffset + 1;
      if (excluded.some(([from, to]) => boundary >= from && boundary < to)) continue;
      const window = seq.slice(start, start + length);
      const raw = pwm.score(window);
      if (raw === null) continue;
      const normalised = pwm.normalise(raw);
      if (normalised < site.threshold) continue;
      hits.push({
        type,
        boundary,
        windowStart: start,
        window,
        core,
        raw: Math.round(raw * 100) / 100,
        normalised: Math.round(normalised * 1e4) / 1e4,
        percentile: site.percentileOf(normalised),
        excess: Math.round((normalised - site.threshold) * 1e4) / 1e4,
      });
    }
  }
  return hits.sort((a, b) => b.excess - a.excess);
}
