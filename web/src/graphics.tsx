import type { SpliceModel, PwmSpec, CalibrationEntry } from '../../src/core/model.ts';
import { Pwm } from '../../src/core/pwm.ts';
import type { CrypticIntron } from '../../src/core/pairIntron.ts';
import type { SiteHit } from '../../src/core/scanSplice.ts';
import type { Domain } from '../../src/core/pairIntron.ts';

const BASE_COLOUR: Record<string, string> = { A: '#3d8a55', C: '#2f6ea8', G: '#c08a1e', T: '#b0433c' };

/**
 * Above this, the sites newly picked up score below roughly 95% of the host's real splice
 * sites while the candidate count climbs by an order of magnitude, so the edits they cause
 * cost codon adaptation and repeat length for no gain. Measured on real ZFN constructs; see
 * docs/sensitivity.md.
 */
export const MAX_USEFUL_SENSITIVITY = 90;

/** Sequence logo: letter height is that base's share of the position's information content. */
export function SequenceLogo({ spec, model, height = 78 }: { spec: PwmSpec; model: SpliceModel; height?: number }) {
  const pwm = new Pwm(spec.counts, model.background, { pseudocount: spec.pseudocount });
  const information = pwm.informationContent(spec.pseudocount);
  const columnWidth = 17;
  const maxBits = 2;
  const labelSpace = 14;
  const topPad = 4; // letters can overshoot their cap height slightly
  // Glyph metrics for the reference font size below, so letters can be scaled to an
  // arbitrary height by transforming about their own baseline.
  const referenceSize = 100;
  const capHeight = 72;
  const glyphWidth = 62;

  return (
    <svg width={spec.counts.length * columnWidth} height={height + labelSpace + topPad} role="img"
         aria-label="sequence logo of the position weight matrix">
      {spec.counts.map((row, position) => {
        const total = row.reduce((a, b) => a + b, 0) || 1;
        const bits = Math.max(0, Math.min(maxBits, information[position] ?? 0));
        const stack = ['A', 'C', 'G', 'T']
          .map((base, index) => ({ base, share: (row[index] ?? 0) / total }))
          .sort((a, b) => a.share - b.share);
        let offset = 0;
        const centre = position * columnWidth + columnWidth / 2;
        return (
          <g key={position}>
            {stack.map(({ base, share }) => {
              const letterHeight = (share * bits / maxBits) * height;
              const baseline = height + topPad - offset;
              offset += letterHeight;
              if (letterHeight < 0.8) return null;
              return (
                <g key={base}
                   transform={`translate(${centre.toFixed(2)} ${baseline.toFixed(2)}) ` +
                              `scale(${(columnWidth / glyphWidth).toFixed(4)} ${(letterHeight / capHeight).toFixed(4)})`}>
                  <text x={0} y={0} textAnchor="middle" fontFamily="ui-monospace, monospace"
                        fontSize={referenceSize} fontWeight={700} fill={BASE_COLOUR[base]}>
                    {base}
                  </text>
                </g>
              );
            })}
            <text x={centre} y={height + topPad + 11} textAnchor="middle" fontSize={9} fill="var(--muted)">
              {spec.window[0] + position < 0 ? spec.window[0] + position : `+${spec.window[0] + position + 1}`}
            </text>
          </g>
        );
      })}
    </svg>
  );
}

/**
 * Sensitivity against the false positives it costs, with the chosen point marked and the
 * region past the useful ceiling shaded. Past that point the extra sites picked up score
 * below almost every real host site, so the edits they trigger are mostly noise.
 */
export function CalibrationCurve(
  { calibration, sensitivity, cap = MAX_USEFUL_SENSITIVITY, width = 300, height = 118 }:
  { calibration: CalibrationEntry; sensitivity: number; cap?: number; width?: number; height?: number },
) {
  const points = [...calibration.thresholdCurve].sort((a, b) => a.sensitivity - b.sensitivity);
  const maxFp = Math.max(...points.map((p) => p.fpPerKb), 1);
  const pad = { left: 34, right: 10, top: 20, bottom: 24 };
  const x = (s: number): number => pad.left + ((s - 50) / 50) * (width - pad.left - pad.right);
  const y = (fp: number): number => height - pad.bottom - (fp / maxFp) * (height - pad.top - pad.bottom);
  const path = points.map((p, i) => `${i === 0 ? 'M' : 'L'}${x(p.sensitivity).toFixed(1)},${y(p.fpPerKb).toFixed(1)}`).join(' ');
  const current = points.reduce((best, p) =>
    Math.abs(p.sensitivity - sensitivity) < Math.abs(best.sensitivity - sensitivity) ? p : best, points[0]!);

  return (
    <svg width={width} height={height} role="img"
         aria-label={`sensitivity against false positives per kb; past ${cap}% the false positive rate climbs steeply`}>
      <rect x={x(cap)} y={pad.top} width={width - pad.right - x(cap)} height={height - pad.top - pad.bottom}
            fill="var(--danger)" opacity={0.09} />
      <line x1={x(cap)} y1={pad.top} x2={x(cap)} y2={height - pad.bottom}
            stroke="var(--danger)" strokeWidth={1} strokeDasharray="3 2" opacity={0.7} />
      <text x={width - pad.right} y={pad.top - 7} textAnchor="end" fontSize={9} fill="var(--danger)">
        {cap}% 超は偽陽性が急増
      </text>

      <line x1={pad.left} y1={height - pad.bottom} x2={width - pad.right} y2={height - pad.bottom} stroke="var(--line)" />
      <line x1={pad.left} y1={pad.top} x2={pad.left} y2={height - pad.bottom} stroke="var(--line)" />
      <path d={path} fill="none" stroke="var(--accent)" strokeWidth={1.8} />
      <circle cx={x(current.sensitivity)} cy={y(current.fpPerKb)} r={4} fill="var(--accent)" />

      <text x={pad.left - 4} y={pad.top + 4} textAnchor="end" fontSize={9} fill="var(--muted)">{maxFp.toFixed(0)}</text>
      <text x={pad.left - 4} y={height - pad.bottom} textAnchor="end" fontSize={9} fill="var(--muted)">0</text>
      <text x={pad.left} y={height - 6} fontSize={9} fill="var(--muted)">50%</text>
      <text x={x(cap)} y={height - 6} textAnchor="middle" fontSize={9} fill="var(--danger)">{cap}%</text>
      <text x={width - pad.right} y={height - 6} textAnchor="end" fontSize={9} fill="var(--muted)">100%</text>
      <text x={pad.left + 4} y={pad.top + 4} fontSize={9} fill="var(--muted)">false positives / kb</text>
    </svg>
  );
}

export interface TrackProps {
  length: number;
  cdsStart: number;
  cdsEnd: number;
  hits: readonly SiteHit[];
  crypticIntrons: readonly CrypticIntron[];
  domains: readonly Domain[];
  editedCodons: readonly number[];
  selected: string | null;
  onSelect: (key: string | null) => void;
}

/** Linear map of the construct: domains, site marks, cryptic intron arcs and edits. */
export function Track(props: TrackProps) {
  const width = 1080;
  const pad = 12;
  const usable = width - pad * 2;
  const axisY = 96;
  const scale = (position: number): number => pad + (position / Math.max(1, props.length)) * usable;
  const arcHeight = 62;

  return (
    <svg viewBox={`0 0 ${width} 150`} width="100%" height={150} role="img" aria-label="map of the construct">
      {props.crypticIntrons.map((intron) => {
        const key = `intron:${intron.start}-${intron.end}`;
        const x1 = scale(intron.start);
        const x2 = scale(intron.end);
        const lift = arcHeight * (0.45 + 0.55 * Math.min(1, intron.score));
        const active = props.selected === key;
        return (
          <path key={key} d={`M${x1},${axisY} Q${(x1 + x2) / 2},${axisY - lift} ${x2},${axisY}`}
                fill="none" stroke={intron.consequence.kind === 'frameshift' ? 'var(--danger)' : 'var(--warn)'}
                strokeWidth={active ? 2.6 : 1.3} opacity={active ? 1 : 0.65}
                style={{ cursor: 'pointer' }}
                onClick={() => props.onSelect(active ? null : key)} />
        );
      })}

      <rect x={scale(props.cdsStart)} y={axisY} width={scale(props.cdsEnd) - scale(props.cdsStart)} height={12}
            fill="var(--panel-2)" stroke="var(--line)" rx={2} />
      {props.cdsStart > 0 && <rect x={pad} y={axisY + 3} width={scale(props.cdsStart) - pad} height={6} fill="var(--line)" />}
      {props.cdsEnd < props.length && (
        <rect x={scale(props.cdsEnd)} y={axisY + 3} width={width - pad - scale(props.cdsEnd)} height={6} fill="var(--line)" />
      )}

      {props.domains.map((domain) => (
        <g key={domain.name}>
          <rect x={scale(props.cdsStart + (domain.start - 1) * 3)} y={axisY + 1}
                width={Math.max(2, scale(props.cdsStart + domain.end * 3) - scale(props.cdsStart + (domain.start - 1) * 3))}
                height={10} fill="var(--accent)" opacity={0.28} rx={2} />
          <text x={scale(props.cdsStart + (domain.start - 1) * 3) + 3} y={axisY + 26} fontSize={9} fill="var(--muted)">
            {domain.name}
          </text>
        </g>
      ))}

      {props.hits.map((hit) => {
        const key = `${hit.type}:${hit.boundary}`;
        const x = scale(hit.boundary);
        const active = props.selected === key;
        const colour = hit.type === 'donor' ? 'var(--danger)' : 'var(--accent)';
        return hit.type === 'donor' ? (
          <polygon key={key} points={`${x},${axisY - 2} ${x - 4},${axisY - 11} ${x + 4},${axisY - 11}`}
                   fill={colour} opacity={active ? 1 : 0.8} style={{ cursor: 'pointer' }}
                   onClick={() => props.onSelect(active ? null : key)} />
        ) : (
          <polygon key={key} points={`${x},${axisY + 14} ${x - 4},${axisY + 23} ${x + 4},${axisY + 23}`}
                   fill={colour} opacity={active ? 1 : 0.8} style={{ cursor: 'pointer' }}
                   onClick={() => props.onSelect(active ? null : key)} />
        );
      })}

      {props.editedCodons.map((codon) => (
        <rect key={codon} x={scale(props.cdsStart + codon * 3) - 1} y={axisY - 16} width={2.5} height={44}
              fill="var(--accent)" />
      ))}
    </svg>
  );
}
