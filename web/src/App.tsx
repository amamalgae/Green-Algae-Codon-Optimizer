import { useMemo, useState, useTransition } from 'react';
import aproModel from '../../models/apro-utex250a.json';
import aproModelH2 from '../../models/apro-utex250a-h2.json';
import { analyze, validateCds, type AnalysisInput, type Region } from '../../src/core/analyze.ts';
import { repair, caiOf, type RepairResult } from '../../src/core/repair.ts';
import { describeConstraints, DEFAULT_ENZYMES } from '../../src/core/constraints.ts';
import { validateModel, type SpliceModel } from '../../src/core/model.ts';
import type { Domain } from '../../src/core/pairIntron.ts';
import { CalibrationCurve, MAX_USEFUL_SENSITIVITY, SequenceLogo, Track } from './graphics.tsx';

// The JSON import widens tuple types to arrays, so the cast goes through unknown.
// validateModel checks the parts that actually have to hold.
const BUNDLED: SpliceModel[] = [aproModel, aproModelH2].map((json) => {
  const model = json as unknown as SpliceModel;
  validateModel(model);
  return model;
});

export function App() {
  const [models, setModels] = useState<SpliceModel[]>(BUNDLED);
  const [modelId, setModelId] = useState(BUNDLED[0]!.id);
  const [cdsText, setCdsText] = useState('');
  const [upstream, setUpstream] = useState('');
  const [downstream, setDownstream] = useState('');
  const [regionText, setRegionText] = useState('');
  const [domainText, setDomainText] = useState('');
  const [sensitivity, setSensitivity] = useState(80);
  const [selected, setSelected] = useState<string | null>(null);
  const [result, setResult] = useState<RepairResult | null>(null);
  const [running, startRun] = useTransition();
  const [modelError, setModelError] = useState<string | null>(null);

  const model = models.find((m) => m.id === modelId) ?? models[0]!;
  const cds = cdsText.replace(/^>.*$/gm, '').replace(/\s/g, '').toUpperCase();

  const parsed = useMemo(() => ({
    protectedRegions: parseRegions(regionText, 'protect'),
    lockedRegions: parseRegions(regionText, 'lock'),
    domains: parseDomains(domainText),
  }), [regionText, domainText]);

  const input: AnalysisInput = useMemo(() => ({
    cds,
    upstream: upstream.replace(/^>.*$/gm, '').replace(/\s/g, '').toUpperCase(),
    downstream: downstream.replace(/^>.*$/gm, '').replace(/\s/g, '').toUpperCase(),
    protectedRegions: parsed.protectedRegions,
    lockedRegions: parsed.lockedRegions,
    domains: parsed.domains,
  }), [cds, upstream, downstream, parsed]);

  const problems = useMemo(() => (cds.length === 0 ? [] : validateCds(cds)), [cds]);
  const analysis = useMemo(
    () => (cds.length < 30 ? null : analyze(input, model, { sensitivity })),
    [input, model, sensitivity, cds.length],
  );

  const shown = result === null ? analysis : result.after;
  const shownCds = result === null ? cds : result.sequence;
  const editedCodons = result?.edits.map((edit) => edit.codonIndex) ?? [];

  const run = (): void => {
    startRun(() => {
      try {
        setResult(repair(input, model, { sensitivity }));
      } catch (error) {
        setModelError(error instanceof Error ? error.message : String(error));
      }
    });
  };

  return (
    <div className="app">
      <header className="top">
        <h1>Green Algae Cryptic Splice-Site Remover</h1>
        <span className="sub">緑藻核発現用 CDS から潜在スプライス部位を同義置換で除去する</span>
      </header>
      <div className="offline">
        このページは完全にブラウザ内で動作します。配列はどこにも送信されません（外部通信は CSP で遮断）。
        表示されるのは <strong>splice consensus への類似度に基づくリスクスコア</strong>であり、
        実際にスプライシングが起きることの予測ではありません。
      </div>

      <ModelPanel
        models={models} model={model} sensitivity={sensitivity}
        onSelect={setModelId}
        onLoad={(loaded, error) => {
          if (error !== null) { setModelError(error); return; }
          setModelError(null);
          setModels((current) => [...current.filter((m) => m.id !== loaded!.id), loaded!]);
          setModelId(loaded!.id);
        }}
        error={modelError}
      />

      <section className="panel">
        <h2>2. 配列</h2>
        <div className="row">
          <div className="col" style={{ flex: '2 1 420px' }}>
            <label className="field" htmlFor="cds">CDS（FASTA でも生配列でも可）</label>
            <textarea id="cds" rows={7} value={cdsText} spellCheck={false}
                      placeholder="ATGGCT..." onChange={(e) => { setCdsText(e.target.value); setResult(null); }} />
            <div className="chips" style={{ marginTop: 8 }}>
              <span className="chip">{cds.length} nt</span>
              <span className="chip">{Math.floor(cds.length / 3)} codons</span>
              {problems.length === 0 && cds.length > 0 && <span className="chip ok">CDS として妥当</span>}
              {problems.map((problem) => <span key={problem} className="chip warn">{problem}</span>)}
            </div>
          </div>
          <div className="col">
            <label className="field" htmlFor="regions">
              領域指定（1 行 1 件。<code>protect 500-700 rbcS2 intron</code> / <code>lock 1-45</code>）
            </label>
            <textarea id="regions" rows={3} value={regionText} spellCheck={false}
                      onChange={(e) => { setRegionText(e.target.value); setResult(null); }} />
            <label className="field" style={{ marginTop: 10 }} htmlFor="domains">
              ドメイン（残基番号。<code>1-200 ZF array</code>）
            </label>
            <textarea id="domains" rows={3} value={domainText} spellCheck={false}
                      onChange={(e) => { setDomainText(e.target.value); setResult(null); }} />
          </div>
        </div>
        <div className="row" style={{ marginTop: 12 }}>
          <div className="col">
            <label className="field" htmlFor="up">5′ 側コンテキスト（読み取り専用。編集されません）</label>
            <textarea id="up" rows={2} value={upstream} spellCheck={false}
                      onChange={(e) => { setUpstream(e.target.value); setResult(null); }} />
          </div>
          <div className="col">
            <label className="field" htmlFor="down">3′ 側コンテキスト（同上）</label>
            <textarea id="down" rows={2} value={downstream} spellCheck={false}
                      onChange={(e) => { setDownstream(e.target.value); setResult(null); }} />
          </div>
        </div>
        <p className="note">
          コンテキストを入れると、CDS 内の cryptic donor が下流の<em>本物の</em> acceptor と繋がる経路まで探索します。
          編集されるのは CDS だけです。
        </p>
      </section>

      <section className="panel">
        <h2>3. スキャン</h2>
        <div className="row" style={{ alignItems: 'center' }}>
          <div className="col" style={{ maxWidth: 340 }}>
            <label className="field" htmlFor="sens">感度 {sensitivity}%（宿主の本物の部位のうち拾う割合）</label>
            <input id="sens" type="range" min={50} max={MAX_USEFUL_SENSITIVITY} step={1} value={sensitivity}
                   onChange={(e) => { setSensitivity(Number(e.target.value)); setResult(null); }} />
            <div className="small muted" style={{ marginTop: 2 }}>
              上限 {MAX_USEFUL_SENSITIVITY}%。これを超えると新たに拾う部位は宿主の本物の部位の下位数 % に沈み、
              候補数だけが桁で増えます（CAI と repeat を悪化させるだけで得るものがありません）。
            </div>
            {analysis !== null && (
              <div className="small muted" style={{ marginTop: 4 }}>
                donor ≥ {analysis.thresholds.donor.toFixed(4)}（偶然の期待値 {analysis.thresholds.donorFpPerKb}/kb）<br />
                acceptor ≥ {analysis.thresholds.acceptor.toFixed(4)}（{analysis.thresholds.acceptorFpPerKb}/kb）
              </div>
            )}
          </div>
          <div className="col" style={{ flex: '0 0 auto' }}>
            <CalibrationCurve calibration={model.calibration.donor} sensitivity={sensitivity} />
          </div>
          <div className="col" style={{ flex: '0 0 auto' }}>
            <button onClick={run} disabled={analysis === null || running || (analysis?.crypticIntrons.length ?? 0) + (analysis?.hits.length ?? 0) === 0}>
              {running ? '修復中…' : '同義置換で除去する'}
            </button>
            {result !== null && (
              <button className="ghost" style={{ marginLeft: 8 }} onClick={() => setResult(null)}>元に戻す</button>
            )}
          </div>
        </div>

        {shown !== null && (
          <>
            <div className="chips" style={{ margin: '16px 0 4px' }}>
              <span className={`chip ${shown.hits.filter((h) => h.type === 'donor').length === 0 ? 'ok' : 'bad'}`}>
                donor 様 {shown.hits.filter((h) => h.type === 'donor').length}
              </span>
              <span className="chip">acceptor 様 {shown.hits.filter((h) => h.type === 'acceptor').length}</span>
              <span className={`chip ${shown.crypticIntrons.length === 0 ? 'ok' : 'bad'}`}>
                cryptic intron 候補 {shown.crypticIntrons.length}
              </span>
              {result !== null && <span className="chip ok">修復後を表示中</span>}
            </div>
            <Track length={shown.layout.combined.length} cdsStart={shown.layout.cdsStart} cdsEnd={shown.layout.cdsEnd}
                   hits={shown.hits} crypticIntrons={shown.crypticIntrons} domains={parsed.domains}
                   editedCodons={editedCodons} selected={selected} onSelect={setSelected} />
            <IntronTable analysis={shown} selected={selected} onSelect={setSelected} />
            <SiteTable analysis={shown} model={model} selected={selected} onSelect={setSelected} />
          </>
        )}
        {cds.length > 0 && cds.length < 30 && <div className="warnbox">配列が短すぎます（30 nt 以上）。</div>}
      </section>

      {result !== null && <ResultPanel result={result} model={model} original={cds} fixed={shownCds} />}

      <p className="note">
        本ツールは実験的検証を置き換えるものではありません。効果は cryptic site が実際に使われているかに強く依存します。
      </p>
    </div>
  );
}

function ModelPanel(
  { models, model, sensitivity, onSelect, onLoad, error }: {
    models: SpliceModel[]; model: SpliceModel; sensitivity: number;
    onSelect: (id: string) => void;
    onLoad: (model: SpliceModel | null, error: string | null) => void;
    error: string | null;
  },
) {
  const readModel = (file: File): void => {
    file.text().then((text) => {
      try {
        const loaded = JSON.parse(text) as SpliceModel;
        validateModel(loaded);
        onLoad(loaded, null);
      } catch (problem) {
        onLoad(null, problem instanceof Error ? problem.message : String(problem));
      }
    }).catch((problem: unknown) => onLoad(null, String(problem)));
  };

  const ic = (spec: SpliceModel['donor']): number => {
    const total = spec.counts.reduce((sum, row) => {
      const n = row.reduce((a, b) => a + b, 0) || 1;
      return sum + row.reduce((bits, count) => {
        const p = count / n;
        return p > 0 ? bits + p * Math.log2(p / 0.25) : bits;
      }, 0);
    }, 0);
    return Math.round(total * 10) / 10;
  };

  return (
    <section className="panel">
      <h2>1. 宿主モデル</h2>
      <div className="row">
        <div className="col" style={{ maxWidth: 340 }}>
          <label className="field" htmlFor="model">モデル</label>
          <select id="model" value={model.id} onChange={(e) => onSelect(e.target.value)}>
            {models.map((m) => <option key={m.id} value={m.id}>{m.id}</option>)}
          </select>
          <div className="small muted" style={{ marginTop: 8 }}>
            {model.organism}<br />
            intron {model.provenance.nIntrons.toLocaleString()} / CDS {model.provenance.nCds.toLocaleString()}<br />
            donor AUC {model.calibration.donor.auc} · acceptor AUC {model.calibration.acceptor.auc}<br />
            intron 長 p1 {model.intronLength.p1} / median {model.intronLength.median} / p95 {model.intronLength.p95}<br />
            core motifs {model.donor.coreMotifs.join(', ')}
          </div>
          <label className="field" style={{ marginTop: 10 }}>
            モデル JSON を読み込む（<code>build-model</code> の出力）
          </label>
          <input type="file" accept="application/json,.json" className="small"
                 onChange={(e) => { const f = e.target.files?.[0]; if (f) readModel(f); }} />
          {error !== null && <div className="warnbox badbox">{error}</div>}
        </div>
        <div className="col">
          <div className="small muted">donor（{ic(model.donor).toFixed(1)} bits）</div>
          <div className="scroll"><SequenceLogo spec={model.donor} model={model} /></div>
          <div className="small muted" style={{ marginTop: 10 }}>acceptor（{ic(model.acceptor).toFixed(1)} bits）</div>
          <div className="scroll"><SequenceLogo spec={model.acceptor} model={model} height={58} /></div>
        </div>
      </div>
      <p className="note">
        出典: {model.provenance.source}
        {model.branchPoint !== undefined && ' ／ branch point は実イントロンから EM で学習（情報量が乏しいため重みは低く設定）'}
        {' '}／ 現在の感度 {sensitivity}%
      </p>
    </section>
  );
}

function IntronTable(
  { analysis, selected, onSelect }:
  { analysis: NonNullable<ReturnType<typeof analyze>>; selected: string | null; onSelect: (key: string | null) => void },
) {
  if (analysis.crypticIntrons.length === 0) {
    return <div className="note">閾値を超える cryptic intron 候補はありません。</div>;
  }
  return (
    <div className="scroll" style={{ marginTop: 14 }}>
      <table>
        <thead>
          <tr>
            <th>位置 (nt)</th><th className="num">長さ</th><th className="num">スコア</th>
            <th className="num">donor</th><th className="num">acceptor</th><th className="num">BP</th><th className="num">Py</th>
            <th>帰結</th><th className="num">残るタンパク質</th><th>失われるドメイン</th>
          </tr>
        </thead>
        <tbody>
          {analysis.crypticIntrons.slice(0, 30).map((intron) => {
            const key = `intron:${intron.start}-${intron.end}`;
            const c = intron.consequence;
            return (
              <tr key={key} className={selected === key ? 'selected' : ''}
                  onClick={() => onSelect(selected === key ? null : key)}>
                <td className="mono">{intron.start - analysis.layout.cdsStart}..{intron.end - analysis.layout.cdsStart}</td>
                <td className="num">{intron.length}</td>
                <td className="num">{intron.score.toFixed(3)}</td>
                <td className="num">{intron.donor.normalised.toFixed(3)}</td>
                <td className="num">{intron.acceptor.normalised.toFixed(3)}</td>
                <td className="num">{intron.branchPoint?.normalised.toFixed(2) ?? '–'}</td>
                <td className="num">{intron.pyrimidineFraction.toFixed(2)}</td>
                <td>
                  {c.kind === 'in-frame-deletion' && `in-frame 欠失 残基 ${c.lostResidues?.[0]}–${c.lostResidues?.[1]}`}
                  {c.kind === 'frameshift' && `frameshift 残基 ${c.prematureStopAt} で終止`}
                  {(c.kind === 'start-lost' || c.kind === 'outside-cds') && c.kind}
                </td>
                <td className="num">{(c.productFraction * 100).toFixed(0)}%</td>
                <td>{c.affectedDomains.join(', ') || '–'}</td>
              </tr>
            );
          })}
        </tbody>
      </table>
    </div>
  );
}

function SiteTable(
  { analysis, model, selected, onSelect }: {
    analysis: NonNullable<ReturnType<typeof analyze>>; model: SpliceModel;
    selected: string | null; onSelect: (key: string | null) => void;
  },
) {
  if (analysis.hits.length === 0) return null;
  return (
    <details style={{ marginTop: 14 }}>
      <summary className="small muted" style={{ cursor: 'pointer' }}>単独の部位 {analysis.hits.length} 件を表示</summary>
      <div className="scroll" style={{ marginTop: 8 }}>
        <table>
          <thead>
            <tr>
              <th>種別</th><th className="num">nt</th><th className="num">codon</th><th>窓</th>
              <th className="num">正規化スコア</th><th className="num">本物の部位中のパーセンタイル</th>
            </tr>
          </thead>
          <tbody>
            {analysis.hits.map((hit) => {
              const key = `${hit.type}:${hit.boundary}`;
              const offset = hit.boundary - analysis.layout.cdsStart;
              const spec = hit.type === 'donor' ? model.donor : model.acceptor;
              return (
                <tr key={key} className={selected === key ? 'selected' : ''}
                    onClick={() => onSelect(selected === key ? null : key)}>
                  <td>{hit.type}</td>
                  <td className="num">{offset}</td>
                  <td className="num">{offset >= 0 ? Math.floor(offset / 3) + 1 : '–'}</td>
                  <td className="mono">{hit.window.slice(0, spec.coreOffset)}|{hit.window.slice(spec.coreOffset)}</td>
                  <td className="num">{hit.normalised.toFixed(4)}</td>
                  <td className="num">{hit.percentile}</td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>
    </details>
  );
}

function ResultPanel(
  { result, model, original, fixed }:
  { result: RepairResult; model: SpliceModel; original: string; fixed: string },
) {
  const before = describeConstraints(original, { enzymes: DEFAULT_ENZYMES });
  const after = describeConstraints(fixed, { enzymes: DEFAULT_ENZYMES });
  const changed = [...original].filter((base, i) => base !== fixed[i]).length;

  const download = (name: string, text: string, type = 'text/plain'): void => {
    const url = URL.createObjectURL(new Blob([text], { type }));
    const anchor = document.createElement('a');
    anchor.href = url;
    anchor.download = name;
    anchor.click();
    URL.revokeObjectURL(url);
  };
  const fasta = `>optimized | cryptic splice sites removed | ${model.id}\n${(fixed.match(/.{1,60}/g) ?? []).join('\n')}\n`;
  const csv = ['codon,amino_acid,from,to,nt_changed,reason',
    ...result.edits.map((e) => `${e.codonIndex + 1},${e.aminoAcid},${e.from},${e.to},${e.ntChanged},"${e.reason}"`)].join('\n');

  return (
    <section className="panel">
      <h2>4. 結果</h2>
      <div className="metrics">
        <Metric k="変更塩基" v={`${changed} / ${original.length}`} note={`${(100 - (100 * changed) / original.length).toFixed(2)}% 一致`} />
        <Metric k="タンパク質" v="不変" note="出力前に検証済み" ok />
        <Metric k="cryptic intron" v={`${result.before.crypticIntrons.length} → ${result.after.crypticIntrons.length}`} />
        <Metric k="donor 様" v={`${result.before.hits.filter((h) => h.type === 'donor').length} → ${result.after.hits.filter((h) => h.type === 'donor').length}`} />
        <Metric k="CAI" v={`${caiOf(original, model)} → ${caiOf(fixed, model)}`} />
        <Metric k="GC" v={`${(before.gc * 100).toFixed(1)}% → ${(after.gc * 100).toFixed(1)}%`} />
        <Metric k="GC 50nt 窓" v={`${(before.windowedGc.max * 100).toFixed(0)}% → ${(after.windowedGc.max * 100).toFixed(0)}%`} note="最大" />
        <Metric k="最長 homopolymer" v={`${before.longestHomopolymer.length} → ${after.longestHomopolymer.length}`} />
        <Metric k="最長 direct repeat" v={`${before.longestDirectRepeat} → ${after.longestDirectRepeat}`} />
        <Metric k="制限酵素部位" v={`${before.restrictionSites.length} → ${after.restrictionSites.length}`} />
      </div>

      <div className="scroll" style={{ marginTop: 16 }}>
        <table>
          <thead>
            <tr><th className="num">codon</th><th>aa</th><th>変更</th><th className="num">nt</th><th>理由</th></tr>
          </thead>
          <tbody>
            {result.edits.map((edit) => (
              <tr key={`${edit.codonIndex}:${edit.to}`}>
                <td className="num">{edit.codonIndex + 1}</td>
                <td>{edit.aminoAcid}</td>
                <td className="mono">{edit.from} → {edit.to}</td>
                <td className="num">{edit.ntChanged}</td>
                <td className="small muted">{edit.reason}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>

      {result.unfixable.length > 0 && (
        <div className="warnbox">
          <strong>同義置換で除去できなかった部位 {result.unfixable.length} 件</strong>
          <ul style={{ margin: '6px 0 0', paddingLeft: 18 }}>
            {result.unfixable.map((item) => <li key={item.reason} className="small">{item.description}</li>)}
          </ul>
        </div>
      )}

      <details style={{ marginTop: 14 }}>
        <summary className="small muted" style={{ cursor: 'pointer' }}>変更箇所を配列上で見る</summary>
        <div className="seqdiff" style={{ marginTop: 8 }}>{renderDiff(original, fixed)}</div>
      </details>

      <div className="chips" style={{ marginTop: 16 }}>
        <button onClick={() => download('optimized.fa', fasta)}>FASTA を保存</button>
        <button className="ghost" onClick={() => download('edits.csv', csv, 'text/csv')}>編集一覧 CSV</button>
        <button className="ghost" onClick={() => download('run.json', JSON.stringify({
          model: model.id, edits: result.edits, unfixable: result.unfixable, sequence: fixed,
        }, null, 2), 'application/json')}>実行記録 JSON</button>
        <button className="ghost" onClick={() => { void navigator.clipboard?.writeText(fixed); }}>配列をコピー</button>
      </div>
    </section>
  );
}

function Metric({ k, v, note, ok }: { k: string; v: string; note?: string; ok?: boolean }) {
  return (
    <div className="metric">
      <div className="k">{k}</div>
      <div className="v" style={ok === true ? { color: 'var(--accent)' } : undefined}>{v}</div>
      {note !== undefined && <div className="k" style={{ textTransform: 'none', letterSpacing: 0 }}>{note}</div>}
    </div>
  );
}

/** Blocks of 60 with changed bases highlighted; the protein row is unchanged by construction. */
function renderDiff(original: string, fixed: string) {
  const lines = [];
  for (let start = 0; start < fixed.length; start += 60) {
    const chunk = fixed.slice(start, start + 60);
    if (![...chunk].some((base, i) => base !== original[start + i])) continue;
    lines.push(
      <div key={start}>
        <span className="muted">{String(start + 1).padStart(6)} </span>
        {[...chunk].map((base, i) => (
          <span key={i} className={base === original[start + i] ? undefined : 'changed'}>{base}</span>
        ))}
      </div>,
    );
  }
  return lines.length === 0 ? <span className="muted">変更なし</span> : lines;
}

/** `protect 500-700 label` / `lock 1-45`, one per line, in 1-based inclusive CDS coordinates. */
function parseRegions(text: string, keyword: 'protect' | 'lock'): Region[] {
  const regions: Region[] = [];
  for (const line of text.split('\n')) {
    const match = new RegExp(`^\\s*${keyword}\\s+(\\d+)\\s*-\\s*(\\d+)\\s*(.*)$`, 'i').exec(line);
    if (match === null) continue;
    const label = match[3]?.trim();
    regions.push({ start: Number(match[1]) - 1, end: Number(match[2]), ...(label ? { label } : {}) });
  }
  return regions;
}

/** `1-200 ZF array`, one per line, in 1-based inclusive residue coordinates. */
function parseDomains(text: string): Domain[] {
  const domains: Domain[] = [];
  for (const line of text.split('\n')) {
    const match = /^\s*(\d+)\s*-\s*(\d+)\s*(.*)$/.exec(line);
    if (match === null) continue;
    domains.push({ start: Number(match[1]), end: Number(match[2]), name: match[3]?.trim() || `${match[1]}-${match[2]}` });
  }
  return domains;
}
