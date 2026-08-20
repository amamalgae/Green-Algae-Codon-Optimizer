# Green Algae Cryptic Splice-Site Remover

[![Build and publish](https://github.com/amamalgae/Green-Algae-Codon-Optimizer/actions/workflows/pages.yml/badge.svg)](https://github.com/amamalgae/Green-Algae-Codon-Optimizer/actions/workflows/pages.yml)

緑藻（*Chlamydomonas reinhardtii* / *Auxenochlorella protothecoides* など）の**核発現**を
目的とした CDS から、**アミノ酸配列を一切変えずに** cryptic splice site
（潜在的な splice donor / acceptor / branch point）を除去するための、
**完全ローカル動作**の web ツール。

Twist などのコドン最適化器の **後段** に置くことを想定している。
現行の Twist Codon Optimizer が公開情報として明示している最適化対象は
codon usage / mRNA stability / mRNA secondary structure / ribosome processivity であり、
cryptic splicing の回避は列挙されていない。一方 *C. reinhardtii* では、
同一アミノ酸配列の CDS から splice-site 様配列を synonymous substitution で除去すると
発現が明確に向上することが報告されている（Weiner et al., *Plant J.* 2018,
doi:10.1111/tpj.13836）。

## 状態

**Phase 2 完了** — web UI と CLI の両方が動きます。

## web ツール

**https://amamalgae.github.io/Green-Algae-Codon-Optimizer/**

ページを開くだけで使えます。インストール不要、単一ファイル。
**配列の処理はすべてブラウザ内で完結し、サーバには一切送信されません**
（外部通信は CSP `default-src 'none'` で構造的に遮断）。
ページを保存すればそのままオフラインでも動きます（`dist/index.html` 単体で完結）。

宿主モデルは *A. protothecoides* UTEX 250-A の 2 haplotype を同梱済み。
`build-model` で作った独自モデル JSON も読み込めます。

画面は 4 段:

1. **宿主モデル** — sequence logo、AUC、イントロン長分布、出典
2. **配列** — CDS、5′/3′ コンテキスト、`protect` / `lock` 領域、ドメイン注釈
3. **スキャン** — 感度スライダ（較正曲線つき）、構造マップ、cryptic intron 表、単独部位表
4. **結果** — before/after 指標、編集一覧、変更箇所の配列表示、FASTA / CSV / JSON 出力

再ビルドは `npm install && npm run build`。

## CLI

```
# 宿主モデルを作る（一度だけ）
node cli/algae-splice.ts build-model --genome <fasta|dir> --annotation <genbank|gff3|dir> \
  --id <id> --out models/<id>.json

# CDS を走査する
node cli/algae-splice.ts scan --model models/apro-utex250a.json --in cds.fa \
  --sensitivity 80 --domain "1-200:ZF array" --domain "201-400:FokI"

# 同義置換で cryptic splice site を除去する
node cli/algae-splice.ts fix --model models/apro-utex250a.json --in cds.fa --out cds.fixed.fa \
  --protect 500-700 --lock 1-45 --report report.json
```

`--protect` は挿入した本物の intron などスキャンも編集もしない領域、`--lock` は
スキャンはするが編集しない領域。`--upstream` / `--downstream` にベクター配列を渡すと、
CDS 内の cryptic donor が下流の本物の acceptor と繋がる経路も探索します（編集は CDS 内のみ）。

| モデル | 内容 |
|---|---|
| `models/apro-utex250a.json` | *A. protothecoides* UTEX 250-A haplotype 1（既定）。canonical intron 39,759、donor AUC 0.991 / acceptor AUC 0.979 |
| `models/apro-utex250a-h2.json` | 同 haplotype 2。独立検証用（PWM の位置別確率が h1 と最大 0.002 差で一致） |

- **[docs/architecture.md](docs/architecture.md) — 最初に読むファイル。モジュール地図・不変条件・変更レシピ**
- [DESIGN.md](DESIGN.md) — 設計書（アーキテクチャ / アルゴリズム / UI / フェーズ計画）
- [docs/sensitivity.md](docs/sensitivity.md) — 感度の上限を 90% にした実測根拠
- [docs/data-requirements.md](docs/data-requirements.md) — 必要データの入手性調査と確定方針
- [docs/zfn-hotspots.md](docs/zfn-hotspots.md) — ZFN 足場に再発するホットスポット（回帰テスト素材）
- [schema/splice-model.schema.json](schema/splice-model.schema.json) — 宿主スプライスモデルの JSON Schema

対応宿主は *C. reinhardtii* と *A. protothecoides* の**両方**。既定は両者の union で検出し、
判断が割れた場合は *A. protothecoides* を優先する（DESIGN.md §2.3）。

## 設計の要点

- **ブラウザ内で完結**。配列は一切ネットワークに出ない（単一 HTML として配布・オフライン実行可能）
- **宿主固有 PWM**。`GT`/`AG` の単純禁止ではなく、宿主の annotated intron から作った
  donor / acceptor / branch point の PWM でスコアリングする。
  宿主ゲノム（FASTA + GFF3）からモデルを **その場で構築**できる
- **donor–acceptor ペアリング**で「実際に spliced out されうる cryptic intron」を推定し、
  in-frame deletion か frameshift かまで帰結を出す
- **最小編集の synonymous 修復**。Twist が最適化した 5′ 構造などを壊さないよう、
  変更コドン数を最小化し、CAI / GC / repeat / homopolymer / 制限酵素部位への副作用を評価する
- **全スコアを可視化**。ブラックボックスにしないことが研究用途での価値

## 注意

本ツールが出すのは *splice consensus への類似度に基づくリスクスコア*であり、
実際にスプライシングが起きることの予測ではありません。実験的検証を置き換えるものではありません。
