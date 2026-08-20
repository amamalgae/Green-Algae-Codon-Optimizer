# Green Algae Cryptic Splice-Site Remover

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

**Phase 1a 完了** — modelbuilder と宿主モデルができています。スキャン / 修復（Phase 1b）は未実装。

```
node cli/algae-splice.ts build-model --genome <fasta|dir> --annotation <genbank|gff3|dir> \
  --id <id> --out models/<id>.json
```

| モデル | 内容 |
|---|---|
| `models/apro-utex250a.json` | *A. protothecoides* UTEX 250-A haplotype 1（既定）。canonical intron 39,759、donor AUC 0.991 / acceptor AUC 0.979 |
| `models/apro-utex250a-h2.json` | 同 haplotype 2。独立検証用（PWM の位置別確率が h1 と最大 0.002 差で一致） |

- [DESIGN.md](DESIGN.md) — 設計書（アーキテクチャ / アルゴリズム / UI / フェーズ計画）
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
