# アーキテクチャと編集ガイド

**このリポジトリを初めて読む人（AI 含む）が最初に読むファイル。**
何がどこにあり、何を壊してはいけないか、何かを変えたいときどこを触るかを書く。
「なぜそうしたか」は各所からリンクした先にある。

---

## 1. 読む順序

1. このファイル（全体像・不変条件・変更レシピ）
2. `DESIGN.md`（設計思想と各アルゴリズムの根拠）
3. `docs/data-requirements.md`（宿主モデルのデータ入手性と実測結果）
4. `docs/sensitivity.md`（感度の上限を 90% にした実測根拠）
5. `docs/zfn-hotspots.md`（ZFN 足場に再発するホットスポット）

---

## 2. このツールが何をするか（一文）

**既にコドン最適化された CDS を受け取り、アミノ酸配列を一切変えずに、
宿主のスプライス部位に似た配列だけを同義置換で消す。**

コドン最適化はしない（Twist などの前段の仕事）。スプライシングの予測もしない
（出すのは consensus 類似度に基づくリスクスコア）。

---

## 3. データフロー

```
genome FASTA + annotation (GenBank / GFF3)
        │
        │  src/modelbuilder/          ← 一度だけ実行し、結果を models/*.json に置く
        ▼
   models/<id>.json                   ← 宿主スプライスモデル。以後これだけで動く
        │
        ├──────────────┬──────────────┐
        ▼              ▼              ▼
   scanSplice     pairIntron      constraints
   （部位を探す） （intron に組む）（副作用を測る）
        └──────────────┴──────────────┘
                       │
                       ▼
                    repair                ← 最小の同義置換で消す
                       │
        ┌──────────────┴──────────────┐
        ▼                             ▼
  cli/algae-splice.ts             web/src/App.tsx
```

**`src/core/` がツール本体。** CLI と web UI はどちらもその薄いラッパでしかない。
だから両者は必ず同じ結果を出す（`docs/architecture.md` §6 の等価性チェック参照）。

---

## 4. モジュール一覧

### `src/core/` — 純粋関数のみ。DOM 非依存、Node からもブラウザからも動く

| ファイル | 責務 |
|---|---|
| `sequence.ts` | 塩基・コドンの基本操作。相補鎖、遺伝暗号表、同義コドン集合、翻訳、GC、組成 |
| `pwm.ts` | PWM の log-odds スコア。raw(bits) / normalised(0-1) / 情報量 / consensus / 分位点 |
| `model.ts` | `SpliceModel` 型と構造検証。JSON Schema で表せない整合性（窓幅と行列長の一致など）を見る |
| `codonUsage.ts` | コドン使用表、relative adaptiveness、CAI |
| `scanSplice.ts` | 配列を走査して donor / acceptor 候補を出す。閾値は較正曲線から解決 |
| `pairIntron.ts` | donor × acceptor を cryptic intron に組み、**スプライスされた場合の帰結**を計算 |
| `constraints.ts` | GC・窓 GC・homopolymer・repeat・制限酵素部位・禁止モチーフ |
| `repair.ts` | 最小編集の修復エンジン。ここが一番複雑 |
| `analyze.ts` | 上記を束ねる薄い層。CLI と UI はここを呼ぶ |

### `src/modelbuilder/` — ゲノム + アノテーション → モデル JSON

| ファイル | 責務 |
|---|---|
| `fasta.ts` | FASTA 読み取り |
| `location.ts` | GenBank の location 式（`complement(join(...))`、`<`/`>` 部分、他レコード参照）の解析 |
| `genbank.ts` | GenBank feature table 読み取り。**CON division（配列を持たないレコード）に対応** |
| `gff3.ts` | GFF3 読み取り（exon を Parent でまとめる） |
| `annotation.ts` | 共通の `Transcript` 型、イントロン抽出、**strand を考慮した窓切り出し** |
| `branchPoint.ts` | branch point モチーフを EM で de novo 学習 |
| `buildModel.ts` | 全部を束ねてモデル JSON を作る。較正（AUC・閾値曲線）もここ |

### その他

| 場所 | 内容 |
|---|---|
| `cli/algae-splice.ts` | `build-model` / `scan` / `fix` の 3 コマンド |
| `web/src/App.tsx` | UI 全体。状態はここに集約、ロジックは持たない |
| `web/src/graphics.tsx` | sequence logo / 較正曲線 / 構造トラックの SVG |
| `schema/splice-model.schema.json` | モデル JSON の JSON Schema |
| `models/*.json` | 生成済み宿主モデル（+ `.report.json` は構築時の統計） |
| `dist/index.html` | ビルド成果物。**これが配布物**なのでコミットしている |

---

## 5. 壊してはいけない不変条件

各項目に、それを守っているテストを併記する。**変更後は必ず `npx vitest run` が green であること。**

| # | 不変条件 | 守っているテスト |
|---|---|---|
| 1 | **修復はアミノ酸配列を絶対に変えない。** `repair()` は返す直前に翻訳を比較し、違えば例外を投げる | `repair.test.ts` "never changes the protein" |
| 2 | 修復は**冪等**。2 回目の実行で編集ゼロ | `repair.test.ts` "is idempotent" |
| 3 | 修復は**決定的**。同じ入力・同じパラメータで必ず同じ出力（乱数を使わない。タイブレークは コスト → コドン位置昇順 → コドン辞書順） | `repair.test.ts` "is deterministic" |
| 4 | 修復は**新しい部位を作らない**。編集窓の周辺を再スキャンして閾値超えがないことを確認してから受理する | `repair.test.ts` "does not increase the number of sites" |
| 5 | **最小編集**。1 コドンで済むなら 2 コドンは使わない（k=1,2,3 の順に探索し、最初に成功した k で確定） | `repair.test.ts` "edits as few nucleotides as it can" |
| 6 | `protect` / `lock` 領域は**絶対に編集しない**。`protect` はスキャンもしない | `repair.test.ts` "leaves locked regions untouched" / "does not scan or edit a protected region" |
| 7 | 消せない部位は**黙って捨てず UNFIXABLE として報告**する | `repair.test.ts` "reports a site it cannot fix" |
| 8 | 同じ遺伝子が + 鎖にあっても − 鎖にあっても、切り出す窓は**同一**になる | `annotation.test.ts` "gives identical windows for a gene annotated on either strand" |
| 9 | CLI と web UI は**同じ結果**を出す（同じ `src/core` を呼ぶため）| §6 の等価性チェック |

---

## 6. 検証の再現方法

```bash
npm ci
npx tsc --noEmit        # 型
npx vitest run          # テスト 87 件
npm run build           # dist/index.html を再生成
```

CI（`.github/workflows/pages.yml`）が push ごとに上記を回し、
デフォルトブランチからのみ GitHub Pages に公開する。

**UI と CLI の等価性チェック**（Playwright が要る。CI には入れていない）:

```bash
npm run build
npm install --no-save playwright
node scripts/verify-ui-equivalence.mjs data/seq/ZFN01.fa
```

ページに配列を貼って修復を実行し、「実行記録 JSON」の配列と CLI の出力をバイト単位で比較する。
ページ側の既定（モデル・感度）が CLI に渡した値と一致していることも確認するので、
既定値がずれた場合も検出できる。

**宿主モデルの再構築**は `scripts/build-models.sh`。
元データの入手先（NCBI BioProject PRJNA1195245、アクセッション番号）はスクリプト冒頭に書いてある。

---

## 7. 座標規約（最も間違えやすいところ）

すべて **intron 相対**。負のオフセットはエキソン側。

```
        exon                      intron                      exon
... N N N [E-3 E-2 E-1] | [I0 I1 I2 ...        ... I-2 I-1] | [E0 E1 E2] ...
           ^^^^^^^^^^^^^^^^^^^^^^^                ^^^^^^^^^^^^^^^^^^^^^^^
           donor 窓 [-3, +6) 9 nt                 acceptor 窓 [-20, +3) 23 nt
           coreOffset 3 が intron 1 塩基目        coreOffset 18 が末尾 AG の先頭
```

- `SiteHit.boundary` は **donor なら intron の 1 塩基目、acceptor なら intron の最終塩基**の index。
  cryptic intron はこの 2 つから組む。
- アノテーション由来の座標（GenBank / GFF3）は **1-based inclusive**。
  `Transcript.exons` は strand に関係なく genomic 昇順。
- UI と CLI がユーザーから受け取る領域指定は **1-based inclusive**、
  内部の `Region` は **0-based half-open**。変換は入力層（`cli/algae-splice.ts` の `parseRegion`、
  `web/src/App.tsx` の `parseRegions`）でのみ行う。

---

## 8. 意図的な非対称（バグに見えるが仕様）

| 見た目 | 実際 | 根拠 |
|---|---|---|
| 検出は union なのに、修復のコドン選択は A.pro 優先 | **意図的**。検出は安全側（どちらかの宿主で危険なら flag）、選択は宿主優先 | `DESIGN.md` §2.3(d) |
| UI の感度は 90% 上限、CLI は警告のみ | **意図的**。UI は誘導する面、CLI は上級者の逃げ道 | `docs/sensitivity.md` |
| 修復は donor 側を先に試す | donor 窓は 9 nt（最大 4 コドン）、acceptor 窓は 23 nt（最大 9 コドン）。donor の方が安い | `repair.ts` の `selectTargets` |
| branch point の重みが 0.10 と低い | 学習できた情報量が 3.11 bits しかない。ランキングには使えるが主役にはできない | `docs/data-requirements.md` §7 |
| `coreMotifs` に `GC` が入っている | A.pro のイントロンの 4.23% が GC-AG。GT だけだと donor の 4% を最初から見落とす | `docs/data-requirements.md` §7 |
| `intronLength.min` が 40 と小さい | 実測値。ペアリングの実効下限は `p1`（82）で、`lengthPrior` が min..p1 を 0.2 に減衰させる | `pairIntron.ts` の `lengthPrior` |

---

## 9. 変更レシピ

### 別の宿主に対応させたい
1. genome FASTA と exon を含む GFF3（または GenBank）を用意する
2. `node cli/algae-splice.ts build-model --genome <dir> --annotation <dir> --id <id> --out models/<id>.json`
3. web に同梱するなら `web/src/App.tsx` の `BUNDLED` に import を足す
4. コードの変更は不要。**宿主固有の値をコードに書かないこと**（すべてモデル JSON に入る）

### 検出の閾値の決め方を変えたい
`src/modelbuilder/buildModel.ts` の `calibrate()`。
true 分布は実イントロン、decoy 分布は**成熟 CDS 中の core motif を持つ窓**。
decoy に CDS を使うのは、スキャン対象が合成 CDS＝スプライス済み配列だから
（イントロンを含まないので、そこにある GT 窓は定義上すべて非 donor）。

### 修復のコスト設計を変えたい
`src/core/repair.ts` の `DEFAULT_COST_WEIGHTS` と `costOf()`。
**受理条件（`breaksSite` / `introducesSite` / rare codon 下限 / protect・lock）とコストは別物。**
受理条件はハード制約なので緩めてはいけない。コストは同じ大きさの編集の中での順位付けにすぎない。

### ペアリングのスコア設計を変えたい
`src/core/pairIntron.ts` の `DEFAULT_PAIR_WEIGHTS` と `findCrypticIntrons()`。

### UI に何か足したい
`web/src/App.tsx`。**ロジックを UI に書かないこと。**
必要なら `src/core/` に足して、UI からはそれを呼ぶ。そうしないと CLI と結果がずれる（不変条件 9）。

### モデル JSON にフィールドを足したい
`src/core/model.ts` の型、`schema/splice-model.schema.json`、`buildModel.ts` の生成、の 3 箇所。
`schemaVersion` を上げるかどうかは、既存モデルが読めなくなるかで判断する。

---

## 10. 設計済みだが未実装

`DESIGN.md` に仕様はあるが、コードはない。

- **緑藻共通モデル**（種別 PWM の確率行列の重み付き平均、既定 apro 0.60 / crein 0.25 / その他 0.15）
  — 仕様は `DESIGN.md` §2.3(b)。C. reinhardtii のモデルがまだない
- **ブラウザ内 modelbuilder**（genome + GFF3 をドラッグ&ドロップ）— CLI の `build-model` で代替可能
- **ViennaRNA WASM による 5′ ΔG チェック** — 現状は開始コドンから 45 nt の編集コストを上げて避けているだけ
- **全体 DP による再最適化モード** — 最小編集モードで足りているため優先度は低い
