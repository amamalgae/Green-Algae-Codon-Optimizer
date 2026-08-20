# Green Algae Cryptic Splice-Site Remover — 設計書 (v0.1 / draft)

Twist などのコドン最適化を通した **後段** に置く、緑藻核発現用 CDS の
**cryptic splice site（潜在スプライス部位）除去ツール**の設計。

- 入力: 既にコドン最適化済みの CDS（+ 任意でベクター側の隣接配列）
- 出力: **アミノ酸配列を一切変えずに** cryptic splice signal を弱めた CDS ＋ 全評価の可視化レポート
- 実行形態: **完全ローカル（配列がネットワークに出ない）web ツール**

---

## 0. 前提と立ち位置

### 0.1 なぜ後段に置くか

Twist の現行 Codon Optimizer が公開情報として明示している最適化対象は
codon usage / mRNA stability / mRNA secondary structure / ribosome processivity であり、
**splice donor / acceptor / branch point / cryptic splicing は列挙されていない**。
一方、*Chlamydomonas reinhardtii* では CDS 内部の splice-site 様配列を synonymous
substitution で除去した construct が、同一アミノ酸配列・同一コドン方針の対照より
明確に高発現したことが報告されている (Weiner et al., Plant J. 2018,
doi:10.1111/tpj.13836)。intron-rich な緑藻核ゲノムでは、コドン頻度最適化の副作用として
CDS 内部に偶発的な splice signal が生じうる。

したがって本ツールは「コドン最適化器の置き換え」ではなく、
**Twist 出力を受け取り、最小限の synonymous 編集で splice リスクだけを下げる後処理器**とする。

### 0.2 スコープ

**やること**
- 宿主固有 PWM に基づく donor / acceptor / branch point / polypyrimidine tract のスキャン
- donor–acceptor ペアリングによる「実際に spliced out されうる cryptic intron」の推定
- スプライスされた場合の帰結予測（in-frame deletion / frameshift → 途中終止）
- **最小編集**での synonymous 修復（アミノ酸配列不変を機械的に保証）
- 副作用チェック（CAI / GC / repeat / homopolymer / 制限酵素部位 / 禁止モチーフ）
- 宿主ゲノム annotation から PWM モデルを **その場で構築**する機能

**やらないこと（非目標）**
- フルスクラッチのコドン最適化（Twist/他ツールの役割）
- スプライシングの実測予測（本ツールが出すのは *consensus 類似度に基づくリスクスコア*であり、
  「この部位がスプライスされる」という予測ではない。UI 上でもこの区別を明記する）
- クラウド送信・アカウント・DB。**すべてローカル**

### 0.3 設計の指針

1. **アミノ酸配列不変はハード制約**（出力前に translate 比較で assert、失敗したら export を禁止）
2. **最小編集**（Twist が最適化した mRNA 構造や 5′ 領域を壊さない）
3. **すべてのスコアをユーザーに見せる**（ブラックボックスにしない＝研究用途での本ツールの存在意義）
4. **宿主モデルは差し替え可能なデータ**（コードにハードコードしない。JSON で持つ）
5. **再現性**（パラメータ + モデル ID + バージョンを含む run JSON をエクスポート）

---

## 1. アーキテクチャ

### 1.1 実行形態の決定

**採用: 100% クライアントサイド（ブラウザ内実行）の静的 web アプリ**

| 案 | 長所 | 短所 | 判断 |
|---|---|---|---|
| A. ブラウザ完結（採用） | サーバ不要、配列が絶対に外に出ない、`file://` でも動く、共有が容易 | 重い計算（ゲノム解析）は Worker 必須 | ◎ ZFN 配列など機密性のある配列を扱う前提に最も適合 |
| B. ローカル Python + web UI | 既存 bio ライブラリ資産、ViennaRNA 等が使いやすい | Python 環境構築が必要、実質「ローカルサーバ」= 事故時の露出面 | 将来 CLI として一部提供 |
| C. デスクトップアプリ | ファイル I/O 自由 | 配布・署名コスト | 不採用 |

- ビルド: **Vite + TypeScript + React**、`vite-plugin-singlefile` で
  **単一 HTML ファイル**にバンドル（依存なしで配布・オフライン実行可能）
- ネットワーク: `Content-Security-Policy: default-src 'none'` 相当を meta で付与し、
  外部通信が構造的に起きないことを保証。UI に「オフライン動作／送信なし」を明示
- 重い処理（ゲノム GFF3 解析、全長スキャン、修復探索）は **Web Worker**

### 1.2 レイヤ構成

```
src/core/     … 純粋関数のみ。DOM 非依存。Node からも呼べる（= CLI / テスト共用）
src/workers/  … core をラップして Worker 化
src/ui/       … React。core の結果を描画するだけ（ロジックを持たない）
src/models/   … 同梱する宿主モデル JSON
cli/          … Node CLI（バッチ処理・CI 用）
```

**core がツールの本体**。UI と CLI は薄いラッパにする。これにより
「web で確認 → CLI でバッチ」という研究ワークフローが同一ロジックで回る。

### 1.3 ディレクトリ

```
.
├── DESIGN.md
├── README.md
├── schema/splice-model.schema.json      # 宿主モデル JSON Schema
├── src/
│   ├── core/
│   │   ├── sequence.ts        # FASTA/検証/翻訳/コドン表/synonymous 集合
│   │   ├── codonUsage.ts      # relative adaptiveness, CAI, 表の構築
│   │   ├── pwm.ts             # PWM 構築・log-odds スコア・正規化・分位点
│   │   ├── model.ts           # モデル JSON の読み込み/検証/バージョニング
│   │   ├── scanSplice.ts      # donor/acceptor/BP/PPT スキャン
│   │   ├── pairIntron.ts      # donor–acceptor ペアリング + 帰結予測
│   │   ├── constraints.ts     # GC / repeat / homopolymer / 制限酵素 / 禁止モチーフ
│   │   ├── repair.ts          # 最小編集修復エンジン
│   │   ├── optimizeDP.ts      # (Phase 3) 局所項の厳密 DP 再最適化
│   │   └── report.ts          # run JSON / CSV / HTML レポート生成
│   ├── modelbuilder/          # genome FASTA + GFF3 → モデル JSON
│   ├── workers/ , ui/ , models/
├── cli/
└── test/
```

---

## 2. 宿主スプライスモデル（データ設計）

ツールの精度は**ほぼこのモデルの質で決まる**。したがってモデルは
コードから完全に分離した JSON とし、(a) 同梱モデル、(b) ユーザーが宿主ゲノムから
自分で構築したモデル、のどちらでも動くようにする。

### 2.1 座標規約（重要）

すべて **intron 相対**で定義する。

```
        exon                      intron                      exon
... N N N N N N [E-3 E-2 E-1] | [I0 I1 I2 ...            ... I-2 I-1] | [E0 E1 E2] ...
                 ^^^^^^^^^^^^^^^^^^^^^^^^                    ^^^^^^^^^^^^^^^^^^^^
                 donor window (既定 9 nt)                    acceptor window (既定 23 nt)
                 exon 末尾 3 + intron 先頭 6                  intron 末尾 20 + exon 先頭 3
                 intron 側先頭 2 塩基が GT (canonical)        intron 側末尾 2 塩基が AG
```

- donor window: `[-3, +6)`、`coreOffset = 3`（この位置が intron 1 塩基目）
- acceptor window: `[-20, +3)`、`coreOffset = 18`（intron 末尾 AG の先頭）
- branch point: 7 nt 窓を intron 3′ 末端から `[-40, -18]` の範囲で最大スコア探索
- polypyrimidine tract: intron `[-25, -5]` の pyrimidine (C/T) 比率

*C. reinhardtii* の donor consensus は概ね `MAG | GTGAGT` 系であり、
ユーザーが見つけた `GTGAG` はまさにこの core にあたる。ただし
**`GT` の単純禁止では不足**（頻度が高すぎて偽陽性だらけになる／逆に文脈依存の強い部位を逃す）ため、
必ず PWM スコアで扱う。

### 2.2 モデル JSON（schema/splice-model.schema.json）

```jsonc
{
  "schemaVersion": 1,
  "id": "creinhardtii-v1",
  "organism": "Chlamydomonas reinhardtii",
  "provenance": {
    "source": "JGI Chlamydomonas v5.6 annotation",
    "nIntrons": 123456,
    "builtAt": "2026-08-20",
    "builtBy": "modelbuilder v0.1",
    "note": "自由記述。必ず出典を残す"
  },
  "background": { "A": 0.21, "C": 0.29, "G": 0.29, "T": 0.21 },

  "donor": {
    "window": [-3, 6],
    "coreOffset": 3,
    "coreMotifs": ["GT", "GC"],          // A.pro 実測で GC-AG が 4.26%。既定で両方入れる
    "counts": [[..4 values..], ...],     // window 長 × {A,C,G,T} のカウント行列
    "pseudocount": 0.25
  },
  "acceptor": { "window": [-20, 3], "coreOffset": 18, "coreMotifs": ["AG"], "counts": [...] },
  "branchPoint": { "length": 7, "searchWindow": [-40, -18], "branchAOffset": 4, "counts": [...] },
  "polyPyrimidine": { "window": [-25, -5], "minPyrimidineFraction": 0.6 },

  "intronLength": { "min": 36, "p1": 82, "p5": 94, "median": 168, "p95": 295, "p99": 368, "max": 5043 },

  "calibration": {
    "donor":    { "trueQuantiles": {"p1":0.51,"p5":0.58,"p50":0.74,"p95":0.90},
                  "decoyQuantiles":{"p50":0.28,"p95":0.44,"p99":0.51},
                  "recommendedThreshold": 0.58, "fpPerKb": 0.9 },
    "acceptor": { ... }, "branchPoint": { ... }
  },

  "codonUsage": { "TTT": 12.3, "TTC": 31.0, ... },   // per-1000 または count
  "polyASignals": ["TGTAA"],                          // 宿主既知シグナル（任意）
  "extraForbiddenMotifs": []
}
```

※ 上記の数値はフォーマット説明用のプレースホルダであり、実測値は modelbuilder で生成する。

### 2.3 緑藻共通モデル（multi-species）と *A. protothecoides* 優先ルール

ツールは **C. reinhardtii と A. protothecoides のどちらにも使えること**を要件とする。
そのため単一種モデルではなく、**種別モデル + 緑藻共通モデル + スキャン方針**の 3 層で構成する。

#### (a) 種別モデル

modelbuilder が種ごとに生成する。同梱候補:

| id | 種 | 位置づけ |
|---|---|---|
| `apro-utex250a` | *A. protothecoides* UTEX 250-A (A haplotype) | **本命**。IsoSeq ベースの高品質アノテーション |
| `apro-0710` | *A. protothecoides* 0710 / UTEX 25 | 代替 |
| `crein-v5` | *C. reinhardtii* v5.6 | 第 2 成分。実験的裏付けが最も厚い |
| `csoro`, `cvar`, `vcar` | *C. sorokiniana*, *C. variabilis*, *V. carteri* | 共通モデルの補強（任意） |

*A. protothecoides* UTEX 250-A は約 7,500 遺伝子 × 平均 5.1 introns/gene = **約 38,000 intron** が
見込め、PWM 構築の下限（300 intron）を大きく上回る。宿主固有 PWM は問題なく作れる。
（根拠と出典は `docs/data-requirements.md`）

#### (b) 緑藻共通モデル `green-algae-common`

種別モデルの **確率行列の重み付き平均**として合成する（カウントの単純プールは不可 —
intron 数の多い種が支配してしまい、A.pro 寄せにならない）。

```
p_common(i,b) = Σ_h w_h · p_h(i,b)          Σ w_h = 1
q_common(b)   = Σ_h w_h · q_h(b)
既定の重み: apro 0.60, crein 0.25, その他緑藻 0.15   （UI で変更可）
```

合成モデルは **元の種別行列も内部に保持**し、共通スコアと種別スコアを常に併記できるようにする。
`intronLength` と `calibration` は平均化せず、**種別のものをそのまま保持**する
（長さ分布は種差が大きく、A.pro 179 bp vs 近縁種 206/272 bp。平均化すると意味を失う）。

#### (c) スキャン方針（host モード）

| モード | 挙動 |
|---|---|
| `apro` | A.pro モデルのみ |
| `crein` | C. reinhardtii モデルのみ |
| `green-algae`（**既定**） | **union**: 各モデルの「閾値超過量」の最大値をリスクとする |

union の定義（モデル間でスコアスケールが違うので、生スコアの max では比較にならない）:

```
risk_h = S_norm,h − threshold_h        （threshold_h は各モデル自身のキャリブレーション由来）
risk    = max_h risk_h
```

つまり **どちらかの宿主で危険なら flag する**（安全側）。表には必ず種別スコアを並べ、
「どの宿主由来のヒットか」がユーザーに見えるようにする。

#### (d) コンフリクト解決 = *A. protothecoides* 優先

種間で判断が割れた場合のルールを明示的に固定する:

| 場面 | ルール |
|---|---|
| **検出**（flag するか） | union（安全側）。ただし `--conflict=apro` 指定時は A.pro モデルの判定を採用 |
| **修復コドンの選択** | **A.pro 優先**。CAI 参照は A.pro 0.7 / C.rein 0.3 の加重 |
| **rare codon の下限** | **どちらの宿主でも下限以上**であることを要求（union、安全側） |
| **同点時の順位** | A.pro のコドン使用頻度が高い方を選ぶ |
| **intron 長事前分布** | 有効化した種別モデルのうち **A.pro のものを既定**で使用 |

この「検出は union / 選択は A.pro 優先」という非対称が意図的な設計である点を、
UI とレポートの両方に明記する。

#### (e) 緑藻の splicing 統計から来る設計上の含意

*A. protothecoides* UTEX 250-A では、タンパク質配列を変える alternative isoform のうち
retained intron 31%、alternative 5′/3′ splice site 18%、**exon skipping <1%** である。

- exon skipping がほぼ無い＋ intron が短い（平均 179 bp）＝ **intron definition** が支配的。
  本設計の donor–acceptor ペアリング（イントロン単位で候補を組む）は機構的に正しい。
- alternative 5′/3′ splice site が 18% ある = 潜在部位が実際に使われる素地がある。
- 一方 retained intron が最多 = **弱い cryptic intron はそもそも spliced されない**ことが多い。
  閾値を下げて弱い部位まで潰すのは費用対効果が悪い、という判断を裏付ける。

### 2.4 modelbuilder（宿主モデル構築）

入力: genome FASTA + GFF3（または intron BED/TSV）
処理（Web Worker、ストリーミングパース）:

1. GFF3 から mRNA ごとの exon を集め、隣接 exon 間ギャップ = intron を抽出（strand 考慮）
2. canonical フィルタ（既定: `GT..AG` のみを学習に使用、`GC..AG` は集計のみ）
3. 長さ分布、donor/acceptor/BP 窓の配列を切り出し
4. background 組成は **CDS 由来**（イントロンではなく、スキャン対象と同じ分布）で推定
5. counts 行列 + pseudocount → PWM
6. **キャリブレーション**: 
   - true 分布 = 実 intron の donor/acceptor スコア
   - decoy 分布 = 宿主 CDS からランダムに取った同長窓（core motif を持つものだけを decoy にする＝
     「GT を含むが実際は donor でない窓」との識別能を測るのが正しい）
   - 推奨閾値 = true 分布の p5（感度 95%）。その時の decoy 由来 false positive/kb を併記
7. **branch point は EM で学習**する。アノテーションに BP 位置は無く、緑藻の BP consensus も
   確立していないため、実 intron の 3′ 末端 −40..−18 窓を入力として degenerate motif を
   期待値最大化（mini-MEME 相当）で推定する。得られた motif の information content が低い場合は
   「BP 項は情報量が乏しい」と UI に表示し、既定重みを下げる
   （donor + acceptor + polypyrimidine を主軸にする）
8. codon usage 表も同じ annotation の CDS から生成
9. JSON をダウンロード保存（以後オフラインで再利用）

---

## 3. スキャン アルゴリズム

### 3.1 スコア定義

PWM の位置 *i*・塩基 *b* の頻度 `p(i,b)`（pseudocount 込み）、背景 `q(b)` に対し

```
S_raw(x) = Σ_i log2( p(i, x_i) / q(x_i) )                     [bits]
S_norm(x) = (S_raw(x) - S_min) / (S_max - S_min)  ∈ [0, 1]
```

`S_min/S_max` は当該 PWM で理論上取りうる最小/最大。
UI では **raw(bits)・normalized・true 分布内のパーセンタイル**の 3 つを併記する
（「PSSM > 0.42」のような文献値と突き合わせられるようにするため normalized を主表示にする）。

- スプライシングは pre-mRNA の **sense 鎖のみ**で起きるため、splice スキャンは sense 鎖限定。
  （制限酵素部位など他のモチーフは両鎖でチェックする — ここを混同しないこと）
- core motif ゲート: 既定では donor は `GT`、acceptor は `AG` を持つ窓のみを候補とする
  （`GC-AG` minor site は option）。これで偽陽性を桁で減らせる

### 3.2 単独部位スキャン

CDS 全長を 1 nt ずつ走査し、core motif を持つ窓について donor/acceptor スコアを算出。
`S_norm >= threshold` を **候補部位**として記録。

### 3.3 donor–acceptor ペアリング（本ツールの中核）

単独ヒットは数が多く、そのまま全部潰すと編集が過大になる。実際にリスクが高いのは
**spliced out されうる組み合わせ**なので、以下で intron 候補を構成する:

donor `d`（intron 開始 = d）と acceptor `a`（intron 終了 = a）について

- 長さ `L = a - d + 1` が `intronLength.p1 <= L <= intronLength.p95`（既定。範囲は調整可）
- `a` の上流 `[-40,-18]` に branch point スコアが閾値以上のものが存在
- polypyrimidine tract の pyrimidine 比率が閾値以上

を満たすものを **cryptic intron candidate** とし、複合スコアを

```
S_intron = w_d·S_donor + w_a·S_acceptor + w_b·S_BP + w_p·S_PPT + w_l·logPrior(L)
```

で与える（重みは UI 露出、既定は等重み + 長さ事前分布）。

**さらに重要な 2 ケースを取りこぼさない設計にする:**

1. **CDS 内 donor × ベクター側の実 acceptor**  
   CDS 内の cryptic donor が、下流ターミネータ/3′ 領域や意図的に入れた intron の
   *本物の* acceptor と繋がる可能性がある。そこで UI で
   **5′ 側・3′ 側の隣接配列（プロモータ/5′UTR/intron/3′UTR/terminator）を
   「read-only コンテキスト」として貼れる**ようにし、ペアリング探索はコンテキストを含めて行うが、
   **編集は CDS 内だけ**に限定する。
2. **意図的に挿入した intron の保護**  
   緑藻では *rbcS2* intron 1 などを IME 目的で入れる設計が一般的。これらは
   「壊してはいけない本物の splice site」なので、領域を **protected intron** として指定でき、
   その内部はスキャン対象外・編集対象外にする。（この保護がないと、ツールが
   意図した intron を潰しにいく＝致命的な誤動作になる）

### 3.4 帰結予測

各 cryptic intron candidate について:

- `L % 3 == 0` → **in-frame deletion**: 失われる残基範囲 `[d/3, a/3]` を提示。
  ユーザーが domain annotation（例: ZFN の zinc-finger array / linker / FokI）を
  区間として登録していれば、**どのドメインが欠損するか**を表示
- `L % 3 != 0` → **frameshift**: スプライス後配列を翻訳し、最初の premature stop 位置と
  残る N 末端長を提示

ZFN のような長い ORF では「総タンパク量」より
**正しい full-length 体の割合**が問題になるため、この帰結表示を最上位の情報として扱う。

---

## 4. 修復（synonymous 編集）エンジン

### 4.1 方針: 最小編集 greedy + 全体再スキャンの不動点反復

全長を DP で再最適化すると Twist が入れた 5′ 折りたたみ最適化などを壊すため、
**既定は最小編集モード**。

```
repair(seq):
  for iter in 1..maxIter (既定 10):
    sites = scan(seq)                      # ペアリング済み、リスク降順
    if sites is empty: break
    target = sites[0]
    edit = searchMinimalEdit(seq, target)
    if edit is null: mark target UNFIXABLE; continue
    seq = apply(edit)
  assert translate(seq) == translate(original)
```

### 4.2 searchMinimalEdit

対象部位が占める nt 区間から、重なるコドン集合 `C`（通常 3〜9 コドン）を求める。

- k = 1, 2, 3 の順に `C` の部分集合を選び、各コドンの synonymous 候補を全列挙
  （組合せ数は実用上 10^2〜10^4 で全探索可能）
- 候補ごとに **受理条件**:
  1. アミノ酸配列不変（構成上自明だが assert）
  2. 対象部位のスコアが閾値未満に低下（または intron 複合スコアが閾値未満）
  3. **編集窓 ± maxMotifLen の範囲を再スキャンして、新規に閾値超えの部位を作っていない**
     （最も間違えやすい点。「潰したつもりが隣に作る」を防ぐ）
  4. 導入コドンの relative adaptiveness が下限（既定 0.10）以上、
     かつ宿主で使用頻度 0 のコドンを使わない
  5. protected region / locked region に触れない
- 受理候補の中から **コスト最小**を選択:

```
cost = c1·(変更 nt 数)
     + c2·ΔCAI(負方向のみ)
     + c3·max(0, |GC_window - target| の悪化)      # 50 nt 窓での局所 GC
     + c4·(新規 repeat / homopolymer の悪化)
     + c5·(禁止モチーフ・制限酵素部位の新規生成)     # 実質ハード制約 (大きな重み)
     + c6·(5′ 保護窓内での編集ペナルティ)            # 既定: 開始コドンから 45 nt は高コスト
```

- タイブレークは決定的（位置昇順 → コドン辞書順）。同一入力・同一パラメータで必ず同一出力

### 4.3 修復できないケースの扱い

Met/Trp が連続する領域など、synonymous 自由度がゼロで消せない部位は存在する。
これを黙って落とさず、**UNFIXABLE として理由付きで列挙**する
（「この 9 nt は M-W-M でコドン選択肢がない」等）。研究用途では
「消せなかった」という情報自体が意思決定材料になる。

### 4.4 5′ 領域と mRNA 構造

Twist は 5′ 近傍の mRNA 二次構造を最適化している可能性が高く、
そこを無自覚に触ると翻訳開始効率を落としうる。対策:

- 既定で **開始コドンから 45 nt を高コスト領域**（編集を避けるが禁止はしない）
- 編集が 5′ 窓に入った場合は **警告バッジ**を出す
- Phase 3 で **ViennaRNA WASM** を遅延ロードし、編集前後の 5′ 窓 ΔG を実測比較して
  「ΔG が閾値以上に悪化する編集」をコストで弾く（Phase 1/2 では外部ツールでの確認を促す表示に留める）

---

## 5. 副作用チェック（constraints）

修復後に必ず before/after を並べて表示する:

| 指標 | 内容 |
|---|---|
| protein identity | **100% でなければ export 不可**（ハード） |
| nt identity / 変更塩基数 | 最小編集であることの検証 |
| CAI | 宿主コドン使用表基準。低下量を表示 |
| GC (全体 / 50 nt 窓の min,max) | 合成可能性。極端値を警告 |
| homopolymer 最長 | 合成上のハードルール（14 bp 以上は明確に不可）に照らして警告 |
| repeat | 長さ ≥ 20 nt の direct/inverted repeat、局所反復 |
| 制限酵素部位 | ユーザー選択酵素リスト（両鎖）。新規生成は原則禁止 |
| 禁止モチーフ | polyA シグナル候補、`TTTTTT`（Pol III 終結）、ユーザー定義リスト |
| splice site 数 | donor / acceptor / cryptic intron candidate の before/after |

---

## 6. UI 設計

シングルページ、5 ステップのウィザード + 常時表示のサマリバー。

1. **Model**  
   同梱モデル選択 / モデル JSON 読み込み / 「ゲノムからモデルを作る」（modelbuilder）  
   モデルの provenance・intron 数・各位置の information content ロゴを表示
2. **Sequence**  
   CDS 貼り付け or FASTA ドロップ。検証（ATG 開始 / 3 の倍数 / 内部終止なし / ACGT のみ）。  
   5′/3′ コンテキスト配列（read-only）入力欄。protected region / locked region /
   domain annotation の区間指定（`100-450: FokI` のような簡易記法 + ドラッグ選択）
3. **Scan**  
   - 線形トラックビュー（SVG）: CDS 上に donor(▲)/acceptor(▼)/cryptic intron(弧) を
     スコアで色分け表示。GC 窓カーブを重ねる  
   - 表: 位置 / 種別 / 配列（core を強調） / raw bits / normalized / true 分布パーセンタイル /
     ペア相手 / 帰結（in-frame Δ or frameshift@…） / 失われるドメイン  
   - 閾値スライダを動かすと即時に件数が更新（キャリブレーション曲線を横に表示し、
     「感度 80% / 偽陽性 2.2 件/kb」のような解釈を常時提示）
   - **スライダの上限は 90%**。曲線には 90% の縦線と網掛けを描き、それ以上が非効率であることを示す。
     実測根拠は `docs/sensitivity.md`（90% を超えると新規に拾う部位は宿主の本物の部位の
     下位数 % に沈み、候補数だけが桁で増え、CAI と repeat が悪化する）
4. **Repair**  
   重み・保護領域・relative adaptiveness 下限などのパラメータ → 実行 →
   編集リスト（位置・旧コドン→新コドン・アミノ酸・理由・コスト内訳）
5. **Result / Export**  
   before/after の並置ビュー（変更コドンをハイライト、アミノ酸行が不変であることを可視化）、
   指標テーブル、UNFIXABLE 一覧。  
   エクスポート: FASTA / 注釈付き GenBank / CSV（部位一覧・編集一覧） /
   **run JSON**（入力・パラメータ・モデル ID・バージョン・出力を全部含む再現用） / HTML レポート

UI 上の常設注意書き:
> このツールは配列が splice consensus にどれだけ似ているかを示すものであり、
> 実際にスプライシングされるかを予測するものではありません。

---

## 7. CLI

```
algae-splice scan  --model aprotothecoides-v1.json --in zfn01.fa --json out.json
algae-splice fix   --model ... --in zfn01.fa --out zfn01.fixed.fa --report report.html \
                   --protect 1-45 --lock 300-320 --threshold 0.58 --max-iter 10
algae-splice build-model --genome genome.fa --gff annot.gff3 --out model.json
```

core を共有するので web と結果が一致する（一致することをテストで担保）。

---

## 8. テスト戦略

- **property test**: ランダム CDS × ランダムパラメータで `translate(out) == translate(in)` を常に検証
- **冪等性**: `fix(fix(x)) == fix(x)`（2 回目で編集ゼロ）
- **新規部位を作らない**: 出力を再スキャンして閾値超えが単調減少していること
- **PWM 単体**: 既知のカウント行列に対する raw/normalized スコアのゴールデン値
- **modelbuilder**: 小さな合成 GFF3+FASTA で intron 抽出（±strand、複数 isoform）が正しいこと
- **決定性**: 同一入力で bit-identical 出力
- **CLI/web 一致**: 同一入力・同一モデルで run JSON が一致
- **UNFIXABLE**: `ATGTGGATGTGG` のような選択肢のない配列で正しく報告されること
- **ZFN scaffold の既知ホットスポット**（`docs/zfn-hotspots.md`）を回帰テストに使う。
  ZFN は保存モチーフを繰り返すため、コドン最適化器の出力に同じ donor 様配列が再発しやすい。
  これらが検出され、1 コドンの synonymous 置換で解消されることをテストで固定する
- （nice-to-have）Weiner 2018 の construct 2 と 3 が入手できれば、
  construct 2 に本ツールを適用した結果が construct 3 の編集位置とどれだけ一致するかを
  ベンチマークとして記録する

---

## 9. 実装フェーズ

| Phase | 内容 | 完了条件 |
|---|---|---|
| **1a** ✅ | modelbuilder（GenBank / GFF3 + FASTA → モデル JSON）、PWM、較正（AUC + 閾値曲線）、branch point の EM、CLI `build-model` | 完了。`models/apro-utex250a-h2.json` を生成、テスト 48 件 green |
| **1b** ✅ | scanSplice / pairIntron / constraints / repair + CLI `scan` / `fix` | 完了。テスト 87 件 green（翻訳不変・冪等性・決定性・最小編集・protected/locked 尊重・UNFIXABLE 報告） |
| **2** ✅ | web UI（4 段構成、トラックビュー、sequence logo、較正曲線つき閾値スライダ、before/after、エクスポート）+ 単一 HTML ビルド | 完了。`dist/index.html` 243 KB。Chromium で light/dark 両方を検証、console error なし・外部通信ゼロ・CLI と同一結果 |
| **2b** | 緑藻共通モデルの合成（種別 PWM の重み付き平均）と C. reinhardtii モデル、ブラウザ内 modelbuilder | 未着手。CLI の `build-model` で代替可能 |
| **3** | ViennaRNA WASM による 5′ ΔG チェック、全体 DP 再最適化モード、HTML レポート、branch point の EM 学習の高度化 | 5′ 構造を壊さない保証が定量的に付く |

Phase 1 で同梱する数値モデルは無い。代わりに **provisional consensus model**
（degenerate consensus 由来のプレースホルダ）を「較正されていない暫定値」と明示したうえで
smoke test 用に入れ、実データからモデルが生成でき次第 `models/` に差し替える。

---

## 10. 既知のリスク・限界（レポートにも明記する）

1. PWM は position independence を仮定しており、実際の splice site 認識
   （U1/U2 snRNP、SR タンパク質、exonic splicing enhancer/silencer、
   イントロン長・GC contrast、共転写的な文脈）を近似しているに過ぎない
2. 緑藻の ESE/ESS はよく特徴づけられていないため既定では扱わない
   （ユーザー定義モチーフとしてのみ投入可能）
3. *A. protothecoides* の annotation 品質・intron 数が PWM の信頼度を直接左右する
4. 閾値は感度と編集量のトレードオフ。**「全部消す」は正解ではない**
   （偽陽性を潰すために CAI や GC を悪化させる）。既定は感度 80%、上限 90%（`docs/sensitivity.md`）
5. 本ツールは実験的検証を置き換えない。効果は「cryptic site が実際に使われているか」に
   強く依存し、当たれば数倍級、外れればほぼ 0 という離散的な性質を持つ
