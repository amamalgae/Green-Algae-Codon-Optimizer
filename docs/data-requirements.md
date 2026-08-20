# データ要件と入手性 — 調査結果 (2026-08-20)

本ツールの精度はほぼ**宿主スプライスモデル（PWM）の質**で決まる。
実装前に「必要なデータが揃うか」を実際に調べた結果と、確定した方針を記録する。

---

## 1. 結論（先に要約）

| 必要なもの | 状況 | 対応 |
|---|---|---|
| 手法の先行例（synonymous な splice-site 除去が効くという根拠） | **あり** — Weiner et al. 2018 | 参照。ただし数値は再利用不可（下記 §2） |
| 緑藻の splice donor/acceptor の**数値 PWM**（そのまま使える形） | **見つからない** | **自前で構築する**（modelbuilder が必須経路） |
| PWM を作るための *A. protothecoides* intron データ | **十分にある** — UTEX 250-A アノテーション（§3） | ユーザーがローカルで取得 → modelbuilder |
| PWM を作るための *C. reinhardtii* intron データ | **ある**（Phytozome / Ensembl Protists / NCBI） | 同上 |
| branch point consensus（緑藻） | **未確立** | 実 intron から **EM で学習**、重みは既定で低く |
| ESE / ESS（緑藻） | **未特徴づけ** | 実装しない（ユーザー定義モチーフ枠のみ） |
| このセッションからのゲノムデータ取得 | **不可**（§4） | ユーザーがローカルで取得、または生成済みモデル JSON をコミット |

**要点: 「既製の PWM を借りてくる」経路は存在しない。modelbuilder が Phase 1 の必須項目になる。**

---

## 2. Weiner et al. 2018 の実装は流用できない

- 論文: *Enhancing heterologous expression in Chlamydomonas reinhardtii by transcript sequence
  optimization*, Weiner et al., Plant J. 2018, doi:10.1111/tpj.13836 (PMID 29383789)
- 公開実装: https://github.com/iddoweiner/Coding-Sequence-optimization-for-Chlamydomonas-reinhardtii

リポジトリを実際に取得して中身を確認したところ、含まれているのは
**MATLAB Runtime 用の Windows インストーラ (`MyAppInstaller_web.exe`) と利用ガイド PDF のみ**で、
ソースコードも PSSM データも入っていない。

さらに利用ガイド (Chlamy Sequence Optimizer User Guide) を読むと、GUI が提供する
codon selection method は

- most frequent codons
- optimal codons and folding
- ChimerMap
- mimic original host

の 4 つで、**splice-site 除去は公開 GUI の機能として存在しない**。
論文中の splice-site 除去は公開ツールに含まれない独自ステップだったと解釈できる。

→ 論文の PSSM 閾値（0.42 等）を追試するには、**同等の PSSM を自分で作る**しかない。
　 本設計ではむしろそれを正面に据える（すべてのスコアを見せる方針とも整合する）。

---

## 3. *A. protothecoides* の intron データは十分にある

According to PubMed, *Auxenochlorella protothecoides* UTEX 250-A について
PacBio IsoSeq + Illumina RNA-seq を根拠にした高精度な構造アノテーションが報告されている
([DOI](https://doi.org/10.1101/2025.02.07.637104), PMC12633428)。同論文から:

- protein-coding gene 数: **A haplotype 7,509 / B haplotype 7,515**（UTEX 250 は allodiploid hybrid）
- **平均 5.1 introns/gene、平均 intron 長 179 bp**
  （比較対象の近縁 2 種はそれぞれ 7.3 introns/206 bp、7.8 introns/272 bp）
- gene model の 2/3 以上が複数の full-length IsoSeq read 由来
- alternative splicing の内訳（タンパク質配列が変わる isoform のうち）:
  **retained intron 31% / alternative 5′ or 3′ splice site 18%** / complex 51%、
  **exon skipping は <1%**
- 旧アセンブリ “0710”（= UTEX 25）は haploid 22.9 Mb、約 7,000 predicted genes

### 設計への含意

1. **7,500 遺伝子 × 5.1 = 約 38,000 intron** が見込める。
   DESIGN.md で PWM 構築の下限としていた 300 intron を大きく上回るので、
   **宿主固有 PWM は十分に構築可能**。Chlamydomonas consensus の流用は不要。
2. **exon skipping が <1%** で、intron は短い（平均 179 bp）。
   これは *intron definition* 機構が支配的であることを示すので、
   本ツールの **donor–acceptor ペアリング（イントロン単位で候補を組む）モデルが機構的に正しい**。
3. **alternative 5′/3′ splice site が 18%** ある = 潜在部位が実際に使われる素地がある。
   一方 retained intron が最多という事実は、
   「弱い cryptic intron は spliced されず保持される（＝無害）」ケースが多いことも示唆する。
   → 閾値を下げすぎて弱い部位まで潰しにいくのは費用対効果が悪い、という設計判断を支持する。
4. **intron 長分布は種特異的**（A.pro 179 bp vs 近縁種 206/272 bp）。
   ペアリング時の長さ事前分布に Chlamydomonas の値を流用すると重み付けを誤る。
   モデル JSON が `intronLength` を持つ設計は必須。

---

## 4. このセッションからはゲノムデータを取得できない

組織の egress ポリシーにより、以下はすべて **403（CONNECT 拒否）** で到達不能:

- `api.ncbi.nlm.nih.gov`, `ftp.ncbi.nlm.nih.gov`, `www.ncbi.nlm.nih.gov`
- `ftp.ensemblgenomes.ebi.ac.uk`, `ftp.ebi.ac.uk`, `rest.ensembl.org`
- `data.jgi.doe.gov`

到達可能なのは `github.com` / `raw.githubusercontent.com` と PyPI / npm のみ。

→ 運用方針:

- **ツール側は困らない**。web ツールはブラウザ内で動き、ユーザーが手元のファイルを
  ドラッグ&ドロップする設計なので、ゲノムデータがこちらに来る必要はない。
- **同梱モデルを作るには**、ユーザーが一度 modelbuilder を回して出力された
  **モデル JSON（数 KB）をリポジトリにコミット**するのが最も現実的。
  provenance フィールドに出典を残せば再現性も担保される。

---

## 5. ユーザーがローカルで取得するもの（shopping list）

各種について **genome FASTA** と **exon を含む GFF3/GTF** の 2 点。CDS FASTA は任意（無ければ GFF3 から生成）。

| 優先 | 種 | 取得先 | 備考 |
|---|---|---|---|
| ★★★ | *A. protothecoides* UTEX 250-A | 2025 論文 ([DOI](https://doi.org/10.1101/2025.02.07.637104)) の data availability に記載の登録先 | 最高品質。IsoSeq ベース。A haplotype を既定に |
| ★★☆ | *A. protothecoides* 0710 / UTEX 25 | NCBI | 上記が入手できない場合の代替 |
| ★★★ | *C. reinhardtii* v5.6 | Phytozome / Ensembl Protists / NCBI GCF_000002595.2 | 共通モデルの第 2 成分。実験的裏付けが厚い |
| ★☆☆ | *C. sorokiniana*, *C. variabilis* NC64A, *V. carteri* | NCBI / Phytozome | 共通モデルの第 3 成分（任意） |

取得後の手順は 1 回だけ:

```
algae-splice build-model --genome <fa> --gff <gff3> --id apro-utex250a --out models/apro-utex250a.json
```

生成される JSON は数 KB。以後はこの JSON だけで完全オフライン運用できる。

---

## 6. 埋まらないギャップ（正直に記載する）

- **branch point**: 緑藻の BP consensus は確立していない。アノテーションにも BP 位置は無いので、
  実 intron の 3′ 末端 −40..−18 窓に対して **EM（mini-MEME 相当）で degenerate motif を学習**する。
  学習できた motif の information content が低い場合は、UI で「BP 項は情報量が乏しい」と表示し、
  既定重みを下げる（donor + acceptor + polypyrimidine を主軸にする）。
- **ESE / ESS**: 緑藻では特徴づけられていない。実装しない。
- **U12 型（minor spliceosome）intron**: 緑藻での存在量が不明。既定 off の option とする。
- **実際にスプライスされるかの検証**: 配列解析では原理的に不可能。
  RT-PCR / RNA-seq による確認は本ツールの範囲外であることをレポートに明記する。

---

## 7. 実測結果 — `apro-utex250a-h2` モデル (2026-08-20)

*A. protothecoides* UTEX 250-A **haplotype 2**（NCBI CM116577–CM116588, BioProject PRJNA1195245）
のアノテーション + 染色体 FASTA から実際にモデルを構築した結果。

```
algae-splice build-model --genome <fasta dir> --annotation <genbank dir> \
  --id apro-utex250a-h2 --out models/apro-utex250a-h2.json
```

| 項目 | 値 |
|---|---|
| ゲノム | 12 染色体 / 21,973,450 nt |
| 転写産物 | 10,053（うち CDS 10,053、13,492,608 nt） |
| unique intron | 40,085（canonical 39,720） |
| intron 末端 | **GT..AG 94.83% / GC..AG 4.26%**、その他 <0.1% |
| intron 長 | min 36 / p1 82 / median 168 / p95 295 / p99 368 / max 5,043 |
| 背景組成（CDS） | A 0.163 / C 0.341 / G 0.342 / T 0.154（GC 68%） |
| donor consensus | `cAG` \| `GTgaGt` |
| acceptor consensus | `CCCCCCCCcCCcccccg` \| `CAG` \| `Gcg` |
| donor AUC | **0.9911** |
| acceptor AUC | **0.9795** |

### 確定した設計変更

1. **`coreMotifs` の既定は `["GT","GC"]`。**
   GC-AG が 4.26% ある（ヒトは ~0.8%）。GT のみだと donor の 4% を最初から取りこぼす。
2. **`intronLength.min` の仮値 60 は誤り。** 実測 p1 = 82、min = 36。
   ペアリング時の下限は p1 を使う。
3. **branch point は弱い。** EM で学習した 7 nt motif の総情報量は **3.13 bits** しかなく、
   実質 polypyrimidine tract の縁を拾っている。既定重みを低くし、
   donor + acceptor + polypyrimidine を主軸にする方針を実測が支持した。

### 閾値のトレードオフ（donor、CDS 1 kb あたりの偽陽性）

| 感度 | 閾値 | 偽陽性/kb | 1.8 kb CDS での期待ヒット数 |
|---|---|---|---|
| 99% | 0.8049 | 13.06 | 24 |
| 95% | 0.8372 | 5.83 | 10 |
| 90% | 0.8545 | 3.83 | 7 |
| **80%** | **0.8730** | **2.19** | **4** |
| 70% | 0.8856 | 1.18 | 2 |
| 50% | 0.9111 | 0.43 | 0.8 |

AUC は 0.99 と高いが、CDS 中の GT/GC 窓が 13.5 Mb あたり 229 万個あるため、
感度 95% でも偽陽性は 5.8 件/kb になる。**単独ヒットを全部潰す運用は成立しない。**
donor–acceptor ペアリング（イントロン長 + branch point + polypyrimidine）で絞ることが前提であり、
単独 donor を見る場合の既定感度は 95% ではなく **80% 前後**が現実的。
この曲線はモデル JSON の `calibration.*.thresholdCurve` に格納され、UI のスライダに直結する。

---

## 8. haplotype 1 モデル `apro-utex250a`（正モデル）と交差検証 (2026-08-20)

haplotype 1（NCBI **CM116589–CM116600**、locus_tag `ACKKBG_A*`、論文の A haplotype）を
**正モデル `apro-utex250a`** とする。haplotype 2 の `apro-utex250a-h2` は独立検証用に残す。

| 項目 | haplotype 1（正） | haplotype 2（検証用） |
|---|---|---|
| canonical intron | 39,759 | 39,720 |
| GT..AG / GC..AG | 94.96% / 4.23% | 94.83% / 4.26% |
| donor AUC | 0.9909 | 0.9911 |
| acceptor AUC | 0.9794 | 0.9795 |
| donor 閾値 @ 感度 80% | 0.8729 | 0.8730 |
| acceptor 閾値 @ 感度 80% | 0.8763 | 0.8757 |
| intron 長 p1 / median / p95 | 82 / 168 / 295 | 82 / 168 / 295 |

### 交差検証の結果

2 つの haplotype は独立にアセンブル・アノテーションされているため、
両者から作ったモデルの一致度はモデル構築手順そのものの再現性を測る指標になる。

- donor PWM の**位置ごとの塩基確率の最大差 0.0020**
- acceptor PWM の**同 0.0022**
- 閾値の差は 0.001 未満

**実質的に同一のモデルが独立に再現された。** アノテーション由来の偶然や
パイプラインのバグで PWM が歪んでいる可能性は、これでかなり低いと言える。
以後は `apro-utex250a`（haplotype 1）を既定モデルとして使う。

---

## 9. なぜ PWM なのか — 実測 k-mer 頻度 (2026-08-20)

「本物の splice site のパターンを順位と割合で一覧にして照合すればよいのでは」という発想は
自然だが、実測すると成立しない。haplotype 1 の canonical intron 39,759 件で数えた結果:

### イントロン側 6 nt（292 種類）

| 順位 | パターン | 件数 | 割合 | 累積 |
|---|---|---|---|---|
| 1 | `GTGAGT` | 4,138 | 10.41% | 10.4% |
| 2 | `GTGAGG` | 3,977 | 10.00% | 20.4% |
| 3 | `GTGGGT` | 3,017 | 7.59% | 28.0% |
| 4 | `GTGAGC` | 3,013 | 7.58% | 35.6% |
| 5 | `GTGCGT` | 1,808 | 4.55% | 40.1% |
| … | | | | 上位 15 で 67.1% |

### exon 3 nt を含む donor 窓 9 nt

**2,295 種類**あり、**上位 15 を合わせても全体の 16.6% にしかならない**（singleton が 762 種）。

→ **パターン一覧での照合は不可能。** 位置ごとの塩基頻度（PWM）で扱うしかない。
これが `pwm.ts` を中核に据えている理由である。

### 副次的に確認できたこと

- **`GTGAG` 系が 1・2・4・6 位を占める**（core 4 nt では `GTGA` が 34.56% で圧倒的 1 位）
- **`GTAA`（Chlamydomonas でよく引かれる consensus）は A.pro では 3.78% しかない。**
  `GTGA` の 34.56% とは桁が違う。Chlamydomonas の consensus を流用してはいけないことの直接的な裏付け

---

## 10. このモデルが持っていないもの

混同されやすいので明記する。

モデルが持っているのは **「本物のスプライス部位はどういう配列か」**（位置別塩基頻度）であって、
**「各部位がどれくらいの頻度で実際に使われるか」ではない。**

アノテーションは遺伝子モデル（どこがイントロンか）を与えるだけで、定量値ではない。
スプライス部位の使用頻度を出すには IsoSeq / RNA-seq のリード数が要る。
したがって本ツールが出すスコアは **配列の類似度**であり、**スプライシングの起こりやすさの実測値ではない**。
