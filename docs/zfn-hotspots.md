# ZFN scaffold に再発する cryptic donor ホットスポット

ZFN（および ZF-TF, TALEN の一部）は**保存された足場モチーフを何度も繰り返す**構造を持つ。
コドン最適化器が同義コドンをランダムに割り当てると、同じ足場モチーフの一部のコピーだけに
donor 様配列が生じる。位置が保存されているので**回帰テストの素材として都合がよい**。

以下は暫定 consensus（`MAG | GTRAGT` への 9 塩基中 7 塩基以上の一致 + core `GT` 必須）で
実際の最適化済み ZFN CDS を走査して繰り返し現れたパターン。
**較正済み PWM ではない暫定スクリーニング**である点に注意（`docs/data-requirements.md` §1）。

| タンパク質モチーフ | 生じる塩基配列 | 由来 | 最小修正 |
|---|---|---|---|
| `T-G-E-K-P`（zinc finger 間の canonical linker） | `ACx GGT GAG AAx` → `…GGTGAGA…` | Gly に `GGT`、Glu に `GAG` が選ばれたとき | Gly `GGT` → `GGC` / `GGA` / `GGG`（1 コドン） |
| `W-K-V-Y-P-S`（FokI ドメイン） | `AAG GTA TAT` → `AAG\|GTATAT` | Val に `GTA` | Val `GTA` → `GTG` / `GTC` / `GTT`（1 コドン） |
| `L-F-V-S-G-H`（FokI ドメイン） | `TTT GTG AGC` → `…GTGAGC…` | Val `GTG` + Ser `AGC` | Val `GTG` → `GTC` / `GTT`、または Ser `AGC` → `TCC` 等 |
| `E-E-V-R-R-K` | `GAA GTG AGA` → `…GTGAGA…` | Val `GTG` + Arg `AGA` | Arg `AGA` → `CGC` / `CGG`（GC-rich 宿主では望ましい方向） |
| `M-K-V-M-E-F` / `M-K-V-Y-G-Y` | `AAG GTG ATG` / `AAG GTA TAT` | Lys `AAG` の直後の Val | Val の同義置換（1 コドン） |

## 観察

1. **ほぼすべてが Val か Gly の 1 コドン置換で解消できる**。
   Val は 4 通り、Gly は 4 通りの同義コドンがあり、`GT` を作らない選択肢が必ず残る。
   コドン使用頻度・GC への影響も小さい。
2. 危険なのは **`AAG GT…` / `ACx GGT GAG` のように、exon 側 3 塩基が `MAG` になり、
   直後の Val/Gly コドンが `GT` で始まる**組み合わせ。
   `MAG|GT` は緑藻の donor consensus の中核そのもの。
3. **同じ足場の別コピーでは生じていない**ことが多い。
   コドン最適化器がランダムに割り当てた結果であり、
   「元から避けられていたコピー」を見れば修正候補がそのまま得られる。

## テストへの落とし込み

- 上表の各パターンを含む合成 CDS を fixture にし、
  (a) 検出されること、(b) 1 コドン置換で閾値以下になること、
  (c) アミノ酸配列が不変であること、(d) 新規部位を作らないこと、を検証する。
- ZFN のように同一モチーフが反復する配列で、**repeat 検査が過剰に反応しない**ことも併せて確認する
  （足場の反復は設計上不可避であり、repeat ペナルティで潰そうとしてはいけない）。
