# CLAUDE.md

## 最初に読むもの

**`docs/architecture.md`** — モジュール地図、壊してはいけない不変条件、変更レシピ。
設計の背景は `DESIGN.md`、データの根拠は `docs/data-requirements.md` と `docs/sensitivity.md`。

## 応答スタイル

- **常に簡潔に。** 結論を先に、装飾なし。
- 前置き・要約の繰り返し・自明な補足を書かない。
- 表や箇条書きは情報量があるときだけ使う。
- 長い説明が必要なら本文ではなくファイル（`DESIGN.md` / `docs/`）に書き、本文はリンクと 1〜2 行の要約に留める。
- 日本語で応答する。

## プロジェクト

緑藻（*C. reinhardtii* / *A. protothecoides*）核発現用 CDS から cryptic splice site を
同義置換で除去する、完全ローカル動作の web ツール。
コドン最適化はしない（Twist などの前段の仕事）。スプライシングの予測もしない
（出すのは consensus 類似度に基づくリスクスコア）。

- 公開先: https://amamalgae.github.io/Green-Algae-Codon-Optimizer/
- 宿主モデルは A.pro 優先。**検出は union、コドン選択は A.pro 優先**（意図的な非対称。DESIGN.md §2.3(d)）

## 絶対に破ってはいけないこと

1. **ユーザー配列（ZFN 等）をコミットしない。** `.gitignore` 済みだが `git add -f` で越えられるので注意
2. **修復はアミノ酸配列を変えない。** `repair()` が返す直前に検証している。この検証を外さない
3. **宿主固有の値をコードに書かない。** すべてモデル JSON に入れる
4. **ロジックを UI に書かない。** `src/core/` に書いて UI から呼ぶ。でないと CLI と結果がずれる
5. 変更後は `npx tsc --noEmit && npx vitest run` が green であること

不変条件の全リストと、それぞれを守っているテストの対応は `docs/architecture.md` §5。
