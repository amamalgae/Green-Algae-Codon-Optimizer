# CLAUDE.md

## 応答スタイル

- **常に簡潔に。** 結論を先に、装飾なし。
- 前置き・要約の繰り返し・自明な補足を書かない。
- 表や箇条書きは情報量があるときだけ使う。
- 長い説明が必要なら本文ではなくファイル（DESIGN.md / docs/）に書き、本文はリンクと 1〜2 行の要約に留める。
- 日本語で応答する。

## プロジェクト

緑藻（*C. reinhardtii* / *A. protothecoides*）核発現用 CDS から cryptic splice site を
同義置換で除去する、完全ローカル動作の web ツール。設計は `DESIGN.md`、
データ入手性は `docs/data-requirements.md`。

- ユーザー配列（ZFN 等）は絶対にコミットしない（`.gitignore` 済み）。
- 宿主モデルは A.pro 優先。検出は union、コドン選択は A.pro 優先（DESIGN.md §2.3）。
