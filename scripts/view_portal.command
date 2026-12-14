#!/bin/bash
# 公開前の確認用: 分割ファイルを結合・展開して、ポータルを Mac の中だけで表示する。
# 使い方: ターミナルで  bash /Volumes/home/scMultiome_NCBI_new/analysis_claude/portal_parts/view_portal.command
# 初回だけ結合・展開（約700 MB）を行い、2回目以降はすぐに開きます。
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
DEST="$HOME/medaka_portal_preview"

PY=""
for c in python3 "$HOME/miniconda3/bin/python3" /usr/bin/python3; do
  if command -v "$c" >/dev/null 2>&1; then PY="$c"; break; fi
done
[ -n "$PY" ] || { echo "python3 が見つかりません"; exit 1; }

check() {  # $1 = 期待値ファイル, $2 = 結合するパーツの接頭辞
  local want got
  want=$(awk '{print $1}' "$HERE/$1")
  got=$(cat "$HERE"/"$2"* | md5 -q)
  [ "$want" = "$got" ] || { echo "md5 が一致しません ($2)"; exit 1; }
}

# NAS 側の版（SITE_VERSION.txt）と展開済みの版（site/VERSION）が違えば、展開し直す
WANT=$(cat "$HERE/SITE_VERSION.txt" 2>/dev/null || echo none)
HAVE=$(cat "$DEST/site/VERSION" 2>/dev/null || echo none)
if [ ! -f "$DEST/site/index.html" ] || [ "$WANT" != "$HAVE" ]; then
  echo "サイトを展開しています（版 $WANT, 数分かかります）..."
  mkdir -p "$DEST"
  check full.md5 medaka_pituitary_portal.tar.part_
  # 参照配列（site/genome/ref）は残し、それ以外を入れ替える
  if [ -d "$DEST/site" ]; then
    mv "$DEST/site/genome/ref" "$DEST/_ref_keep" 2>/dev/null || true
    rm -rf "$DEST/site" "$DEST/scripts" "$DEST/config"
  fi
  cat "$HERE"/medaka_pituitary_portal.tar.part_* | tar -xf - -C "$DEST"
  if [ -d "$DEST/_ref_keep" ]; then mkdir -p "$DEST/site/genome"; mv "$DEST/_ref_keep" "$DEST/site/genome/ref"; fi
fi
if [ ! -f "$DEST/site/genome/ref/ASM223467v1_chr.fa.gz.fai" ]; then
  echo "参照配列を展開しています（初回のみ）..."
  check reference_full.md5 medaka_pituitary_reference.tar.part_
  cat "$HERE"/medaka_pituitary_reference.tar.part_* | tar -xf - -C "$DEST"
fi
echo "展開先: $DEST"
"$PY" "$HERE/serve_portal.py" "$DEST/site" 8000
