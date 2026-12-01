#!/bin/bash
# Render Fig 1 from source_data/fig1.html (Helvetica Neue, live text) with headless Chrome.
# Outputs in Fig1/: Fig1.pdf (vector, editable text), Fig1.tiff (600 dpi LZW, white, 7.2 in wide), Fig1.png (200 dpi preview).
set -e
D="$(cd "$(dirname "$0")/.." && pwd)"; S="$D/source_data"
CH="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
TMP="$(mktemp -d)"
"$CH" --headless=new --disable-gpu --no-pdf-header-footer --print-to-pdf="$D/Fig1.pdf" "file://$S/fig1.html" 2>/dev/null
"$CH" --headless=new --disable-gpu --hide-scrollbars --force-device-scale-factor=3 --window-size=1440,784 \
      --screenshot="$TMP/fig1_3x.png" "file://$S/fig1.html" 2>/dev/null
python3 - "$TMP/fig1_3x.png" "$D" <<'P'
import sys
from PIL import Image
src, d = sys.argv[1], sys.argv[2]
im = Image.open(src).convert("RGBA")
bg = Image.new("RGB", im.size, (255, 255, 255)); bg.paste(im, mask=im.split()[3])   # flatten, no alpha
bg.save(f"{d}/Fig1.tiff", compression="tiff_lzw", dpi=(600, 600))                     # 4320 px = 7.2 in at 600 dpi
w = int(bg.width * 200 / 600); h = int(bg.height * 200 / 600)
bg.resize((w, h), Image.LANCZOS).save(f"{d}/Fig1.png", dpi=(200, 200))
print("Fig1.tiff", bg.size, "-> %.2f x %.2f in at 600 dpi" % (bg.width/600, bg.height/600))
P
rm -rf "$TMP"
