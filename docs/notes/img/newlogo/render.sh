#!/bin/bash
# Re-render the exaStamp logo with Blender (Cycles, CPU): three layers, then compose.
#   BLENDER=/path/to/blender ./render.sh            (~5 min at 2000 px)
# Writes exaStamp-logo-disc.png (white disc, transparent outside) and exaStamp-logo-disc-black.png.
# Variants: compose without text=..., or without disc=1 (transparent outside the molecules, + -white.png).
set -euo pipefail
cd "$(dirname "$0")"
B=${BLENDER:-/Applications/Blender.app/Contents/MacOS/Blender}
mkdir -p layers
"$B" -b --factory-startup -P logo.py -- "$PWD/layers/bg.png"   2000 512 bg     # faded background cloud (depth of field)
"$B" -b --factory-startup -P logo.py -- "$PWD/layers/fg.png"   2000 256 fg     # metallic caffeine molecule (LOGO_LIGHT=1.5)
"$B" -b --factory-startup -P logo.py -- "$PWD/layers/text.png" 2000 64  text   # the word
"$B" -b --factory-startup -P compose.py -- layers/bg.png layers/fg.png exaStamp-logo-disc.png text=layers/text.png disc=1
