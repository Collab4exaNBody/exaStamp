"""Assemble the exaStamp logo from the layers rendered by logo.py.

  Blender -b --factory-startup -P compose.py -- BG.png FG.png OUT.png [key=value ...]

keys:
  text=PATH    text layer (logo.py LAYER=text); omitted -> no text
  border=PX    width of the white border around the letters, in pixels
               of the output (default 14 at 2000 px)
  bold=PX      thicken the letters by PX (default 4: the weight they had
               with Blender's bevel, which caused artefacts and was removed)
  r_in, r_out  circular mask of the background cloud, as fractions of the
               image width: opaque inside r_in, smooth fade to 0 at r_out
               (defaults 0.36, 0.49)
  disc=1       put everything on a white disc (soft rim from disc_in to
               r_out, default disc_in 0.455), transparent outside; also
               writes OUT-black.png. Without it: transparent outside the
               molecules, and also writes OUT-white.png.
"""
import bpy, sys, os
import numpy as np

a = sys.argv[sys.argv.index("--") + 1:]
bg_p, fg_p, out_p = (os.path.abspath(x) for x in a[:3])
opt = dict(kv.split("=", 1) for kv in a[3:])
r_in = float(opt.get("r_in", 0.36))
r_out = float(opt.get("r_out", 0.49))
disc_in = float(opt.get("disc_in", 0.455))
DISC = opt.get("disc", "0") not in ("0", "")
TEXT = opt.get("text")
BORDER = float(opt.get("border", 14))
BOLD = float(opt.get("bold", 4))

def load(p):
    im = bpy.data.images.load(os.path.abspath(p))
    w, h = im.size
    return np.array(im.pixels[:], dtype=np.float32).reshape(h, w, 4)

def smooth(t):
    t = np.clip(t, 0, 1)
    return t * t * (3 - 2 * t)

def over(top, bot):
    """Porter-Duff over, straight (unpremultiplied) alpha as Blender stores PNGs."""
    at, ab = top[..., 3:4], bot[..., 3:4]
    ao = at + ab * (1 - at)
    rgb = (top[..., :3] * at + bot[..., :3] * ab * (1 - at)) / np.maximum(ao, 1e-6)
    return np.concatenate([rgb, ao], axis=2)

def dilate(alpha, radius):
    """Max of the coverage over a disc of the given radius: a border of
    constant width all around the shape, round at the corners. Sub-pixel
    radius handled by weighting the outermost ring of offsets."""
    out = alpha.copy()
    R = int(np.ceil(radius))
    pad = np.pad(alpha, R)
    h, w = alpha.shape
    for dy in range(-R, R + 1):
        for dx in range(-R, R + 1):
            d = np.hypot(dx, dy)
            wgt = np.clip(radius + 0.5 - d, 0, 1)     # anti-aliased disc edge
            if wgt <= 0:
                continue
            sh = pad[R + dy:R + dy + h, R + dx:R + dx + w]
            np.maximum(out, sh * wgt, out=out)
    return out

bg, fg = load(bg_p), load(fg_p)
h, w, _ = bg.shape
y, x = np.mgrid[0:h, 0:w]
r = np.hypot(x - (w - 1) / 2, y - (h - 1) / 2) / w
bg[..., 3] *= smooth((r_out - r) / (r_out - r_in))

if DISC:
    disc = np.ones_like(bg)
    disc[..., 3] = smooth((r_out - r) / (r_out - disc_in))
    bg = over(bg, disc)

out = over(fg, bg)

if TEXT:
    tx = load(TEXT)
    if BOLD > 0:
        tx[..., 3] = dilate(tx[..., 3], BOLD * w / 2000.0)
        tx[..., :3] = 0.0               # the ink is black
    rim = np.ones_like(tx)
    rim[..., 3] = dilate(tx[..., 3], BORDER * w / 2000.0)
    out = over(tx, over(rim, out))

def save(arr, p):
    im = bpy.data.images.new("o", w, h, alpha=True)
    im.pixels.foreach_set(arr.ravel())
    im.filepath_raw = p
    im.file_format = "PNG"
    im.save()

save(out, out_p)
flat = out.copy()
paper = 0.0 if DISC else 1.0          # black outside the disc, else white
flat[..., :3] = out[..., :3] * out[..., 3:4] + paper * (1 - out[..., 3:4])
flat[..., 3] = 1
save(flat, os.path.splitext(out_p)[0] + ("-black.png" if DISC else "-white.png"))
print("WROTE", out_p)
