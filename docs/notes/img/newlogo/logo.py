"""exaStamp logo, Blender re-render faithful to docs/notes/img/exaStamp-logo.png.

Same composition as the original: a glossy blue ball-and-stick molecule in
front, a round halo of faded light-blue molecules behind it, and the word
"exaStamp" in black bold-oblique monospace across the middle.

Usage:
  Blender -b --factory-startup -P logo.py -- OUT.png [SIZE] [SAMPLES] [LAYER]

LAYER: full (default) | notext | bg (background cloud) | fg (front molecule)
       | text (the word only). compose.py assembles bg + fg + text and draws
       the white border around the letters.
Front molecule: env LOGO_MAIN=caffeine (default) | lidocaine | ... (any molecules/*.sdf)
"""
import bpy, math, random, sys, os
from mathutils import Vector, Matrix, Euler

HERE = os.path.dirname(os.path.abspath(__file__))
argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
OUT = argv[0] if argv else os.path.join(HERE, "exaStamp-logo.png")
SIZE = int(argv[1]) if len(argv) > 1 else 2000
SAMPLES = int(argv[2]) if len(argv) > 2 else 256
LAYER = argv[3] if len(argv) > 3 else "full"
WITH_TEXT = LAYER in ("full", "text")
SHOW_FG = LAYER in ("full", "notext", "fg")
SHOW_BG = LAYER in ("full", "notext", "bg")

random.seed(3)
bpy.ops.wm.read_factory_settings(use_empty=True)
scn = bpy.context.scene

# ---------------------------------------------------------------- render
scn.render.engine = "CYCLES"
prefs = bpy.context.preferences.addons["cycles"].preferences
try:
    prefs.compute_device_type = "METAL"
    prefs.get_devices()
    for d in prefs.devices:
        d.use = True
    scn.cycles.device = "GPU"
except Exception:
    pass
scn.cycles.samples = SAMPLES
scn.cycles.use_denoising = True
scn.cycles.transparent_max_bounces = 64
scn.render.film_transparent = True
scn.view_settings.view_transform = "Standard"
scn.render.resolution_x = scn.render.resolution_y = SIZE
scn.render.image_settings.file_format = "PNG"
scn.render.image_settings.color_mode = "RGBA"
scn.render.filepath = OUT

# ---------------------------------------------------------------- materials
def glossy_attr_material(name):
    """Principled BSDF whose colour and opacity come from object properties."""
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    out = nt.nodes["Material Output"]
    bsdf = nt.nodes["Principled BSDF"]
    col = nt.nodes.new("ShaderNodeAttribute")
    col.attribute_type = "OBJECT"
    col.attribute_name = "color"
    alp = nt.nodes.new("ShaderNodeAttribute")
    alp.attribute_type = "OBJECT"
    alp.attribute_name = "alpha"
    nt.links.new(col.outputs["Color"], bsdf.inputs["Base Color"])
    nt.links.new(alp.outputs["Fac"], bsdf.inputs["Alpha"])
    bsdf.inputs["Roughness"].default_value = 0.18
    bsdf.inputs["Coat Weight"].default_value = 0.8
    bsdf.inputs["Coat Roughness"].default_value = 0.04
    bsdf.inputs["Specular IOR Level"].default_value = 0.6
    bsdf.inputs["Subsurface Weight"].default_value = 0.08
    return m

MAT = glossy_attr_material("mol")

def metal_attr_material(name):
    """Polished blue-tinted metal (front molecule); colour from object property."""
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    nt = m.node_tree
    bsdf = nt.nodes["Principled BSDF"]
    col = nt.nodes.new("ShaderNodeAttribute")
    col.attribute_type = "OBJECT"
    col.attribute_name = "color"
    nt.links.new(col.outputs["Color"], bsdf.inputs["Base Color"])
    bsdf.inputs["Metallic"].default_value = 1.0
    bsdf.inputs["Roughness"].default_value = float(os.environ.get("LOGO_METAL_ROUGH", "0.2"))
    bsdf.inputs["Coat Weight"].default_value = 0.3      # thin lacquer: crisp highlights
    bsdf.inputs["Coat Roughness"].default_value = 0.03
    return m

# front molecule material: LOGO_FG_MATERIAL=metal (default) | glossy
FG_METAL = os.environ.get("LOGO_FG_MATERIAL", "metal") == "metal"
METAL = metal_attr_material("metal")
DRAW_MAT = None            # when set, put() overrides the mesh material with it

def text_material(name, rgb, emit=0.0, coat=0.5):
    m = bpy.data.materials.new(name)
    m.use_nodes = True
    b = m.node_tree.nodes["Principled BSDF"]
    b.inputs["Base Color"].default_value = (*rgb, 1)
    b.inputs["Roughness"].default_value = 0.45
    b.inputs["Coat Weight"].default_value = coat
    if coat == 0.0:
        b.inputs["Specular IOR Level"].default_value = 0.0
        b.inputs["Roughness"].default_value = 1.0
    if emit:
        b.inputs["Emission Color"].default_value = (*rgb, 1)
        b.inputs["Emission Strength"].default_value = emit
    return m

# ---------------------------------------------------------------- primitives
bpy.ops.mesh.primitive_uv_sphere_add(segments=64, ring_count=32, radius=1.0)
o = bpy.context.active_object
bpy.ops.object.shade_smooth()
o.data.materials.append(MAT)
SPHERE = o.data
bpy.data.objects.remove(o)

bpy.ops.mesh.primitive_cylinder_add(vertices=32, radius=1.0, depth=1.0)
o = bpy.context.active_object
bpy.ops.object.shade_smooth()
o.data.materials.append(MAT)
CYL = o.data
bpy.data.objects.remove(o)

def put(mesh, color, alpha):
    ob = bpy.data.objects.new("o", mesh)
    ob["color"] = color
    ob["alpha"] = alpha
    scn.collection.objects.link(ob)
    if DRAW_MAT is not None:
        ob.material_slots[0].link = "OBJECT"
        ob.material_slots[0].material = DRAW_MAT
    return ob

def ball(p, r, color, alpha=1.0):
    ob = put(SPHERE, color, alpha)
    ob.location = p
    ob.scale = (r, r, r)

def stick(a, b, r, color, alpha=1.0):
    d = b - a
    ob = put(CYL, color, alpha)
    ob.location = (a + b) / 2
    ob.scale = (r, r, d.length)
    ob.rotation_euler = d.to_track_quat("Z", "Y").to_euler()

def bond(a, b, order, r, color, alpha=1.0, normal=Vector((0, 0, 1))):
    if order == 1:
        stick(a, b, r, color, alpha)
        return
    side = (b - a).cross(normal)
    if side.length < 1e-6:
        side = (b - a).orthogonal()
    side = side.normalized() * r * 1.5
    stick(a + side, b + side, r * 0.7, color, alpha)
    stick(a - side, b - side, r * 0.7, color, alpha)

# ---------------------------------------------------------------- palette
BLUE = (0.008, 0.150, 0.640)      # carbon
DEEP = (0.003, 0.050, 0.300)      # O, N (darker)
LIGHT = (0.060, 0.360, 0.950)     # hydrogen
STICK = (0.020, 0.240, 0.820)
HALO = (0.300, 0.700, 1.000)      # background cloud

# ball-and-stick radii in angstrom; positions and bonds come from real
# 3D conformers (PubChem, molecules/*.sdf), so bond lengths and angles are real
RAD = {"C": 0.42, "O": 0.46, "N": 0.46, "H": 0.25}
BOND_R = 0.12
COL = {"C": BLUE, "O": DEEP, "N": DEEP, "H": LIGHT}

import numpy as np

def read_sdf(path):
    lines = open(path).read().splitlines()
    na, nb = int(lines[3][:3]), int(lines[3][3:6])
    atoms = [(l[31:34].strip(), np.array([float(l[0:10]), float(l[10:20]), float(l[20:30])]))
             for l in lines[4:4 + na]]
    bonds = [(int(l[0:3]) - 1, int(l[3:6]) - 1, int(l[6:9])) for l in lines[4 + na:4 + na + nb]]
    return atoms, bonds

def principal(atoms):
    """Coordinates in the molecule's principal frame: long axis -> y, mid -> x, thin -> z."""
    X = np.array([p for _, p in atoms])
    heavy = np.array([p for e, p in atoms if e != "H"])
    c = heavy.mean(axis=0)
    w, v = np.linalg.eigh(np.cov((heavy - c).T))
    R = np.stack([v[:, 1], v[:, 2], v[:, 0]])      # rows: x, y, z
    if np.linalg.det(R) < 0:
        R[2] *= -1
    return (X - c) @ R.T

def draw(atoms, bonds, Y, scale, rot, offset, alpha_fn=None, color_fn=None):
    W = [offset + rot @ Vector(y * scale) for y in Y]
    for (e, _), w in zip(atoms, W):
        a = alpha_fn(w) if alpha_fn else 1.0
        if a < 0.03:
            continue
        col = color_fn(COL[e]) if color_fn else COL[e]
        ball(w, RAD[e] * scale, col, a)
    for i, j, order in bonds:
        m = (W[i] + W[j]) / 2
        a = 0.8 * alpha_fn(m) if alpha_fn else 1.0
        if a < 0.03:
            continue
        col = color_fn(STICK) if color_fn else STICK
        bond(W[i], W[j], min(order, 2), BOND_R * scale, col, a)

MOLDIR = os.path.join(HERE, "molecules")

# ---------------------------------------------------------------- front molecule
# front molecule: env LOGO_MAIN=caffeine|lidocaine|... (any molecules/*.sdf)
MAIN = os.environ.get("LOGO_MAIN", "caffeine")
MAIN_SCALE = {"lidocaine": 0.95, "caffeine": 1.2}.get(MAIN, 1.0)   # scene units per angstrom
MAIN_TILT = Euler((math.radians(-18), math.radians(28), math.radians(8)))
atoms, bonds = read_sdf(os.path.join(MOLDIR, MAIN + ".sdf"))
Y = principal(atoms)
# aromatic ring (atoms in a double bond between two carbons) at the bottom
arom = {i for i, j, o in bonds if o == 2 and atoms[i][0] == atoms[j][0] == "C"}
arom |= {j for i, j, o in bonds if o == 2 and atoms[i][0] == atoms[j][0] == "C"}
ring_side = np.mean([Y[i] for i in arom], axis=0)
if ring_side[1] > 0:
    Y[:, 1] *= -1
    Y[:, 2] *= -1
# metal reflects its tint: lighter blues than the glossy plastic palette
METAL_COL = {BLUE: (0.16, 0.36, 0.95), DEEP: (0.05, 0.12, 0.55),
             LIGHT: (0.42, 0.66, 1.00), STICK: (0.26, 0.48, 0.98)}
if SHOW_FG:
    if FG_METAL:
        DRAW_MAT = METAL
    draw(atoms, bonds, Y, MAIN_SCALE, MAIN_TILT.to_matrix(), Vector((0.2, 0.2, 0.0)),
         color_fn=(lambda c: METAL_COL[c]) if FG_METAL else None)
    DRAW_MAT = None

# ---------------------------------------------------------------- background halo
R_HALO = 6.0
N_BG = 14 if SHOW_BG else 0
BG = [read_sdf(os.path.join(MOLDIR, f + ".sdf"))
      for f in ("caffeine", "paracetamol", "ibuprofen", "aspirin", "lidocaine")]
BG = [(a, b, principal(a)) for a, b in BG]
for n in range(N_BG):
    # golden-angle spiral: even coverage of the disc, few overlaps
    # one in the middle, eight on a ring: even coverage, nothing piled up
    # one in the middle, 5 on an inner ring, 8 on an outer ring reaching the
    # circular mask (compose.py), so the disc is filled up to its soft rim
    if n == 0:
        rr, th = 0.0, 0.0
    elif n <= 5:
        rr, th = 0.48 * R_HALO, (n - 1) * 2 * math.pi / 5 + 0.3
    else:
        rr, th = 0.9 * R_HALO, (n - 6) * 2 * math.pi / 8 + 0.2
    th += random.uniform(-0.15, 0.15)
    z = random.uniform(-8.0, -3.5)
    c = Vector((rr * math.cos(th), rr * math.sin(th), z))
    s = random.uniform(0.7, 0.85)
    rot = Euler([random.uniform(0, 2 * math.pi) for _ in range(3)]).to_matrix()
    a, b, Yb = BG[n % len(BG)]
    depthfade = 0.6 + 0.4 * (z + 8.0) / 4.5

    def alpha_fn(w, depthfade=depthfade):
        return 0.5 * depthfade       # the rim is cut by the circular mask

    def color_fn(base, depthfade=depthfade):
        lift = 0.35 + 0.4 * (1 - depthfade)
        return tuple(HALO[i] + (1 - HALO[i]) * lift for i in range(3))

    draw(a, b, Yb, s, rot, c, alpha_fn, color_fn)

# ---------------------------------------------------------------- camera
cam_data = bpy.data.cameras.new("cam")
cam_data.lens = 100
cam = bpy.data.objects.new("cam", cam_data)
scn.collection.objects.link(cam)
scn.camera = cam
DIST = 60.0
cam.location = (0, 0, DIST)
cam.rotation_euler = (0, 0, 0)
cam_data.sensor_width = 36
cam_data.clip_end = 500
# frame: 12.5 units across at z = 0 (= the original 500 px)
cam_data.lens = cam_data.sensor_width * DIST / 12.6
# Depth of field focused on the front molecule (z = 0). The camera is far
# away (60 units) with a long lens, so a realistic f-number gives < 1 px of
# blur: use a huge aperture instead. Blur only the background layer, so the
# front molecule and the text stay perfectly sharp (layers composed later).
# Blur diameter ~ (f / N) * |dz| / (DIST - dz): at f/0.07, ~20-45 px at 2000 px.
BG_FSTOP = float(os.environ.get("LOGO_BG_FSTOP", "0.07"))
cam_data.dof.use_dof = LAYER == "bg" or (LAYER in ("full", "notext") and BG_FSTOP > 0)
cam_data.dof.focus_distance = DIST
cam_data.dof.aperture_fstop = BG_FSTOP if LAYER == "bg" else 2.8

# ---------------------------------------------------------------- text
if WITH_TEXT:
    font = bpy.data.fonts.load(os.path.join(HERE, "fonts", "DejaVuSansMono-BoldOblique.ttf"))
    TEXT_Z = 2.0
    TEXT_DY = -0.035        # scene units; 0 would centre Blender's line box, not the letters
    scale_at = (DIST - TEXT_Z) / DIST            # keep the text size as in the original

    def word(mat, offset, z, extrude):
        cu = bpy.data.curves.new("txt", "FONT")
        cu.body = "exaStamp"
        cu.font = font
        cu.size = 1.0
        cu.offset = offset
        # flat letters: the text faces the camera, and a bevel self-intersects
        # in the narrow notches of the font (spike at the top of the 'm')
        cu.extrude = 0.0
        cu.bevel_depth = 0.0
        cu.align_x = "CENTER"
        cu.align_y = "CENTER"
        ob = bpy.data.objects.new("txt", cu)
        ob.data.materials.append(mat)
        scn.collection.objects.link(ob)
        bpy.context.view_layer.update()
        return ob

    black = word(text_material("ink", (0.0, 0.0, 0.0), coat=0.0), 0.0, TEXT_Z, 0.06)
    # the white border is drawn by compose.py (constant-width 2D dilation);
    # Blender's curve offset gives an uneven rim at sharp corners
    # original: text spans ~395 px of 500. Vertically, the band from cap top
    # to baseline is centred on the image (the 'p' descender hangs below);
    # TEXT_DY was measured on the render.
    target_w = 395 / 40.0 * scale_at
    k = target_w / black.dimensions.x
    black.scale = (k, k, k)
    black.location = (0.0, TEXT_DY, TEXT_Z)

# ---------------------------------------------------------------- lights
LGAIN = float(os.environ.get("LOGO_LIGHT", "1.0" if LAYER == "bg" else "1.5"))  # light gain; bg already pale

def area(name, loc, energy, size, color=(1, 1, 1)):
    ld = bpy.data.lights.new(name, "AREA")
    ld.energy, ld.size, ld.color = energy * LGAIN, size, color
    ld.shape = "DISK"          # round glints on the spheres, not squares
    lo = bpy.data.objects.new(name, ld)
    lo.location = loc
    lo.rotation_euler = (-Vector(loc)).to_track_quat("-Z", "Y").to_euler()
    scn.collection.objects.link(lo)

area("key", (-14, 16, 26), 9000, 12)
area("fill", (18, -6, 20), 2500, 16, (0.85, 0.92, 1.0))
area("rim", (4, 14, -14), 4000, 10, (0.7, 0.85, 1.0))

world = bpy.data.worlds.new("w")
scn.world = world
world.use_nodes = True
bg = world.node_tree.nodes["Background"]
bg.inputs[0].default_value = (0.85, 0.9, 1.0, 1)
bg.inputs[1].default_value = 0.6 * LGAIN

if SHOW_FG and FG_METAL and LAYER != "bg":
    # Studio environment for the metal to reflect (never seen directly: the
    # film is transparent): dark floor, bright sky, plus soft-box strips.
    nt = world.node_tree
    tc = nt.nodes.new("ShaderNodeTexCoord")
    sep = nt.nodes.new("ShaderNodeSeparateXYZ")
    ramp = nt.nodes.new("ShaderNodeValToRGB")
    nt.links.new(tc.outputs["Generated"], sep.inputs[0])
    # the camera looks down -Z, so world Y is image up: sky above, floor below
    mr = nt.nodes.new("ShaderNodeMapRange")
    mr.inputs["From Min"].default_value = -1.0
    mr.inputs["From Max"].default_value = 1.0
    nt.links.new(sep.outputs["Y"], mr.inputs["Value"])
    nt.links.new(mr.outputs["Result"], ramp.inputs["Fac"])
    els = ramp.color_ramp.elements
    els[0].position, els[0].color = 0.30, (0.03, 0.05, 0.12, 1)
    els[1].position, els[1].color = 0.80, (1.0, 1.0, 1.0, 1)
    mid = els.new(0.52)
    mid.color = (0.35, 0.45, 0.65, 1)
    nt.links.new(ramp.outputs["Color"], bg.inputs[0])
    bg.inputs[1].default_value = 0.9 * LGAIN

    def softbox(name, loc, size, strength):
        bpy.ops.mesh.primitive_plane_add(size=1.0, location=loc)
        pl = bpy.context.active_object
        pl.name = name
        pl.scale = (size[0], size[1], 1)
        pl.rotation_euler = (-Vector(loc)).to_track_quat("-Z", "Y").to_euler()
        m = bpy.data.materials.new(name)
        m.use_nodes = True
        e = m.node_tree.nodes.new("ShaderNodeEmission")
        e.inputs["Strength"].default_value = strength * LGAIN
        m.node_tree.links.new(e.outputs[0], m.node_tree.nodes["Material Output"].inputs[0])
        pl.data.materials.append(m)
        pl.visible_camera = False
        pl.visible_shadow = False

    softbox("strip_L", (-16, 2, 14), (3, 22), 6.0)
    softbox("strip_R", (17, -1, 12), (2.5, 22), 4.0)
    softbox("top", (0, 20, 16), (24, 5), 5.0)

bpy.ops.render.render(write_still=True)
print("WROTE", OUT)
