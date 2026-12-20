# exaStamp logo (Blender)

`exaStamp-logo-disc.png`: re-render of `../exaStamp-logo.png` with the same composition, a metallic blue
caffeine molecule in front of a halo of blurred light-blue molecules, and the word in bold-oblique
monospace with a white border, on a white disc (2000 x 2000 px, transparent outside the disc).

- `logo.py`: Blender scene (Cycles). Molecules are the 3D conformers of `molecules/*.sdf` (PubChem), so
  bond lengths and angles are real. Renders one layer: `bg` (background cloud), `fg` (front molecule),
  `text`, or `full` / `notext`. Options by environment: `LOGO_MAIN` (front molecule, default caffeine),
  `LOGO_FG_MATERIAL` (metal | glossy), `LOGO_LIGHT` (light gain, fg default 1.5), `LOGO_BG_FSTOP`,
  `LOGO_METAL_ROUGH`.
- `compose.py`: assembles bg + fg + text (circular mask, white border around the letters, optional disc).
- `render.sh`: the commands that produced `exaStamp-logo-disc.png` (Blender 4.x or later, `BLENDER=...`).
- `fonts/DejaVuSansMono-BoldOblique.ttf`: DejaVu fonts, free license (Bitstream Vera / Arev derivative).
