#!/usr/bin/env python3
"""Assemble rendered PNG frames into an animated GIF (ffmpeg is not installed; PIL is).
Usage: make_gif.py FRAME_DIR OUT.gif [--width 960] [--fps 12]"""
import argparse, glob
from PIL import Image

ap = argparse.ArgumentParser(); ap.add_argument('frames'); ap.add_argument('out')
ap.add_argument('--width', type=int, default=960); ap.add_argument('--prefix', default='frame'); ap.add_argument('--fps', type=float, default=12)
a = ap.parse_args()
files = sorted(glob.glob(f'{a.frames}/{a.prefix}_*.png'))
if not files: raise SystemExit('no frames')
imgs = []
for f in files:
    im = Image.open(f).convert('RGB')
    h = round(im.height * a.width / im.width)
    imgs.append(im.resize((a.width, h), Image.LANCZOS))
# one shared adaptive palette keeps colours stable between frames
pal = imgs[len(imgs) // 2].quantize(colors=255, method=Image.MEDIANCUT)
q = [im.quantize(palette=pal, dither=Image.FLOYDSTEINBERG) for im in imgs]
q[0].save(a.out, save_all=True, append_images=q[1:], duration=int(1000 / a.fps), loop=0, optimize=True)
print(f'wrote {a.out}: {len(q)} frames, {a.width}x{q[0].height}')
