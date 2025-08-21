#!/usr/bin/env python
import os, ast
from PIL import Image, ImageDraw, ImageFont

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
pose = os.path.join(BASE, "results/figure_pose_r1.png")
lig2d = os.path.join(BASE, "results/figure_ligand2d_r1.png")
summ = os.path.join(BASE, "results/summary.txt")
outf = os.path.join(BASE, "results/figure_composite_r1.png")

assert os.path.exists(pose), f"Missing pose PNG: {pose}"
assert os.path.exists(lig2d), f"Missing 2D ligand PNG: {lig2d}"
assert os.path.exists(summ), f"Missing summary: {summ}"

pose_img = Image.open(pose).convert("RGB")
lig_img  = Image.open(lig2d).convert("RGB")
summary  = ast.literal_eval(open(summ).read().strip())

# Right panel (ligand + table)
max_w = 600
r = min(max_w/lig_img.width, 1.0)
lig_img = lig_img.resize((int(lig_img.width*r), int(lig_img.height*r)), Image.LANCZOS)

tbl_w, tbl_h = lig_img.width, 280
table = Image.new("RGB", (tbl_w, tbl_h), "white")
d = ImageDraw.Draw(table)
try:
    f_title = ImageFont.truetype("DejaVuSans-Bold.ttf", 30)
    f_text  = ImageFont.truetype("DejaVuSans.ttf", 26)
except:
    f_title = f_text = None

d.text((20,15), "R0→R1 Summary", fill="black", font=f_title)
lines = [
    f"R0 median: {summary['r0_median']:.3f} kcal/mol",
    f"R1 median: {summary['r1_median']:.3f} kcal/mol",
    f"Δ (R1−R0): {summary['median_delta']:.3f}  (↓ better)",
    f"Pass rate: {summary['pass_rate_pct']:.1f}%"
]
y = 70
for t in lines:
    d.text((20,y), t, fill="black", font=f_text); y += 44
d.text((20,y+6), "Scoring: Vinardo   Exhaustiveness: 12", fill="gray", font=f_text)

pad = 22
right_h = lig_img.height + pad + table.height
right = Image.new("RGB", (max(lig_img.width, table.width), right_h), "white")
right.paste(lig_img, ((right.width - lig_img.width)//2, 0))
right.paste(table,  ((right.width - table.width)//2, lig_img.height + pad))

H = max(pose_img.height, right.height)
canvas = Image.new("RGB", (pose_img.width + 32 + right.width, H), "white")
canvas.paste(pose_img, (0, (H - pose_img.height)//2))
canvas.paste(right,    (pose_img.width + 32, (H - right.height)//2))
canvas.save(outf)
print("Saved:", outf)