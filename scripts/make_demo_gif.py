#!/usr/bin/env python3
"""Generate a lightweight 2D spatial demo GIF (docs/assets/physi_io_demo.gif).

Runs a single 12-hour treatment simulation with SVG snapshots enabled (every 30 min),
rasterizes each SVG via rsvg-convert, and stitches into an optimized looping GIF
using Pillow (PIL).
  - Tumor cells: bright red (antigen=1.0) -> light gray (antigen=0.0 escape)
  - CAR-T cells: cyan (exhaustion=0.0) -> orange (exhaustion=1.0)
"""

import glob
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import Image


def main():
    script_dir = Path(__file__).resolve().parent
    project_dir = script_dir.parent
    physicell_root = project_dir.parents[1]
    base_xml = project_dir / "config" / "PhysiCell_settings.xml"
    out_gif = project_dir / "docs" / "assets" / "physi_io_demo.gif"

    exe = physicell_root / "project"
    if not exe.exists():
        raise FileNotFoundError(f"Compiled executable not found at {exe}. Run 'make load PROJ=PhysiIO && make' first.")

    rsvg = shutil.which("rsvg-convert")
    if not rsvg:
        raise RuntimeError("rsvg-convert is required to rasterize PhysiCell SVG snapshots.")

    with tempfile.TemporaryDirectory(prefix="pc_gif_") as tmp:
        tp = Path(tmp)
        out_dir = tp / "output"
        out_dir.mkdir(parents=True, exist_ok=True)

        tree = ET.parse(base_xml)
        root = tree.getroot()
        root.find("./save/folder").text = str(out_dir)
        root.find("./save/full_data/enable").text = "false"
        root.find("./save/SVG/enable").text = "true"
        root.find("./save/SVG/interval").text = "30"

        cfg_path = tp / "PhysiCell_settings.xml"
        tree.write(cfg_path, encoding="utf-8")

        subprocess.run([str(exe), str(cfg_path)], cwd=str(physicell_root), check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)

        svgs = sorted(glob.glob(str(out_dir / "snapshot*.svg")))
        if not svgs:
            raise RuntimeError("No snapshot*.svg files generated.")

        frames = []
        for idx, svg_file in enumerate(svgs):
            png_path = tp / f"frame_{idx:03d}.png"
            subprocess.run([rsvg, "-w", "520", "-o", str(png_path), svg_file], check=True)
            img = Image.open(png_path).convert("RGB").quantize(colors=96, method=Image.Quantize.MEDIANCUT)
            frames.append(img)

        # Pause slightly longer on the final frame so viewers can inspect the escaped clones
        durations = [200] * (len(frames) - 1) + [1200]
        out_gif.parent.mkdir(parents=True, exist_ok=True)
        frames[0].save(
            out_gif,
            save_all=True,
            append_images=frames[1:],
            optimize=True,
            duration=durations,
            loop=0,
        )

    size_kb = out_gif.stat().st_size / 1024.0
    print(f"Saved {len(frames)}-frame demo GIF to {out_gif} ({size_kb:.1f} KB)")


if __name__ == "__main__":
    main()
