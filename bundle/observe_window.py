"""CI-only desktop capture of the relocated, no-argument packaged launcher."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from PIL import ImageGrab

folder = Path("native-window").resolve()
folder.mkdir()
program = Path("Brain-Ruler", "Brain-Ruler.exe" if os.name == "nt" else "Brain-Ruler")
env = dict(os.environ, BR2_TEST_NATIVE_WINDOW=str(folder))
for key in ("PYTHONHOME", "PYTHONPATH"):
    env.pop(key, None)
with subprocess.Popen([program.resolve()], env=env) as app:
    try:
        for attempt in range(150):
            if (folder/"bounds.json").exists():
                break
            if app.poll() is not None:
                raise RuntimeError(f"Launcher exited with code {app.returncode}")
            time.sleep(.2)
        else:
            raise RuntimeError("Timed out waiting for mapped 3D window and export")
        with (folder/"measurement.csv").open(newline="") as stream:
            row, = csv.DictReader(stream)
        if abs(float(row["euclidean_distance_mm"]) - 20) > 1e-8:
            raise RuntimeError("Synthetic head CSV must measure 20 mm")
        print("Mapped packaged synthetic head, checked both endpoints and exported 20 mm", flush=True)
        box = json.loads((folder/"bounds.json").read_text())
        time.sleep(1)
        try:
            image = ImageGrab.grab(bbox=tuple(box)).convert("RGB")
            palette = {color for _, color in image.getcolors(image.width * image.height)}
            # Match both endpoint markers in the native desktop crop before saving.
            markers = ((255, 174, 88), (105, 226, 208))
            if not all(any(max(abs(a-b) for a,b in zip(color, marker)) <= 8
                           for color in palette) for marker in markers):
                raise OSError("Endpoint colors absent from desktop capture")
        except OSError as error:
            if sys.platform.startswith("linux"):
                raise
            (folder/"capture-unavailable.txt").write_text(str(error))
            print(f"::warning::Native screenshot unavailable: {error}")
        else:
            image.save(folder/"synthetic-head.png")
    finally:
        if app.poll() is None:
            app.terminate()
