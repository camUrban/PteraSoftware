"""Run an upstream Ptera Software script headless.

Same approach as scripts/regenerate_example_outputs.py: ps.draw / ps.animate are forced
to testing=True (the PyVista window closes by itself; files are still saved) and
matplotlib's plt.show is a no-op. Usage: python docker/run_headless.py <script.py>
"""

import os
import runpy
import sys
from unittest.mock import patch

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import pterasoftware as ps  # noqa: E402

ORIGINAL_DRAW = ps.draw
ORIGINAL_ANIMATE = ps.animate


def draw_testing(*args, **kwargs):
    kwargs["testing"] = True
    ORIGINAL_DRAW(*args, **kwargs)


def animate_testing(*args, **kwargs):
    if os.environ.get("DEMO_SKIP_ANIMATE", "1") == "1":
        print("[demo] ps.animate skipped (DEMO_SKIP_ANIMATE=1)")
        return
    kwargs["testing"] = True
    ORIGINAL_ANIMATE(*args, **kwargs)


script = os.path.abspath(sys.argv[1])
os.chdir(os.path.dirname(script))
sys.argv = sys.argv[1:]
with (
    patch.object(ps, "draw", draw_testing),
    patch.object(ps, "animate", animate_testing),
    patch.object(plt, "show", lambda *_a, **_k: None),
):
    runpy.run_path(script, run_name="__main__")
