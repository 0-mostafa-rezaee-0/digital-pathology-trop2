"""Uses the web page like a visitor, in jsdom. Needs `npm install jsdom` (see tests/README.md)."""

import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).parent.parent
JSDOM = Path(os.environ.get("JSDOM_PATH", ROOT / "node_modules" / "jsdom"))


def test_page_loads_only_its_own_files():
    html = (ROOT / "web" / "index.html").read_text()
    assert not re.search(r'(?:src|href)="(?:https?:)?//(?!doi\.org)', html)
    assert "style=" not in html  # the security policy blocks inline styles
    assert "Every patient here is simulated" in html
    for figure in re.findall(r"<figcaption>.*?</figcaption>", html, re.S):
        assert "simulated" in figure, figure


@pytest.mark.skipif(not (JSDOM.exists() and shutil.which("node")), reason="jsdom not installed")
@pytest.mark.parametrize("width", ["", "300"])
def test_a_visit(width):
    run = subprocess.run(["node", str(ROOT / "tests" / "page.mjs"), str(JSDOM)], text=True,
                         capture_output=True, check=True, timeout=120,
                         env=os.environ | ({"WIDTH": width} if width else {}))
    out = json.loads(run.stdout)
    for key in ("noBadNumbers", "stillNoBadNumbers", "lockedSlider", "unlocked", "hidden",
                "canReveal", "revealed", "extremeClean"):
        assert out[key], key
    assert out["charts"] == 6
    assert out["cutoffText"] == "0.500"
    assert out["verdict"] and out["pTrialA"] and out["pTrialB"]
    assert re.match(r"\d+% of the new trials", out["many"])
    assert re.match(r"Only \d+ of 200 trials", out["extremeMany"])
