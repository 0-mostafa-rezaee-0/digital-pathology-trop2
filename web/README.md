# web

The demo page: plain HTML, CSS and JavaScript with no build step and no outside files.

| File | Role |
|---|---|
| `index.html`, `style.css` | The page |
| `app.mjs` | Buttons, sliders and text |
| `charts.mjs` | Charts as SVG |
| `lab.mjs` | Simulation and statistics, matched to the Python code by `tests/test_web.py` |
| `vercel.json` | Security headers |

Try it locally with `python -m http.server -d web 8000`, then open <http://localhost:8000>.
