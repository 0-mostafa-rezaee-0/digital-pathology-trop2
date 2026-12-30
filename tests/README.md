# tests

```bash
pip install -e ".[dev]"
npm install --no-save jsdom   # optional, for the web page test
pytest
```

| File | Checks |
|---|---|
| `test_nmr.py` | Hand-calculated scores, and that "Q75 at or below the cut-off" equals "75% of cells" |
| `test_survival.py` | Published answers for the Freireich leukemia data, and agreement with `lifelines` |
| `test_simulate.py` | The simulator returns the truth it was given; stain strength cancels |
| `test_cutpoint.py` | The search against brute force; false alarms with and without correction |
| `test_power.py` | Tabulated sample sizes, and a formula checked by simulation |
| `test_web.py` | The browser code gives the numbers of the Python code (needs Node.js) |
| `test_page.py` | A visit to the page in a simulated browser (needs Node.js and jsdom) |

`web_parity.mjs` and `page.mjs` are helpers that the tests start. Set `JSDOM_PATH` if jsdom is
installed somewhere else.
