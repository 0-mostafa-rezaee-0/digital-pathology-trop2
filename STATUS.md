# Status

Last updated: 29 December 2026 (US Eastern)

**State:** version 0.1 is complete and waits for review. Deployed at https://digital-pathology-trop2.vercel.app.

## Done

- Score as published: ratio per cell, Q75, cut-off 0.56, rounding to three decimals
- Simulator with known truth: prognostic, predictive and gradual effects, plus lab errors
- Survival statistics checked against published answers and against `lifelines`
- Six experiments with fixed random seeds, tables and figures
- Web demo whose numbers are tested against the Python code
- Lesson and source list, checked against the original paper

## Not done or not tested

- The page has been used only in a simulated browser (jsdom) and viewed through a PDF renderer. Nobody has
  opened it in Chrome, Safari or on a phone yet.
- No real slide, cell or patient is used. The score has not been compared with the original software, which is
  not public.
- The spread of scores between patients and cells is an assumption. Other values would change the percentages.
- The published model also adjusted for smoking, performance status and earlier treatments. This one does not.
- Event times are exponential. Effects that fade or appear late are not covered.

## Ideas for later

- Compute NMR from real stained images, once membrane outlines are available
- Try trial designs that choose and confirm a cut-off inside one trial
