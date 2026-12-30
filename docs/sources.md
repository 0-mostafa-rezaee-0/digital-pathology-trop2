# Sources

Checked on 29 December 2026. Each line says what the source supports. "Read" means the text itself
was read, not only a search result.

## The TROP2 score and its cut-off

1. **Garassino MC, Ahn MJ, Schick M, et al. Normalized membrane ratio of TROP2 as a predictor of
   clinical outcomes with datopotamab deruxtecan in non-small-cell lung cancer. Nature Medicine
   2026.** <https://pmc.ncbi.nlm.nih.gov/articles/PMC13863483/> (doi
   <https://doi.org/10.1038/s41591-026-04716-9>). Read in full. The main source for:
   - the ratio, "membrane relative to membrane + cytoplasmic TROP2";
   - the rule, positive if at least 75% of tumor cells have NMR at or below 0.56, with NMR rounded to
     three decimals;
   - how the cut-off was chosen: the smallest p-value for the treatment-by-marker interaction in a Cox
     model, among cut-offs calling 20% to 80% of patients positive, in 221 patients of TROPION-Lung01;
   - the checks (bootstrap, 20 x 5-fold cross-validation) and the lack of a truly independent data set;
   - the results: positives versus negatives, PFS hazard ratio 0.40 (95% interval 0.25 to 0.64) on the
     drug and 0.94 (0.59 to 1.49) on docetaxel, interaction p = 0.0098;
   - the earlier rule in TROPION-PanTumor01, Q5 at or below 0.4864, on another version of the stain;
   - the other support: 15 cell lines, and no link with PFS in two trials of other treatments;
   - the code is not public, and the patient data only on request under the company's policy;
   - AstraZeneca funded the research, Daiichi Sankyo sponsored the trials with AstraZeneca's co-funding.
2. **Patent application WO2023175483A1, A scoring method for an anti-TROP2 antibody-drug conjugate
   therapy (Daiichi Sankyo, AstraZeneca), published 21 September 2023.**
   <https://patents.google.com/patent/WO2023175483A1/en>. The explicit formula: *mean* membrane optical
   density divided by the sum of the *mean* membrane and *mean* cytoplasm optical densities.
3. **Kapil A, et al. HER2 quantitative continuous scoring for accurate patient selection in HER2
   negative trastuzumab deruxtecan treated breast cancer. Scientific Reports 2024.**
   <https://pmc.ncbi.nlm.nih.gov/articles/PMC11130140/>. The method behind the score: mean optical
   density over the pixels of each compartment, and quantiles from 5% to 95% in steps of 5%. It warns
   that section thickness and lab differences change optical density.
4. **AstraZeneca press release, 8 September 2024.**
   <https://www.astrazeneca.com/content/astraz/media-centre/press-releases/2024/novel-computational-pathology-based-trop2-biomarker-for-dato-dxd-was-predictive-of-clinical-outcomes-in-patients-with-nsclc-in-tropion-lung01-phase-iii-trial.html>.
   66% of non-squamous and 44% of squamous patients were positive. PFS hazard ratio, drug against
   docetaxel: 0.75 in the whole trial, 0.52 in positive patients of the intended group.

## Where the test stands

5. **Roche article on the VENTANA TROP2 RxDx Device.**
   <https://usinfo.roche.com/US-RDS-PAT-XPI-TROP2-NMR-RxDx-Computational-Pathology-Article-Page-2511_DIA-00540-25-P0090_Landing-Page---TROP2-NMR-RxDx-Computational-Pathology-Article-Page.html>.
   FDA Breakthrough Device Designation in April 2025, "not an approval", not sold in the US.
6. **FDA list of cleared or approved companion diagnostics** (page dated 16 December 2026).
   <https://www.fda.gov/medical-devices/in-vitro-diagnostics/list-cleared-or-approved-companion-diagnostic-devices-in-vitro-and-imaging-tools>.
   No TROP2 entry in the part that could be read. The end of the table was cut off, so look at the page
   yourself before you quote this.
7. **AstraZeneca clinical trials appendix, 30 October 2026.**
   <https://www.astrazeneca.com/content/dam/az/PDF/2026/9mq3/9M-and-Q3-2026-results-clinical-trials-appendix.pdf>.
   AVANZAR: data expected in the first half of 2027. Its primary endpoints include PFS and OS in
   non-squamous patients with a positive NMR test, and in all non-squamous patients. The appendix does not
   state the cut-off.
8. **ApexOnco, No advance for Avanzar, 2 November 2026.** <https://www.apexonco.com/no-advance-avanzar>.
   The readout moved from 2025 to 2026 and then to the first half of 2027.

## The statistics

9. **BEST Resource (FDA and NIH), chapter on prognostic and predictive biomarkers.**
   <https://www.ncbi.nlm.nih.gov/books/NBK402284/>. The definitions, and why a control group is needed.
10. **Ballman KV. Biomarker: Predictive or Prognostic? J Clin Oncol 2015.**
    <https://doi.org/10.1200/JCO.2015.63.3651>. Abstract read. A predictive claim needs patients with
    and without the drug, and a significant treatment-by-biomarker interaction.
11. **Altman DG, Lausen B, Sauerbrei W, Schumacher M. Dangers of using "optimal" cutpoints in the
    evaluation of prognostic factors. J Natl Cancer Inst 1994.**
    <https://doi.org/10.1093/jnci/86.11.829>. The classic warning. Its text was not open to us, so no
    number is quoted from it.
12. **FDA draft guidance, Principles for Codevelopment of an In Vitro Companion Diagnostic Device with a
    Therapeutic Product, July 2016.** <https://www.fda.gov/media/99030/download>. A draft, so not binding. Set the cut-off before
    the trial, and confirm it on a second, independent set of samples.
13. **Schoenfeld DA. Sample-size formula for the proportional-hazards regression model. Biometrics
    1983.** <https://doi.org/10.2307/2531021>. The events formula in `src/trop2lab/power.py`.
14. **Brookes ST, et al. Subgroup analyses in randomized trials. J Clin Epidemiol 2004.**
    <https://doi.org/10.1016/j.jclinepi.2003.08.009>. Abstract read. Finding an interaction as large as
    the overall effect needs four times the sample.

## Not public, so assumed here

- The source code, the trained models and all patient-level data.
- How NMR varies between patients and between the cells of one tumor, as numbers. This project assumes
  a spread that gives 66% positive patients.
- How large the lab errors are. The full analytical validation is "not reported" in source 1.
- One detail is unclear in source 1: a figure legend says 4,000 bootstrap repeats and the methods say
  10,000.
