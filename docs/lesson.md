# Lesson: how a computed score becomes a test that guides treatment

This lesson uses one real example, the TROP2 score in lung cancer. The score, its rule and the clinical
results quoted here are published. The experiments are not: **every experiment in this lesson uses
simulated patients**, invented by a computer program so that we know the truth and can check whether a
method finds it. Nothing here is medical advice or evidence about a real drug.

Numbers in square brackets point to the list in [sources.md](sources.md). Add that file next to this
one if you load the lesson into another tool.

## The problem

Many cancer drugs help some patients a lot and others hardly at all. Doctors would like a test, done
before treatment, that says who is who. When the result of a test is essential for using a drug
safely and effectively, the test is called a **companion diagnostic**. In the United States such
tests are reviewed by the **FDA**, the Food and Drug Administration.

Pathologists have long made these tests by eye. A thin slice of tumor is stained so that one protein
turns brown, and an expert judges how brown it is. This technique is **immunohistochemistry**, or IHC.
Today a scanner can turn the glass slide into a large image, and software can measure the brown color in
every cell. The result is a **digital score**.

Measuring is only the first step. Someone must also decide which scores count as "positive". That
number is the **cut-off**. This lesson is mostly about the cut-off, because that is where a good
measurement most easily turns into a bad test.

## The example: TROP2

**TROP2** is a protein found on many tumor cells. **Datopotamab deruxtecan**, called Dato-DXd, is an
**antibody-drug conjugate**. An antibody is a protein that sticks to one specific target, here
TROP2. This one carries a strong chemotherapy. The cell pulls the package inside, and the
chemotherapy is released there.

The obvious idea is that more TROP2 means more benefit. In lung cancer, that failed. Scoring TROP2
by eye did not predict who benefits [1].

So researchers at AstraZeneca, which develops the drug with Daiichi Sankyo, asked a different
question. Not how much TROP2 there is, but **where** it is: on the cell's outer skin, the
**membrane**, or inside, in the **cytoplasm**. The authors' hypothesis is that a tumor with
relatively more TROP2 inside its cells is one that pulls TROP2 in, and the drug with it. They say
the score does not measure this uptake directly [1].

## The score, step by step

**Step 1. Color becomes a number.** Stain absorbs light. **Optical density**, or OD, says how much:
it is minus the base-10 logarithm of the share of light that gets through. If all the light passes,
OD is 0. If one tenth passes, OD is 1. OD is useful because more stain gives more OD in rough
proportion. The brown stain follows this only approximately, and less well when it is very dark.

**Step 2. One ratio per cell.** Software outlines each tumor cell and finds its membrane and
cytoplasm. It takes the average OD of each. Then it computes the **normalized membrane ratio**, or
NMR [1, 2]:

> NMR = membrane OD divided by (membrane OD plus cytoplasm OD)

An example: the membrane has OD 0.30 and the cytoplasm has OD 0.20. The NMR is 0.30 divided by 0.50,
which is 0.60. If both are equal, the NMR is 0.50. If all the stain is on the membrane, it is 1.

**Step 3. One call per patient.** A tumor has thousands of cells, so the rule must summarize them.
The published rule: the patient is **positive when at least 75% of the tumor cells have an NMR of
0.56 or lower** [1]. The same rule has a short name, "Q75 at or below 0.56". Q75 is the value that
75% of the cells do not exceed.

**Low is positive.** This surprises people. A low ratio means relatively more TROP2 inside.

### A patient by hand

Eight tumor cells have these ratios, sorted: 0.42, 0.47, 0.50, 0.52, 0.55, 0.58, 0.61, 0.66.

- Five of the eight cells are at or below 0.56. That is 62.5%, less than 75%. The patient is
  **negative**.
- The other way: 75% of eight cells is six cells. The sixth value is 0.58, so Q75 is 0.58. That is above
  0.56, so again negative.
- With a cut-off of 0.58 this same patient would be positive. Nothing about the tumor changed. Only a
  number that a person chose changed.

## Words from clinical trials

**Progression-free survival**, or PFS, is the time until the tumor grows or the patient dies.

**Hazard ratio**, or HR, compares two groups on how fast such events happen. An HR of 0.5 means that
at any moment, among patients who have had no event yet, events happen half as often in the first
group. An HR of 1 means no difference. Lower is better for the first group.

**P-value**: if nothing were going on, how often would chance alone give a result at least this
striking? The usual limit is 0.05, a promise to raise a false alarm in only 5% of studies where
nothing is going on. A result below the limit is called **statistically significant**.

**Control arm**: patients in the same trial who get the standard treatment instead of the new drug.

One more everyday word: the **median** is the middle value. A median PFS of 4 months means that half
of the patients had an event within 4 months.

## Prognostic or predictive

Two very different scores can look alike.

- A **prognostic** score says how a patient will do, whatever the treatment.
- A **predictive** score says how much a patient gains **from this drug** compared with another
  treatment.

Only a predictive score shows that the drug works relatively better in one group than in the other [9].

In our simulation we built four worlds and ran 2,000 trials of 221 patients in each. We chose 221
because, as you will see, the real cut-off was chosen on 221 patients. In the "prognostic only"
world, the drug helps everyone equally. Yet if you look only at patients who got the drug, positives
do significantly better than negatives in 81% of trials. It looks like a wonderful test for this
drug, yet the drug works no better in positives.

The control arm exposes this. If positives also do better without the drug, the score is prognostic.
The formal check asks one question: is the drug's hazard ratio different in positives and negatives?
Statisticians call such a difference a **treatment-by-marker interaction**, and the test for it
gives an **interaction p-value**. In that prognostic world, the interaction test raised the alarm in
only 4% of trials, as it should.

Here is an interaction in numbers. The HR for drug against control is 0.55 in positives and 1.00 in
negatives. Divide: 0.55 divided by 1.00 is 0.55. This **ratio of hazard ratios** is the size of the
interaction. A value of 1 means the score tells you nothing about who gains.

**The real data.** TROPION-Lung01 compared Dato-DXd with the chemotherapy docetaxel in lung cancer.
The key analysis used 221 of its patients. Their cancer was **non-squamous**, a group of lung
cancers named by how the cells look under the microscope, and it had no gene change that another
drug could target. On Dato-DXd, positives did better than negatives, with a hazard ratio of 0.40. On
docetaxel the two groups were alike, with a hazard ratio of 0.94 and median PFS of 4.1 and 4.4
months. The interaction p-value was 0.0098 [1]. That is the pattern of a predictive score.

## The trap: choosing the cut-off on the same patients

How was 0.56 chosen? The researchers tried many ways to summarize the cells and many cut-offs on
those 221 patients. They looked for a summary that worked over a wide range, and then took the
cut-off with the smallest interaction p-value. They allowed only cut-offs that call between 20% and
80% of patients positive [1]. This is a common way to work. It has a well-known danger [11]: if you
try a hundred cut-offs, one will look good by luck.

We copied the core of that search in a world where **the score means nothing** and the drug helps
everyone equally, with a hazard ratio of 0.75. We ran 2,000 trials.

- Cut-off fixed in advance: 5% of trials gave p below 0.05. The promise is kept.
- Best cut-off searched on the same patients: **32%** gave p below 0.05.
- Search over cut-offs and also over 19 ways to summarize the cells (Q5, Q10, up to Q95), in 1,000
  trials: **48%**.
- The searched cut-off, tested on **new** patients: 4%. The magic is gone.

A p-value as small as 0.0098 should appear in about 1% of such trials. With the search it appeared
in 9%, and in 16% with the wider search.

The effect also looks too big. In trials of that useless score where the search claimed that a low
score is better, the typical ratio of hazard ratios was 0.59. In new patients it was 1.02, which is
no effect.

Picture a chart of all 2,000 trials, with the ratio of hazard ratios along the bottom. The results
from new patients form one hill with its peak at 1, no effect. The results from the patients who
chose the cut-off form two hills, one on each side of 1, with a gap where the truth is. A plain
search never says "nothing here".

### If the score is real, does the trap matter?

Yes, but differently. We built a world where the drug works only in true positives (HR 0.55) and not
in the others. The search found the right direction in 94% of trials. But it exaggerated: the
typical ratio of hazard ratios was 0.44 on the same patients and 0.62 on new ones, while the truth
was 0.55. New patients look worse than the truth because the chosen cut-off is a little off. In nine
of ten trials it landed between 0.46 and 0.59. The true boundary was 0.56.

So a searched cut-off can be real and still promise too much.

### Can the same patients prove it anyway?

Two popular checks reuse the patients you already have.

- The **bootstrap** draws a new trial from the old one: pick 221 patients at random, allowing repeats,
  and search again. Do this many times and see whether the same cut-off keeps winning.
- **Cross-validation** splits the patients into five parts. It chooses the cut-off on four parts, tests
  it on the fifth, and rotates.

We tried both. Over all trials of the useless score, cross-validation was honest: it raised a false
alarm in only 1% of them. So it is a good habit.

But nobody writes a paper about a dull result. So we collected 300 lucky trials of the useless score,
all with an interaction p-value of 0.0098 or less. We compared them with 300 equally striking trials of
the real score.

- Bootstrap: the winning cut-off came back, within 0.01, in about 52% of redraws for the useless score
  and 48% for the real one.
- Cross-validation: it still looked convincing in 68% of the useless trials and in 70% of the real ones.

The checks could not tell them apart. The reason is simple. If these 221 patients are lucky, every
redraw and every split of them is lucky too. Resampling shows that a result does not hang on a few
patients. It cannot show that the next patients will agree. Only new patients can.

### What this does and does not say about 0.56

It does **not** say that 0.56 is wrong or that the TROP2 score fails. Our patients are invented. The
real score also has support that our simulation does not touch [1]:

- The ratio was first picked out in a different, earlier trial. That trial had no control arm,
  tested many features and used another rule (Q5 at or below 0.4864).
- In 15 lung cancer cell lines grown in the laboratory, a lower ratio went with more uptake of the
  drug's antibody.
- In two trials of other treatments, positives and negatives had similar PFS. That argues against a
  prognostic score.
- The authors checked for luck by resampling their patients thousands of times and by
  cross-validation. They judged the risk of overfitting to be low.

It does say how to read that one p-value of 0.0098. It comes from the patients who chose the
cut-off, so it is not the same as 0.0098 from a fresh trial. The authors themselves call their
analysis exploratory. It looked back at a finished trial, and they say that trials planned in
advance must confirm it [1]. Such trials are under way. One of them, **AVANZAR**, has among its
primary endpoints PFS and overall survival in patients with a positive NMR test. Its data are
expected in the first half of 2027 [7]. It tests the drug as part of a combination, so it will not
settle every question about the score.

## What to do instead

1. **Lock it.** Write down the score, the software version and the cut-off, then change nothing.
2. **Test it on new patients.** A draft FDA guidance from 2016 recommends exactly this: training
   samples to set the cut-off and a second, independent set to confirm it [12].
3. **If you must report a searched cut-off, pay for the search.** Shuffle the scores among the
   patients, repeat the whole search, and count how often chance does as well. With this **adjusted
   p-value**, false alarms fell from 32% to 4%. Strictly, shuffling tests whether the score is
   unrelated to any outcome, prognostic or predictive.

There is a price. With a real effect, searching and then paying for the search found it in about 30%
of trials. A cut-off fixed in advance found it in 48%. That second number is a best case, because we
fixed the cut-off exactly at the true boundary. Still, a good guess made early can beat a
perfect-looking one made late.

## When the lab is not perfect

Suppose the cut-off is locked. The slides now come from another hospital. We read the same 20,000
simulated patients with different lab errors.

- **Stronger or weaker stain: no change at all in our model.** If all the stain doubles, the top and
  the bottom of the ratio both double, so it cancels. This is the great strength of a ratio. In a
  real lab it holds only as long as membrane and cytoplasm change in the same proportion. Very dark
  stain can break that.
- **A brown haze over everything: more positives.** Haze adds the same amount to membrane and
  cytoplasm, so it does not cancel. It pulls every ratio toward 0.50. With a haze of 0.10 OD, the
  share of positives rose from 66% to 74%.
- **Software that confuses membrane and cytoplasm: more positives.** Here 20% confusion gave 81%
  positives, and only 85% of calls were right.
- **Random error in each cell: fewer positives.** It spreads the cells out, so the 75% point moves
  up. A large error of 0.10 OD cut positives from 66% to 49%.
- **Two slices of the same tumor that differ a little:** the share of positives barely moves, but
  which patients are positive does. With a moderate difference, 15% of calls changed. The size of
  this difference is our choice. The authors report good agreement between neighboring slices of
  real tumors [1].

The last point matters in practice. A lab that checks only the percentage of positives would see
nothing wrong.

## Prevalence: the same test in another population

**Prevalence** is the share of patients who are truly positive. In real life we only see who tests
positive. In the company's report, that was 66% of patients with non-squamous lung cancer but only
44% with the other large group, **squamous** lung cancer [4].

With an everyday mix of small lab errors, we changed only the prevalence. When 66% of patients were
truly positive, 93% of positive calls were right. When 20% were, only 78% were right. When 10% were,
about 70%.

By hand: take 1,000 patients of whom 100 are truly positive, and a test that is right 90% of the
time in both groups. It finds 90 of the 100. It also wrongly flags 90 of the other 900. So only half
of its positives are real.

## How many patients?

What counts is the number of **events** (tumor growth or death), not patients. For an 80% chance of
finding a true effect:

- To show that the drug works in positives with HR 0.55, you need about **88 events**, or about 108
  positive patients. With 66% positive, that means testing about 163 people to find them.
- To show that positives gain **more than** negatives, you need about **382 events**, or about 450
  patients.

The second question is the one that makes a score predictive. With equal groups it costs four times
as much [14], and more when the groups are unequal. In our simulated trials of 221 patients, a true
and strong predictive score was confirmed only about half the time. Everyday lab errors lowered that
to one third.

This explains a common design. A trial may enroll only positives, which needs fewer patients. But
then nobody learns whether negatives would have gained too.

## Limits of this lesson

- The patients are simulated. How scores vary between patients and cells is our assumption, because
  the real numbers are not published.
- Events happen at a steady rate in our model. Real curves bend.
- The published analysis adjusted for smoking, general health and earlier treatments. It also
  favored summaries that worked over a wide range of cut-offs. Our search does neither, so it only
  approximates theirs.
- We tested one trial size and a few effect sizes. Other settings give other percentages.

## Five questions to check yourself

**1. A cell has membrane OD 0.24 and cytoplasm OD 0.36. What is its NMR, and is that cell at or
below 0.56?**

0.24 divided by 0.60 is 0.40. Yes.

**2. In a study where everyone got the drug, positives lived longer. Is the score predictive?**

You cannot know. It may be prognostic. You need a control arm.

**3. Why is a p-value of 0.01 less convincing when the cut-off was searched on the same patients?**

Because many cut-offs were tried and the best was kept. In our useless-score world, 9% of trials
reached 0.0098 that way, not 1%.

**4. Every slide from one lab is stained twice as strongly. What happens to the calls? And with an
even brown haze?**

The strong stain cancels, so nothing changes, as long as membrane and cytoplasm change in
proportion. The haze does not cancel. It pulls ratios toward 0.50, so more patients turn positive.

**5. Why does proving "predictive" need so many more patients than proving "the drug works in
positives"?**

Because you compare two drug effects, and each of them is uncertain.
