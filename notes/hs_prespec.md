# Pre-specification: is the heparan-sulfate module cytokine-selective?

**Frozen 24 Dec, before any HS gene's per-cytokine scores were extracted or inspected.**
Nothing below may be changed once scores are read.

## Disclosure of partial prior sight

Honest statement of what was already seen when this list was written, so a reader can
discount it:

- Fig 5 had already been rendered and viewed. It showed that NDST2, PAPSS1, UXS1,
  UGDH, EXT1, EXT2 and B4GALT7 are among the 25 most extreme non-canonical calls, and
  its columns are the cytokines where those genes were called. Blue (suppressing)
  cells were visible for several of these genes in the IL-2 / IL-15 / IL-7 / IL-21
  region at Rest, and for B4GALT7 and UXS1 near IL-4 / IL-7.
- What was **not** seen, and is not knowable from that figure: the scores themselves,
  the per-axis ranks, any score on the ~60 axes absent from Fig 5's column set, and
  anything about effect size or significance.

The binder list below was built only from the literature, by searching PubMed for each
cytokine's documented heparin / heparan-sulfate binding. It was not adjusted toward
the cytokines visible in Fig 5. IL-2 and IL-7 are on the binder list, and were also
visible in Fig 5; readers should weigh that overlap when judging the result. IL-15 and
IL-21 were visible in Fig 5 and are **not** on the binder list, which is the kind of
disagreement that makes the test informative rather than circular.

## Group B: documented heparin / heparan-sulfate binders

Eleven of the dictionary's 85 scored axes. Each has a primary citation for direct
binding to heparin or heparan sulfate, retrieved from PubMed.

| cytokine | evidence | PMID | DOI |
|---|---|---|---|
| IFN-gamma | HS footprinting; C-terminal basic cluster; one HS chain bridges the IFN-gamma dimer | 7654188 | 10.1042/bj3100497 |
| IL-2 | ELISA; binds heparin, Kd ~0.5 uM; one highly sulfated HS competes | 9417813 | 10.1006/cyto.1997.0246 |
| IL-12 | heparin and HS bind hIL-12 at low micromolar affinity; bioactivity up >6-fold | 28706183 | 10.1038/s41598-017-05382-1 |
| IL-7 | cell-surface HS required for efficient IL-7 binding and response in pro-B cells | 9864155 | (none; Blood 93:140-8) |
| FGF-beta (FGF2) | the canonical HS co-receptor-dependent growth factor; used as the reference heparin-binding control | 9417813 | 10.1006/cyto.1997.0246 |
| Noggin | binds HS S-domains selectively; N-, 6-O- and 2-O-sulfates all contribute | 14645250 | 10.1074/jbc.M310691200 |
| APRIL | binds HS chains of HSPG2; genetic HS ablation abolishes the phenotype | 34433968 | 10.1038/s41586-021-03818-3 |
| VEGF | C-terminal 55-residue heparin-binding domain, solved by NMR | 9634701 | 10.1016/s0969-2126(98)00065-3 |
| IL-8 (CXCL8) | 14 basic residues give strong HS-proteoglycan binding | 35247648 | 10.1016/j.cyto.2022.155828 |
| HGF | heparin-binding site in the N domain (Lys60, Lys62, Arg73), micromolar Kd | 10555961 | 10.1021/bi9908641 |
| IL-34 | binds chondroitin-sulfate chains and syndecan-1; modulates M-CSFR signalling | 25662098 | 10.1016/j.bbamcr.2015.01.023 |

Background reviews used to frame the question, not to classify any single cytokine:
Sarrazin, Lamanna & Esko 2011 (10.1101/cshperspect.a004952); Nugent, Zaia & Spencer
2013 (10.1134/S0006297913070055).

## Group N: the remaining 74 axes

Every other scored axis. **This group is "no documented binding found", not
"demonstrated non-binder".** Absence of a citation is weak evidence. Two consequences,
both accepted in advance:

- Misclassified true binders sitting in N make the test **conservative**: they dilute
  the contrast and bias toward the null.
- A null result therefore cannot be read as "the module is not HS-specific".

Type I interferons (IFN-alpha1, IFN-beta, IFN-epsilon, IFN-omega, IFN-lambda1/2/3) are
in N. No primary binding citation was found for them in this search. This is flagged
because IFN-beta is the strongest axis in the whole benchmark, so if it were a true
binder its placement in N would work against the hypothesis.

IL-15 and IL-21 are in N despite sharing receptor machinery with IL-2 and IL-7, which
are in B. The gamma-chain family is therefore split across both groups. That is
deliberate: the split follows the binding literature, not receptor family.

## The test, fixed now

Unit of analysis is the **axis**, never the gene x axis cell, to avoid pseudo-replication.

1. **Within-axis standardisation, first and mandatory.** For every condition, each
   knockdown's connectivity score is z-scored *across knockdowns within that axis*.
   This removes per-axis signal strength, which is the obvious confound: IFN-beta and
   IFN-gamma carry by far the largest effects in the benchmark, so any statistic on raw
   scores would track axis strength rather than HS binding.
2. **Module statistic.** For each axis and condition, take the mean absolute
   within-axis z over the 7 HS genes present.
3. **Primary test.** Mann-Whitney U on that statistic, group B vs group N, run
   separately per condition. Three tests; report all three with the exact p, and treat
   p < 0.05 in at least two of three as support. No multiple-testing correction beyond
   reporting all three, because the three conditions are the result, not nuisance.
4. **Matched-background control.** 1,000 random gene sets of size 7, drawn matched to
   the HS module on (a) decile of knockdown cell count and (b) decile of mean absolute
   score across axes. The module's B-vs-N effect must exceed the 95th percentile of the
   null distribution of the same effect. This is what separates "HS module" from "any
   strong knockdown".
5. **Internal coherence.** Pairwise Spearman between the 7 genes' 85-axis profiles. The
   result is reported as one of: *coherent* (median rho > 0.5, one effect with
   sevenfold pathway support), *partial*, or *incoherent* (median rho < 0.2, seven
   independent effects). All three are reportable; none is a failure.
6. **Confounding checks**, reported whatever they show: knockdown cell count vs the
   screen-wide distribution; guide knockdown efficiency; sgRNA library position; and
   whether any single donor dominates, via the donorsA/donorsB split.

## Same protocol, TCR module

CD3E, CD3G, ZAP70, VAV1, PTPRC. Steps 1-6 identical. There is **no pre-specified
positive group** for this module, because no cytokine subset is predicted a priori to
depend on TCR signalling the way binders are predicted to depend on HS. The TCR module
is therefore tested only for (a) internal coherence, (b) the matched-background
control, and (c) whether its effect strengthens from Rest to Stim48hr, which is the one
directional prediction worth making: TCR machinery should matter more in stimulated
cells. That directional claim is pre-specified here.

## What would falsify the HS story

- HS module effect no stronger on B than N after within-axis standardisation, in at
  least two conditions; or
- the matched random background reproduces the same B-vs-N gap; or
- the 7 genes' profiles are incoherent AND the effect rests on one gene; or
- cell counts / guide efficiency for the 7 genes differ systematically from background.

Any of these means the module is reported as a probable generic surface-biology
artefact, which is the honest outcome and still worth a paragraph.
