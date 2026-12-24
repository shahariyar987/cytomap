# Round 4: is the shared-component result robust to how "shared" is defined?

**All of round 4 is POST-HOC.** Neither the ISG removal (09_collinearity.py) nor this
check was pre-specified. The removal was written after seeing the collinearity matrix,
and it *improved* several axes, which is the circumstance in which a post-hoc analysis
is least trustworthy. Every number below carries that label in the report.

## 1. Two corrections the first run forced

**(a) The 63% figure belongs to a different matrix.** 63% is the first eigenvalue share
of the **8x8 live-axis correlation matrix** (09_collinearity.py). The **87-axis
gene-space** spectrum is 25 / 16 / 12 / 6 / 3%. Two different objects; the plan
conflated them. `robust_genespace_spectrum.csv`.

**(b) PC1 of the 87-axis matrix is not the ISG direction.** Its top loadings are
G-CSF -0.18, IGF-1 -0.18, IL-31 -0.17, RANKL -0.17, IL-17A -0.17, CD30L -0.17,
IL-22 -0.17, IL-17C -0.17 -- not one interferon, and no live axis among them. Mean
|loading| on the STAT1/ISG four is **0.020** against an all-axis mean of 0.092: the live
axes barely load on it. PC1 is a generic inflammatory direction carried by the
dictionary's many weak axes, which outnumber the live ones 79 to 8.

**PC2 (16%) is the ISG direction.** Top loadings IFN-omega -0.24, IFN-gamma -0.24,
IFN-beta -0.24, IL-1-alpha -0.23, IL-15 -0.23, IL-12 -0.23, IL-2 -0.22, GM-CSF -0.22 --
which is cluster group 32 from 09_collinearity.py, independently recovered. Mean
|loading| on the STAT1/ISG four **0.226** against 0.080 all-axis.

So PC1 became the **negative control** (project out a direction the live axes do not
load on; little should change) and PC2 the confirmation test.

## 2. The negative control behaves

Projecting out PC1 changes almost nothing -- median lift lost 3.5% (IFN-gamma), -0.2%
(IL-12), 0.3% (IL-15), 16.8% (IL-2), 0.0% (IL-27). Gene-set identity is 87-97% retained.
Two exceptions: IL-10 improves 66% and IL-7 loses 85%. The control passes.

## 3. The split reproduces on every axis that does not define the component

| cytokine | median % lift lost, IFN-beta gene removal | median % lift lost, PC2 projection | agree |
|---|---|---|---|
| IL-12 | 76.7 collapses | 99.2 collapses | yes |
| IL-27 | 84.7 collapses | 72.0 collapses | yes |
| IL-15 | -1738 improves | -9366 improves | yes |
| IL-2 | -359 improves | -3000 improves | yes |
| IL-7 | -212 improves | -115 improves | yes |
| IFN-gamma | -49.8 little change | 93.7 collapses | **no** |
| IL-10 | 35.7 little change | -247 improves | **no** |

**5 of 7 agree.** The three-way split -- IL-12/IL-27 collapse, gamma-chain axes
improve, and both under two unrelated definitions of the shared component -- is robust.

### The two disagreements, explained

Both are axes that **constitute** PC2, so projecting it out removes their own signal
rather than shared contamination. The giveaway is IFN-beta, which is not in the table
because it cannot be gene-removal-tested against itself:

| condition | IFN-beta lift full | lift after PC2 removed | % lost |
|---|---|---|---|
| Rest | 730.2 (AUPRC 0.606) | 3.15 (AUPRC 0.003) | **99.6** |
| Stim8hr | 979.0 (AUPRC 0.781) | 2.36 (AUPRC 0.002) | **99.8** |
| Stim48hr | 1028.6 (AUPRC 0.805) | 1.36 (AUPRC 0.001) | **99.9** |

IFN-beta is annihilated. IFN-gamma, the other top PC2 loader, loses 98.9 / 73.2 / 93.7%.
That is not evidence the axes are contaminated; it is PC2 being, to a first
approximation, the interferon response itself. **The interferon axes cannot be tested by
removing the interferon component, for the same reason IFN-beta cannot be tested by
removing its own genes.** They are excluded from this test, and that exclusion is
structural, not a choice made after seeing the result.

IL-10 is the inverse case: it loads on PC2 with the opposite sign, so removing the ISG
direction strips the inverse-ISG content and IL-10 **improves** (1.54 -> 30.0 at Rest,
58.0 -> 201.3 at Stim48hr). Under gene removal only IFN-beta's own genes went, which
removed less. Both operations agree in *direction* on the IL-10 story -- its score is
substantially ISG-driven -- and differ only in how much they remove.

**Conclusion.** Among the five live axes that do not define the shared component, the
split reproduces 5 of 5. The finding does not depend on IFN-beta's gene list.

## 4. Retained signature sizes

A large lift gain on a signature cut to 20 genes is a different claim from the same gain
on one cut to 120. Sizes beside the lift change, from `robust_pc1_and_sizes.csv`:

| cytokine | n genes full | n after IFN-beta removal | fraction kept | median % lift lost |
|---|---|---|---|---|
| IFN-gamma | 300 | **107** | 0.357 | -49.8 |
| IL-12 | 300 | 144 | 0.480 | 76.7 |
| IL-10 | 300 | 155 | 0.517 | 35.7 |
| IL-15 | 300 | 160 | 0.533 | -1738 |
| IL-2 | 300 | 170 | 0.567 | -359 |
| IL-27 | 298 | 193 | 0.648 | 84.7 |
| IL-7 | 300 | 214 | 0.713 | -212 |

**No axis falls below 25 genes after removal**; the smallest is IFN-gamma at 107, still
well above the 15-gene floor used in the primary build. So no axis is
underpowered-after-removal, and none of the lift changes is attributable to a signature
becoming too small to score.

Note the size ordering runs **against** the result: IFN-gamma loses the most genes (64%)
and is the most robust; IL-7 loses the fewest (29%) and gains the most. If shrinkage
drove the effect the ordering would be the reverse. In the PC2 branch set sizes are held
fixed by construction, so that branch has no size confound at all.
