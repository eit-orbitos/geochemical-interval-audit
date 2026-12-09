---
title: "Cross-Partition Interval Auditing and Minimum-Edit Localization for Rounded Geochemical Summaries"
author:
  - Toni Mladenovski
  - Mihail Mladenski
date: "9 December 2026"
lang: en-US
bibliography: R08_References.csl.json
reference-section-title: References
link-citations: true
---

**Original Research, revision R08**

Both authors: Independent Researchers, Woodland Park, New Jersey, USA

Corresponding author: Toni Mladenovski, info@eitnetworks.org



# Abstract

Rounded group means constrain a published national arithmetic mean even when the sample-level measurements are unavailable. The study derives exact rational interval bounds, use minimum vertex covers to localize conflicts among published summaries, and examine the consequences for geochemical background sensitivity and elemental ratios. Public soil tables for thallium, uranium, and thorium in North Macedonia provide a case study with 995 reported observations per partition. Under a common arithmetic estimator and nearest rounding, uranium and thorium show isolated national-versus-partition conflicts. Thallium also shows conflicts among partitions, and at least two printed mean cells must change to restore interval feasibility. A two-cell witness attains this minimum. In a hypothetical fixed-concentration example, changing the assumed thallium background crosses the zero boundary of the geoaccumulation index. The thorium-to-uranium ratio envelopes still overlap even though the national and partition concentration rectangles do not. Six computational benchmarks and four figures accompany the analysis. Identifying the source of the reported discrepancies requires access to sample-level measurements and the calculation workbooks.

**Keywords** Interval arithmetic, geochemical summary statistics, data auditing, conflict graphs, rounding, elemental ratios

# 1. Introduction

Regional geochemical surveys publish distributions by geology, region, and sometimes soil type. Sampling and aggregation choices shape the comparisons, as illustrated by northern Honshu and the conterminous United States [@r04; @r10]. European GEMAS work similarly separates applications involving Ce–La–Y, soil pH, and boron as a weathering proxy [@r03; @r06; @r05]. For multielement summaries, factor analysis adds choices about how variables and scales enter the analysis [@r09].

The inputs are Tables 1 and 3–5 of the public Tl and U/Th studies [@r01; @r02]. For each analyte, the published regional, geological, and pedological counts sum to 995 within each partition. The audit retains the printed tokens, including trailing zeros, to preserve cell-specific precision. Equal totals leave open whether the same eligible rows, units, and censoring convention were used. The model assumes that the three classifications partition the same eligible observations, use the same arithmetic estimator, and report values rounded to nearest. The classifications are coupled marginal summaries under this model.

The central contribution is a workflow that checks a shared estimator across concurrently rounded summaries and certifies the smallest permitted class of edits for specific observed conflicts. Sections 2 and 3 relate the workflow to previous methods and define the exact audit. Sections 4 and 5 examine background sensitivity and ratio projection. Section 6 describes reproducibility and source-level attribution, followed by code and data availability, discussion, and conclusions.

# 2. Related work and contribution

## Reporting precision and audit scope

Grouped continuous observations and coarse data provide the statistical setting for interval-valued reports [@r47; @r40]. The GRIM test addresses mean feasibility for integer-valued observations [@r55]. Audits of reported test statistics and studies of data sharing in psychology illustrate the value of distinguishing a computable inconsistency from its cause [@r42; @r43]. Inferential equivalence testing also requires a tolerance specification, but its sampling-based question differs from the deterministic feasibility question here [@r53]. Broader discussions of research credibility and replication motivate transparent reporting of what was checked and what remains unverifiable [@r48; @r49; @r52]. Those studies provide methodological context, and they provide no estimate of the frequency of geochemical reporting errors.

## Detection limits and estimator choice

Historical substitution rules and critiques of default values document why nondetect treatment matters for absolute concentrations [@r38; @r28]. Work on multiple censoring limits, comparison with uncensored observations, and contemporary approaches to nondetects provides alternatives [@r32; @r34; @r36]. Examples from aquifer baselines and exposure studies illustrate how the reporting rule can change the quantity being summarized [@r33; @r39]. When relative structure is important, model-based replacement of rounded zeros and multivariate left-censoring imputation can use information in the underlying observations [@r35; @r31]. The printed summaries alone do not identify which procedure an author applied.

A power transform can define a different estimand [@r30]. The direct inverse transform of a transformed mean is a quasi-arithmetic mean. Retransformation methods for estimating an expectation on the original scale address a separate target [@r29; @r37]. In a table audit, the estimator therefore needs to be established before an empty interval is attributed to transcription.

## Feasibility and localization

Set-membership estimation, interval systems, and set inversion supply precedents for determining which values are consistent with bounded information [@r58; @r59; @r56; @r57]. The common-point criterion used here is the one-dimensional interval case of Helly-type reasoning, within a broader literature on intersections [@r61]. Minimum-change data editing provides precedent for localizing inconsistencies [@r64]. Mixed-integer sensitivity analysis and convex underestimating methods address related questions about feasibility and sensitivity in more general models [@r60; @r65]. The present audit combines a closed-form weighted interval calculation with a graph-based lower bound and explicit feasible edit witnesses for rounded marginal tables. It makes no priority claim over all combinations of these methods.

# 3. Rounded means and minimum-edit localization

## 3.1. Theorem 1 and proof

For a printed mean $m$ with display quantum $q>0$, use the conservative rounding interval $[m-q/2,m+q/2]$. Inclusive endpoints allow either nearest-rounding tie convention and can make the test conservative at a shared endpoint. For partition $k$, let $n_{ki}>0$ be its group counts and $w_{ki}=n_{ki}/N$, with $\sum_i w_{ki}=1$. If $[l_{ki},u_{ki}]$ bounds the unrounded arithmetic mean of group $i$, then the weighted interval is

$$
I_k=\left[\sum_i w_{ki} l_{ki},\;\sum_i w_{ki} u_{ki}\right].
$$

**Theorem 1.** In the summary model, $I_k$ is exactly the attainable weighted interval for that partition. Let $I_0$ denote the national rounding interval and $I_g$ the intersection of the partition intervals. Construct a conflict graph that connects two sources exactly when their intervals are disjoint. With counts, partition definitions, estimator, and display quanta fixed, any repair that changes only printed means must edit a set of sources forming a vertex cover of the conflict graph. The minimum vertex-cover size is a lower bound on the number of edited mean cells.

**Proof.** Positive weights give the interval endpoints. Choosing every group value as $(1-t)l_{ki}+t u_{ki}$ for $0\leq t\leq 1$ attains every intervening aggregate. Each edited mean cell changes at most one source interval under the model. If an edge has neither endpoint edited, its disjoint intervals persist, so joint feasibility remains impossible. A vertex cover is therefore necessary. Its bound is attained only when permitted cell replacements realize a common point for the resulting source intervals.

If $I_g$ is nonempty and disjoint from $I_0$, a representable replacement for the national mean that overlaps $I_g$ proves a one-cell minimum. If $I_g$ is empty and $I_0$ is disjoint from at least two partition intervals, no single cell can repair the conflict. A national edit leaves the group conflict in place, and a group edit leaves at least one unchanged conflict with the national interval. An overlap of all source intervals is a necessary condition for common underlying observations. The summary model omits row-level cross-classification constraints.

## 3.2. Tests 1A and 1B

**Test 1A.** Exhaustive enumeration on the declared synthetic grid reproduced minimum edit ranks 0, 1, 2, and 3. Auxiliary controls check the pooled median enclosure and two monotone-generator cases. With a common strictly monotone generator and a common domain, transform the group bounds, combine the transformed endpoints using the group weights, and invert the result, reversing endpoint order when necessary. This applies to a direct inverse-transformed mean and does not justify pooling different Box–Cox parameters across groups [@r30; @r37].

**Test 1B.** The audit applies the audit to the public Tl and U/Th tables [@r01; @r02]. Figure 1 shows the group and national intervals. All gaps in the table are in mg/kg. The joint gap is the difference between the largest lower endpoint and the smallest upper endpoint when that difference is positive.

| Analyte | Group range (mg/kg) | National range (mg/kg) | Group gap | Joint gap | Min. edits |
|---|---|---|---:|---:|---:|
| Tl | Empty | [0.765, 0.775] | 0.005970 | 0.154452 | 2 |
| U | [2.113618, 2.151809] | [2.45, 2.55] | 0 | 0.298191 | 1 |
| Th | [9.800452, 9.965879] | [10.50, 11.50] | 0 | 0.534121 | 1 |

For U and Th the grouping intervals share a point, while the national interval is disjoint. At the original display quanta, national values of 2.1 mg/kg for U and 10 mg/kg for Th are feasible one-cell witnesses. For Tl the graph has five edges. The only missing edge joins region and geology. Its unique minimum cover comprises the national and pedological sources. Replacing the national value 0.77 by 0.62 and the Vertisol mean 0.60 by 0.63, with $n=319$, yields the exact overlap $[122687/199000,123413/199000]$ mg/kg. This attains the two-cell lower bound.

The public papers associate the counts 43 and 120 with the Mesozoic carbonate and Paleozoic metamorphic rows in opposite order [@r01; @r02]. A hypothetical swap in the Tl calculation makes all four intervals pairwise disjoint, so the graph requires at least three edited cells. After this swap, national 0.62, Vertisol 0.63, and Mesozoic carbonate 0.64 attain the lower bound, yielding $[123/200,123413/199000]$ mg/kg. Figure 2 shows the conflict before and after perturbation. The published inputs are retained in the main analysis. The replacement values are feasibility witnesses, and whether a value should be corrected requires the original workbook.

![Figure 1. National and weighted partition intervals as printed. Each element uses its own concentration axis.](fig1_cross_partition_conflicts.png){width=82%}

![Figure 2. Tl as printed, the hypothetical two-cell witness, and the separate hypothetical count swap.](fig2_tl_minimum_edit_witness.png){width=82%}

# 4. Geochemical background sensitivity

## 4.1. Theorem 2 and proof

A regionwide arithmetic mean describes a collection of samples. Selecting a geochemical background also depends on the sampled medium and the geological and spatial context [@r07]. Enrichment-factor limitations and the GEMAS cadmium risk-assessment application illustrate how background selection and use are distinct decisions [@r08; @r12]. Mineral deposits, weathering products, and organic complexation can shape elemental concentrations and distributions [@r15; @r11; @r13; @r14]. The analysis uses table-derived alternatives to quantify sensitivity under explicit assumptions, without inferring any of these processes from rounded summaries.

**Theorem 2.** Let sample concentration $C>0$, printed scenario $B_p>0$, and candidate background $B_c\in [L,H]$ with $L>0$. Define $I_{\mathrm{geo}}(C;B)=\log_2(C/(1.5B))$. The exact range of the difference is

$$
I_{\mathrm{geo}}(C;B_p)-I_{\mathrm{geo}}(C;B_c)\in[\log_2(L/B_p),\;\log_2(H/B_p)].
$$

A boundary at index level $k$ occurs at $C=1.5B\,2^k$. For $\mathrm{EF}=(C_{\mathrm{target}}/C_{\mathrm{ref}})/(B_{\mathrm{target}}/B_{\mathrm{ref}})$ with positive inputs, the multiplicative difference $\mathrm{EF}_p/\mathrm{EF}_c$ equals $B_{c,\mathrm{target}}/B_{p,\mathrm{target}}$ when the reference background is held fixed.

**Proof.** Subtracting the two logarithms cancels the sample concentration and factor 1.5, leaving $\log_2(B_c/B_p)$. Monotonicity gives the endpoints. Solving $I_{\mathrm{geo}}(C;B)=k$ gives the boundary. For EF, cancelling the shared paired sample measurements and reference baseline leaves the target background ratio. When a reference background changes too, the multiplier also includes $B_{p,\mathrm{ref}}/B_{c,\mathrm{ref}}$.

## 4.2. Tests 2A and 2B

**Test 2A.** Offsets of 0.15, 0.30, and 0.55 mg/kg produced 0, 3, and 8 class changes among nine fixed synthetic sample concentrations, respectively. The code decides classes using exact comparisons against powers of two. The displayed logarithms are numerical evaluations of exact rational arguments.

**Test 2B.** The following scenarios compare each printed national mean as a fixed $B_p$ against candidate backgrounds from the public partitions [@r01; @r02]. Tl has no common group interval, so its scenarios are shown separately.

| Analyte and candidate | Difference in Igeo, printed minus candidate | Candidate zero threshold (mg/kg) | Printed zero threshold (mg/kg) |
|---|---|---|---:|
| Tl, region | [−0.332144, −0.308748] | [0.917480, 0.932480] | 1.155 |
| Tl, geology | [−0.320716, −0.287127] | [0.924776, 0.946560] | 1.155 |
| Tl, pedology | [−0.358580, −0.334754] | [0.900822, 0.915822] | 1.155 |
| U, shared group interval | [−0.242213, −0.216378] | [3.170427, 3.227714] | 3.750 |
| Th, shared group interval | [−0.166583, −0.142435] | [14.700678, 14.948819] | 16.500 |

For example, a hypothetical Tl concentration of 1.00 mg/kg gives $I_{\mathrm{geo}}\approx -0.207893$ using $B_p=0.77$ mg/kg, and values between 0.079234 and 0.150687 over the three candidate scenarios. It therefore moves from the nonpositive class to the next positive class under each of these alternatives. The change is confined to the stated sensitivity scenarios and establishes no classification for an observed site. The outer span $[-0.358580,-0.287127]$ summarizes the differences across separate Tl scenarios, rather than identifying a common background. Computing an absolute site EF would require paired concentrations and a justified reference element and baseline [@r08; @r07].

![Figure 3. Conditional index differences and shifts of the zero boundary. The shaded bands are background scenarios.](fig3_igeo_distortion_curves.png){width=82%}

# 5. Cross-partition elemental ratio envelopes

## 5.1. Compositional context and Theorem 3

Compositional analysis treats relative information through log ratios [@r23]. Principal components, log-ratio distances, and biplots use multivariate structure [@r17; @r18; @r27]. Isometric log ratios and balances define coordinates for that structure, with statistical software supporting transformations of the original observations [@r16; @r24; @r22]. Univariate environmental summaries and robust component methods address different effects of closure and outliers [@r19; @r20]. The choice of analysis can influence geochemical interpretation [@r21]. Related work on proportionality and microbiome compositions illustrates the same need for paired relative information in other domains [@r26; @r25]. The Th/U calculation below projects marginal intervals for aggregate means. It does not estimate an observed sample-level log-ratio distribution.

**Theorem 3.** For $X\in [L_X,U_X]$ and $Y\in [L_Y,U_Y]$ with $L_X\geq0$ and $L_Y>0$, the exact ratio range on the full rectangle is

$$
\mathcal{R}=\left[\frac{L_X}{U_Y},\;\frac{U_X}{L_Y}\right].
$$

It remains an outer envelope for any smaller jointly feasible set. Charnes and Cooper’s follow-up communication on linear-fractional programming provides broader optimization context [@r62].

**Proof.** The ratio is increasing in $X$ and nonincreasing in $Y$. Its extrema on the rectangle lie at opposite corners, and continuity gives every intermediate ratio. Restriction to a subset cannot enlarge the image. Disjoint ratio envelopes exclude a shared ratio under the model. When envelopes overlap, they can still come from distinct concentration pairs.

## 5.2. Tests 3A and 3B

**Test 3A.** A seeded log-normal fixture with 96 paired observations reproduced the arithmetic and geometric results independently under three regroupings. The ratio of arithmetic means was 3.916260. The ratio of geometric means was 3.609868. Pooling with a consistent estimator preserves the relevant aggregate but does not make the two estimands interchangeable.

**Test 3B.** Applying the ratio formula to the U and Th public tables [@r02] gives the following marginal envelopes.

| Summary | Exact outer interval | Decimal outer interval |
|---|---|---|
| National | [70/17, 230/49] | [4.117647, 4.693878] |
| Region | [27137/6293, 198321/42061] | [4.312252, 4.715080] |
| Geology | [190819/43863, 200873/41873] | [4.350341, 4.797196] |
| Pedology | [195029/42821, 208071/40831] | [4.554518, 5.095908] |

The shared outer ratio interval is $[195029/42821,230/49]$, approximately $[4.554518,4.693878]$. Yet the national rectangle is separated from each partition rectangle. A ratio of 4.6 can arise at $(U,Th)=(2.49,11.454)$ in the national rectangle and at $(2.14,9.844)$ in the common group rectangle, in mg/kg. Projection preserves the common slope while discarding the incompatible magnitudes. An aggregate ratio also differs in general from the mean of paired sample ratios. Interpreting the result as a redox or provenance signal would require paired measurements and independent geological evidence [@r21].

![Figure 4. U–Th concentration rectangles and their Th/U projections. A constant-ratio ray can meet separate rectangles.](fig4_thu_ratio_envelopes.png){width=94%}

# 6. Reproduction and source-level attribution

## 6.1. Computational reproduction

Computational reproduction here means rerunning the same inputs with archived code [@r44]. The workflow preserves the extracted tokens, executable, figures, and exact output in line with published guidance on reproducible computation [@r45; @r46; @r51]. FAIR stewardship, sustainable scientific software, and practical data-sharing recommendations provide context for packaging the inputs and outputs [@r41; @r50; @r54].

Run `python benchmark_r07_theorems.py --output ./out` with Python 3.11 or later and matplotlib. The six benchmarks and four figures were reproduced using the supplied Python code. Exact interval endpoints and rational separation gaps are stored as fractions. Index logarithms and figure coordinates use numerical representations. The national-plus-partition intersection for each of the three public analytes and the two earlier Tl perturbations was cross-checked through an independent implementation using exact linear programming in K2 Core V0.1 I1. The benchmark is development evidence.

## 6.2. AI-assisted research support

ChatGPT supported drafting, code development and editorial checks. Claude and Kimi provided preliminary technical critiques of the public-table audit. Numerical results and figures were generated by the accompanying Python benchmark. The exact interval decisions described above were cross-checked in K2. The authors are responsible for the manuscript and its scientific claims.

## 6.3. Source-level attribution

If the measurement tables and workbooks become available, first hash the received files and preserve sample identifiers, units, censoring flags, and stratum labels. Next compare eligible row sets and inspect duplicates, exclusions, and ungrouped samples. Replay the documented arithmetic, median, geometric, or transformed estimator on the same rows. Record the earliest stage at which the published output and the verified reconstruction diverge. Source reconciliation is required before attributing a discrepancy to a cause. Work on model validation and equifinality illustrates why agreement or disagreement with an aggregate constraint does not establish a unique mechanism [@r63; @r66].

# 7. Code and data availability

The source tables are publicly available in the journal articles at [DOI 10.46763/GEOL2539115s](https://doi.org/10.46763/GEOL2539115s) and [DOI 10.3390/min15101063](https://doi.org/10.3390/min15101063) [@r01; @r02]. The accompanying reproducibility package contains the Python program, embedded printed inputs, exact JSON results, figures, K2 cross-check record, and SHA-256 manifest. The analysis uses published summary tables. The original measurement rows and calculation workbooks were unavailable for this study.

# 8. Discussion

## What the audit localizes

The national and partition tables impose restrictions on one scalar, the arithmetic mean of a specified sample population. An empty intersection rules out that canonical mean under the stated reporting model. The minimum-edit witness answers a second question: how many printed mean cells must change to make this particular summary model feasible when counts, membership rules, estimator, and precision stay fixed? A witness does not assign a probability to the cause of the conflict. For example, a one-cell national witness for U or Th indicates that changing the national cell is sufficient to restore overlap. A difference in row eligibility or estimator at the partition level could still account for the published pattern [@r01; @r02]. The Tl result is more restrictive: a national edit alone leaves conflicts among the partitions, so a source check should include the pedological inputs as well as the national calculation. The alternative count assignment changes the minimum under a different input specification, which is why the count records should be resolved before selecting a correction.

The graph bound has a simple characterization for closed intervals. A set of unedited source vertices is independent exactly when its intervals meet pairwise. For intervals on the line, pairwise overlap implies a common point. Thus the largest independent set is the largest number of source intervals covering one point, and the minimum cover size is the number of sources minus this maximum. When there are many sources, a sweep over their endpoint coordinates can compute the bound without enumerating covers, with starts entering the count before evaluating ties and ends removed afterward. A cell-level witness remains necessary. Rounding quanta and the positive group weights constrain the shifts attainable by each permitted cell edit, even after one identifies which source intervals must move. This separates the computationally simple graph bound from the estimation and editing problem that would require further information [@r60; @r64].

## Reporting assumptions and failure cases

Equal totals are a count check, not a membership check. Two tables may each report $N=995$ while assigning different rows to the eligible population after nondetect filtering, exclusion of incomplete strata, or treatment of replicates. Equal membership also does not guarantee a common estimand if a national mean uses area or design weights, a group summary uses sample weights, or the analyte transformation differs between tables. When design weights apply, the relevant partition coefficient is the group's share of total eligible weight, rather than its share of the row count. A comparison using counts in that setting would test the wrong aggregate.

The rounding convention also determines the appropriate enclosure. Nearest rounding gives the symmetric bounds used here. Documented truncation or a known reporting limit can give asymmetric or half-open bounds, and an explicit tie convention can decide cases that touch at an endpoint. An undocumented display convention warrants sensitivity analysis rather than a categorical diagnosis. Censoring complicates the estimator itself, beyond changing the number of printed decimals [@r28; @r32]. A nondetect token should remain linked to its detection limit and documented estimation rule. Reading it as an ordinary rounded value can produce a conflict even when the tables are compatible under the actual estimator.

The partition audit deliberately discards information about which sites belong to which combinations of groups. If the row assignments or the joint stratum memberships become available, each group mean can instead be bounded as a linear constraint on the corresponding site concentrations, using their reported units and censoring bounds where applicable. Simultaneously imposing all groups on the same variables defines a tighter feasibility problem. A scalar overlap can therefore pass the summary screen while a stronger site-level model fails. In the absence of those cross-classification data, arithmetic compatibility is properly reported as a necessary check.

## Interpretation in geochemical practice

The background calculation isolates the sensitivity of an index to the choice of $B$, holding $C$ fixed. It is relevant to screening workflows because a small change of scale can matter for measurements close to a class boundary. A background chosen for geochemical interpretation requires evidence about the material and spatial domain to which it applies [@r07; @r08]. In the Tl example, the alternatives are three conditional ranges derived from the displayed tables. Their intersection is empty, and the example at 1.00 mg/kg illustrates a possible boundary crossing under substitution of these scenarios. Its role is to identify a downstream decision that should be revisited if the source workbook changes the baseline, rather than estimate how many sites would change class.

In parallel, the Th/U result shows that a joint concentration check and a ratio comparison convey different information. Projection onto an elemental ratio removes magnitude, so distinct national and grouped rectangles can yield the same ratio. Inspecting the component estimates before ecological or geological interpretation preserves the information that was discarded by taking the ratio. Further interpretation requires paired measurements, a defined estimand, and evidence about sampling and lithological context [@r21; @r23].

# 9. Conclusion

The interval audit separated two kinds of conflict in the public tables. U and Th groupings shared intervals that excluded the national summaries. The Tl groupings also conflicted with one another, and a two-cell witness attained the minimum edit count under fixed metadata. Background sensitivity and ratio projection describe downstream consequences of these assumptions. Source attribution, site classification, and process interpretation require independent evidence about measurements and baselines.

# Statements and declarations

**Funding.** The authors report no external funding.

**Competing interests.** The authors declare no competing interests.

**Author contributions.** Toni Mladenovski and Mihail Mladenski developed and reviewed the manuscript. EIT Networks LLC provided technical support for reproducibility.

# References

::: {#refs}
:::
