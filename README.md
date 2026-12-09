# Cross-partition interval auditing in geochemistry

**R08 preprint** by Toni Mladenovski and Mihail Mladenski.
Technical reproducibility support from EIT Networks LLC.

The paper derives exact interval bounds for rounded and weighted summary
statistics, characterizes conflicts with an interval graph, and checks
background sensitivity and elemental-ratio envelopes on public Tl, U and Th
tables. The synthetic edit witnesses are feasibility examples under stated
assumptions. Establishing a correction requires the source workbook.

- [R08 preprint PDF](R08_Preprint.pdf)
- [Manuscript source](R08_Submission.md)
- [Python benchmark](benchmark_r07_theorems.py)
- [Exact results](R07_Exact_Results.json)
- [Bibliography](R08_Clean_References.json)
- [License and source attribution](LICENSES.md)

Run with Python 3.11 or newer and matplotlib in this directory.

    python benchmark_r07_theorems.py --output ./out

The R07-named benchmark reproduces the exact JSON and generates four figures.
R08 extends the manuscript and its reporting declarations while retaining the
same benchmark and public inputs.
