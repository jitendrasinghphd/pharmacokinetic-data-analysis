# Pharmacokinetic Data Analysis

**How much exposure occurs by hour two?**

Across six subjects, the first 1.75 hours of observation accounted for **55–67%** of measured exposure. The subject with the highest observed concentration did not have the largest area under the curve.

![How much exposure occurs by hour two?](figure.png)

[Notebook](walkthrough.ipynb) · [Analysis](analysis.py) · [Tests](test_analysis.py) · [Input](data.csv) · [Results](results.csv)

## Study Data

[R datasets / Indometh](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/Indometh.html) via [Rdatasets](https://github.com/vincentarelbundock/Rdatasets/blob/master/csv/datasets/Indometh.csv). The rownames column is the export index. Six subjects with 11 measurements each. Time in hours and plasma concentration in µg/mL.

## Method

Sort each profile by time. Integrate concentration using linear trapezoids between 0.25 and 8 hours and again through hour two. Divide each early integral by the corresponding observed total.

## Interpretation

The initial peak may precede the first sample. This analysis estimates neither total exposure to infinity nor clearance.

## Reproduce the analysis

Use Python 3.12 in a virtual environment from the repository root. The included data are sufficient to regenerate results.csv and figure.png.

```bash
python -m pip install -r requirements.txt
python analysis.py
python -m pytest -q test_analysis.py
```

The executed notebook uses the same analysis. Small numerical differences can occur across platforms.

---

[Jitendra Singh, PhD, MBA](https://github.com/jitendrasinghphd) · AI-assisted portfolio analysis of published material.
