# Drug discovery analytics

**Which synthetic response curves support an IC50 estimate?**

Compound A reached its fitted midpoint at **0.25 µM** and B at **2.14 µM**. C never crossed 50% residual activity in the observed range. Flag C for review instead of assigning an extrapolated potency.

![Which synthetic response curves support an IC50 estimate? Synthetic demonstration.](figure.png)

## Approach

Average three technical wells at each dose within each plate. Fit a bounded four-parameter logistic curve on log concentration and resample six independent plate estimates 3,000 times. Report the median relative IC50 and percentile interval only when every plate brackets 50% activity.

[Executed notebook](walkthrough.ipynb) · [Analysis code](analysis.py) · [Tests](test_analysis.py) · [Input](data.csv) · [Output](results.csv)

## Data and assumptions

Seed 513. One row per compound, plate, concentration and well replicate. dose_uM is positive and activity_pct is residual activity with additive noise. Plate offsets are shared across concentrations. Results are in µM. Blank estimates indicate unresolved curves.

## Reproduce the example

Use Python 3.12 in a virtual environment. Run these commands from the repository root. The script regenerates the example from its source and overwrites the two CSV files and chart.

```bash
python -m pip install -r requirements.txt
python analysis.py
python -m pytest -q test_analysis.py
```

The notebook uses the same functions. Open it with a Jupyter client using that environment. Small numerical differences can occur across platforms.

## Interpretation limits

The bracket check assumes normalized controls. The fitted midpoint lies halfway between model asymptotes. Six plates give coarse bootstrap intervals, and the gate does not diagnose every poor fit.

---

[Jitendra Singh, PhD, MBA](https://github.com/jitendrasinghphd) · AI-assisted portfolio example using synthetic data. No employer, patient or proprietary records.
