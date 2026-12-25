from analysis import *


def test_midpoint():
    assert np.isclose(curve(-1, 0, 100, -1, 1), 50)


def test_bracketing():
    d = simulate()
    assert np.isnan(estimate(d[d.compound == "C"]))
    assert 0.12 < estimate(d[d.compound == "A"]) < 0.5


def test_well_duplication():
    d = simulate().query('compound=="B"')
    assert np.isclose(estimate(d), estimate(pd.concat([d, d])))
