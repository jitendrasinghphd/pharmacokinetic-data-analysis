import pytest
from analysis import *

x = pd.read_csv("data.csv")
r = pd.read_csv("results.csv")


def test_0():
    assert exposure([0, 1, 2], [0, 2, 0]) == 2


def test_1():
    with pytest.raises(ValueError):
        exposure([1, 1], [2, 3])


def test_2():
    assert (r.early_auc < r.auc).all() and len(r) == 6
