import numpy as np

from gwas2atlas import abf


def test_pips_sum_to_one_and_peak_at_the_strongest_variant():
    z = np.array([1.0, 2.0, 9.0, 3.0, 0.5])
    pips = abf.abf_pips(z * 0.01, np.full(5, 0.01))
    assert np.isclose(pips.sum(), 1.0)
    assert pips.argmax() == 2 and pips[2] > 0.99


def test_matches_the_closed_form_for_two_variants():
    se, w = 0.02, 0.2**2
    r = w / (w + se**2)
    z = np.array([4.0, 5.0])
    expected = 1 / (1 + np.exp(0.5 * r * (z[0] ** 2 - z[1] ** 2)))
    assert np.isclose(abf.abf_pips(z * se, np.full(2, se))[1], expected)


def test_credible_set_is_the_smallest_that_reaches_coverage():
    pips = np.array([0.05, 0.6, 0.3, 0.05])
    assert abf.credible_set(pips, 0.95).sum() == 3
    assert abf.credible_set(pips, 0.5).tolist() == [False, True, False, False]
