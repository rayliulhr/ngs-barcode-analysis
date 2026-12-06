import numpy as np
import pandas as pd
import pytest
from scipy import stats

from bcscreen.enrich import EnrichmentConfig, bh_fdr, enrichment, replicate_lfc
from bcscreen.qc import coverage_stats, gini, jackpots, ratio_90_10


def test_bh_matches_scipy():
    rng = np.random.default_rng(0)
    p = rng.random(200) ** 2
    assert np.allclose(bh_fdr(p), stats.false_discovery_control(p))
    q = bh_fdr(np.array([0.01, np.nan, 0.04]))
    assert np.isnan(q[1]) and np.allclose(q[[0, 2]], [0.02, 0.04])


def test_gini_and_skew():
    assert gini(np.ones(100)) == pytest.approx(0.0)
    assert gini([0] * 9 + [5]) == pytest.approx(0.9)
    assert ratio_90_10(np.arange(1, 101)) == pytest.approx(np.percentile(np.arange(1, 101), 90) / np.percentile(np.arange(1, 101), 10))
    assert ratio_90_10([0, 0, 0, 5]) == np.inf
    cs = coverage_stats(pd.Series([0, 1, 10, 100]))
    assert cs["frac_ge_1"] == 0.75 and cs["frac_ge_10"] == 0.5 and cs["frac_ge_100"] == 0.25


def test_jackpot_flag():
    reads = pd.Series({"a": 300, "b": 300, "c": 20})
    top = pd.Series({"a": 200, "b": 10, "c": 15})
    mol = pd.Series({"a": 40, "b": 60, "c": 2})
    j = jackpots(reads, top, mol, min_reads=50, min_share=0.3)
    assert list(j.index) == ["a"]


def _counts(rng, n=2000, n_ctrl=200, depth=200.0, s_rep=0.0):
    true = np.zeros(n)
    true[n_ctrl:n_ctrl + 100] = 2.0
    true[n_ctrl + 100:n_ctrl + 200] = -2.0
    ab = rng.lognormal(0, 0.5, n)
    cols = {}
    for r in (1, 2):
        cols[f"pre{r}"] = rng.poisson(depth * ab * 2 ** rng.normal(0, s_rep, n))
        cols[f"post{r}"] = rng.poisson(depth * ab * 2 ** (true + rng.normal(0, s_rep, n)))
    ctrl = pd.Series(np.arange(n) < n_ctrl)
    return pd.DataFrame(cols), ctrl, true


def test_enrichment_recovers_known_effects():
    rng = np.random.default_rng(3)
    counts, ctrl, true = _counts(rng)
    tab, info = enrichment(counts, [("pre1", "post1"), ("pre2", "post2")], ctrl, EnrichmentConfig())
    eff = true != 0
    assert np.abs(tab.loc[eff, "lfc"] - true[eff]).median() < 0.1
    assert tab.loc[eff, "hit"].mean() > 0.95
    assert tab.loc[~eff, "hit"].mean() < 0.01
    # with pure Poisson noise the null p-values should be close to uniform
    assert 0.03 < (tab.loc[~eff, "p"] < 0.05).mean() < 0.08
    assert info["replicate_correlation"][0]["pearson"] > 0.8


def test_overdispersion_estimated_from_controls():
    rng = np.random.default_rng(4)
    counts, ctrl, true = _counts(rng, n_ctrl=400, depth=2000.0, s_rep=0.3)
    lfc, var, s0_sq = replicate_lfc(counts["pre1"], counts["post1"], ctrl, 0.5)
    # replicate noise in pre and post, each SD 0.3 log2 -> extra SD about 0.42
    assert np.sqrt(s0_sq) == pytest.approx(0.3 * np.sqrt(2), rel=0.2)
    tab, _ = enrichment(counts, [("pre1", "post1"), ("pre2", "post2")], ctrl)
    nulls = true == 0
    # without the s0 term ~40% of nulls would have p < 0.05; with it the rate stays near nominal
    assert (tab.loc[nulls, "p"] < 0.05).mean() < 0.1


def test_low_coverage_not_tested():
    counts = pd.DataFrame({"pre": [0, 5, 100, 100], "post": [50, 5, 100, 400]})
    tab, _ = enrichment(counts, [("pre", "post")], pd.Series([False, False, True, False]),
                        EnrichmentConfig(min_input_count=10))
    assert tab["low_coverage"].tolist() == [True, True, False, False]
    assert tab["p"].isna().tolist() == [True, True, False, False]
    assert not tab.loc[0, "hit"]
