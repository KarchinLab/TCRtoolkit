"""Tests for the depth-normalised diversity in repertoire_metrics.py.

The point of rarefaction here is one claim: two samples drawn from the same underlying
repertoire but sequenced to different depths must come out with the same diversity. The
observed metrics do not satisfy that - which is why the QC report was reporting a
richness/depth correlation of 0.97 - so that is what these tests check.
"""

import importlib.util
import os

import numpy as np
import pytest

BIN = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("rm", os.path.join(BIN, "repertoire_metrics.py"))
rm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rm)


def a_repertoire(n_clones=4000, seed=11):
    """A long-tailed clone-size distribution, the shape a real repertoire has."""
    rng = np.random.default_rng(seed)
    counts = rng.zipf(1.5, n_clones)
    return counts[counts < 100000].astype(np.int64)


def sequenced_to(truth, depth, seed=0):
    """What that repertoire looks like sampled to `depth` receptors."""
    rng = np.random.default_rng(seed)
    drawn = rng.multivariate_hypergeometric(truth, min(depth, int(truth.sum())))
    return drawn[drawn > 0]


# ── expected_richness ────────────────────────────────────────────────────────

def test_expected_richness_at_full_depth_is_the_observed_count():
    counts = a_repertoire()
    assert rm.expected_richness(counts, int(counts.sum())) == pytest.approx(len(counts))


def test_expected_richness_beyond_full_depth_does_not_exceed_the_observed_count():
    counts = a_repertoire()
    assert rm.expected_richness(counts, int(counts.sum()) * 10) == pytest.approx(len(counts))


def test_expected_richness_increases_with_depth():
    counts = a_repertoire()
    values = [rm.expected_richness(counts, d) for d in (10, 100, 1000, 10000, 100000)]
    assert all(b > a for a, b in zip(values, values[1:]))


def test_expected_richness_matches_simulation():
    """The analytic expectation must agree with actually drawing the subsample."""
    counts = a_repertoire(n_clones=2000, seed=3)
    depth = 5000
    rng = np.random.default_rng(99)
    simulated = np.mean([
        np.count_nonzero(rng.multivariate_hypergeometric(counts, depth)) for _ in range(40)
    ])
    assert rm.expected_richness(counts, depth) == pytest.approx(simulated, rel=0.02)


def test_expected_richness_of_a_single_clone_is_one():
    assert rm.expected_richness(np.array([500]), 10) == pytest.approx(1.0)


def test_expected_richness_handles_empty_and_zero_depth():
    assert np.isnan(rm.expected_richness(np.array([]), 100))
    assert np.isnan(rm.expected_richness(np.array([5, 3]), 0))


# ── the claim rarefaction exists to support ──────────────────────────────────

def test_rarefaction_removes_the_depth_driven_richness_gap():
    """Identical biology, five sequencing depths: observed richness spreads many-fold,
    rarefied richness must not."""
    truth = a_repertoire(n_clones=20000, seed=5)
    depths = [8000, 30000, 120000, 400000]
    samples = [sequenced_to(truth, d, seed=d) for d in depths]

    target = rm.choose_depth([int(s.sum()) for s in samples])
    observed = [rm.diversity(s)["num_clones"] for s in samples]
    results = [rm.rarefied_diversity(s, target, reps=10) for s in samples]

    assert max(observed) / min(observed) > 3, "test is not exercising a depth difference"

    # Only the samples actually held to the common depth are comparable. A sample
    # shallower than `target` keeps its observed value and says so (rarefied=False), and
    # it is the caller's job to exclude it - which is the whole reason for the flag.
    held = [r["rare_richness"] for r in results if r["rarefied"]]
    assert len(held) >= 2
    assert max(held) / min(held) < 1.05

    below = [r for r in results if not r["rarefied"]]
    assert all(r["rare_richness"] < min(held) for r in below), \
        "an unrarefied shallow sample should look less rich, not more"


def test_rarefied_shannon_is_stable_across_depths():
    truth = a_repertoire(n_clones=20000, seed=5)
    samples = [sequenced_to(truth, d, seed=d) for d in (30000, 400000)]
    target = rm.choose_depth([int(s.sum()) for s in samples])
    values = [rm.rarefied_diversity(s, target, reps=10)["rare_shannon_entropy"] for s in samples]
    assert values[0] == pytest.approx(values[1], rel=0.05)


# ── behaviour at the edges ───────────────────────────────────────────────────

def test_a_sample_below_the_depth_is_flagged_not_dropped():
    counts = np.array([5, 3, 2, 1])
    out = rm.rarefied_diversity(counts, depth=1000, reps=5)
    assert out["rarefied"] is False
    assert out["rare_richness"] == pytest.approx(4)          # its observed value, carried over
    assert out["rare_depth"] == 1000


def test_rarefaction_is_reproducible():
    counts = a_repertoire(seed=2)
    first = rm.rarefied_diversity(counts, 5000, reps=5)
    second = rm.rarefied_diversity(counts, 5000, reps=5)
    assert first == second


def test_every_declared_column_is_returned():
    out = rm.rarefied_diversity(a_repertoire(), 5000, reps=3)
    assert set(out) == set(rm.RAREFIED_COLS)


def test_empty_repertoire_returns_all_columns():
    out = rm.rarefied_diversity(np.array([]), 5000)
    assert set(out) == set(rm.RAREFIED_COLS)
    assert out["rarefied"] is False


# ── choose_depth ─────────────────────────────────────────────────────────────

def test_choose_depth_respects_an_explicit_request():
    assert rm.choose_depth([100, 1000, 10000], requested=777) == 777


def test_choose_depth_keeps_most_of_the_cohort_when_one_sample_is_tiny():
    """The 10th percentile, not the minimum: one shallow sample must not force every
    other sample down to its depth."""
    totals = [50] + [20000] * 20
    assert rm.choose_depth(totals) > 1000


def test_choose_depth_never_goes_below_the_floor():
    assert rm.choose_depth([5, 7, 9]) == 100


def test_choose_depth_of_nothing_is_zero():
    assert rm.choose_depth([]) == 0
    assert rm.choose_depth([0, 0]) == 0
