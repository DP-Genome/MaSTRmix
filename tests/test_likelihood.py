"""The forward model: dose, then stutter, then counts."""

import math

import pytest

from mixmastr.likelihood import LocusModel, transfer
from mixmastr.stutter import LocusStutter

STUTTER = LocusStutter(0.10, 0.05, 0.0, 0.0, 9)


def ident(ce, snp=".", allele=None):
    return (snp, "AGATn", allele or f"[AGAT]{int(ce)}", float(ce))


def test_transfer_is_a_probability_distribution():
    spread = transfer(ident(15), STUTTER)
    assert sum(spread.values()) == pytest.approx(1.0)
    assert spread[ident(15)] == pytest.approx(0.85)  # survives
    assert spread[ident(14)] == pytest.approx(0.10)  # n-1
    assert spread[ident(16)] == pytest.approx(0.05)  # n+1


def test_stutter_keeps_its_haplotype_and_block_pattern():
    # a molecule can only be seen on its own branch
    spread = transfer(ident(15, snp="A"), STUTTER)
    assert all(key[0] == "A" and key[1] == "AGATn" for key in spread)


def test_a_compound_repeat_spreads_its_stutter_over_both_products():
    parent = (".", "AGATn_AGACn", "[AGAT]11_[AGAC]6", 17.0)
    spread = transfer(parent, STUTTER)
    assert sum(spread.values()) == pytest.approx(1.0)
    # 0.10 of n-1 stutter split 11:6 between losing an AGAT and losing an AGAC
    assert spread[(".", "AGATn_AGACn", "[AGAT]10_[AGAC]6", 16.0)] == pytest.approx(0.10 * 11 / 17)
    assert spread[(".", "AGATn_AGACn", "[AGAT]11_[AGAC]5", 16.0)] == pytest.approx(0.10 * 6 / 17)


def test_the_fit_prefers_the_genotype_that_explains_the_stutter():
    # one homozygous allele at 15 plus its stutter. calling 14 a second real allele should score
    # worse, because then nothing accounts for the 15 peak losing 15% of its molecules.
    observed = {ident(15): 850.0, ident(14): 100.0, ident(16): 50.0}
    candidates = [ident(15), ident(14)]
    m = LocusModel(observed, candidates, STUTTER)
    homozygous_15 = m.loglik([1.0, 0.0])
    het_15_14 = m.loglik([0.5, 0.5])
    assert homozygous_15 > het_15_14


def test_depth_changes_the_evidence_but_shares_alone_do_not():
    # same shares at two depths: same direction, but weaker when there are fewer reads. a sum
    # of squares gives the identical answer to both.
    def gap(scale):
        observed = {ident(15): 850.0 * scale, ident(14): 100.0 * scale, ident(16): 50.0 * scale}
        m = LocusModel(observed, [ident(15), ident(14)], STUTTER)
        return m.loglik([1.0, 0.0]) - m.loglik([0.5, 0.5])

    deep, shallow = gap(10.0), gap(0.1)
    assert deep > shallow > 0
    assert deep / shallow == pytest.approx(100.0, rel=0.01)  # evidence scales with reads


def test_background_keeps_an_unexplained_read_finite():
    # an identity no candidate can reach must not make the whole split impossible
    observed = {ident(15): 900.0, ident(30): 5.0}
    m = LocusModel(observed, [ident(15)], STUTTER)
    assert math.isfinite(m.loglik([1.0]))


def test_overdispersion_makes_the_model_less_certain():
    # the dirichlet-multinomial should separate two hypotheses less sharply than a multinomial
    observed = {ident(15): 850.0, ident(14): 100.0, ident(16): 50.0}
    m = LocusModel(observed, [ident(15), ident(14)], STUTTER)
    tight = m.loglik([1.0, 0.0]) - m.loglik([0.5, 0.5])
    loose = m.loglik([1.0, 0.0], concentration=200.0) - m.loglik([0.5, 0.5], concentration=200.0)
    assert 0 < loose < tight


def test_expected_proportions_sum_to_one():
    observed = {ident(15): 850.0, ident(14): 100.0, ident(16): 50.0}
    m = LocusModel(observed, [ident(15), ident(14)], STUTTER)
    assert sum(m.expected([0.5, 0.5])) == pytest.approx(1.0)
