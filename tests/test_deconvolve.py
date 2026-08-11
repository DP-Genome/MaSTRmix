import pytest

from mastrmix.deconvolution.deconvolve import (
    _pinned,
    _reason,
    _zygosity,
    assignments,
    called_identities,
    candidate_alleles,
    deconvolve,
    possibilities,
)
from mastrmix.io import Sample
from mastrmix.sample_analysis.stutter import LocusStutter, StutterModel
from tests.conftest import default_config


def build(atoms):
    # atoms: {locus: [(snp, structure, ce, reads), ...]}. every row is meant to survive the
    # stutter peel as its own atom: same-CE rows sit in different (snp, class) branches, and
    # same-branch rows are >= 2 apart or too deep to pass for a neighbour's stutter.
    model = StutterModel({name: LocusStutter(0.08, 0.04, 0.0, 0.0, 9) for name in atoms})
    mol, depth = {}, {}
    for name, rows in atoms.items():
        mol[name] = [(snp, k, a, float(ce), n) for snp, k, a, ce, n in rows]
        depth[name] = sum(n for *_rest, n in rows)
    return Sample("test", mol, depth, set()), model


def test_two_het_contributors():
    # phi=0.75: major 15/17 at 0.375 each, minor 12/14 at 0.125 each. the dosage fit hands the
    # big peaks to the major and the small ones to the minor.
    sample, model = build(
        {
            "AUT0": [
                (".", "AGATn", "[AGAT]15", 15, 375),
                (".", "AGATn", "[AGAT]17", 17, 375),
                (".", "AGATn", "[AGAT]12", 12, 125),
                (".", "AGATn", "[AGAT]14", 14, 125),
            ]
        }
    )
    major, minor, major_method, minor_method = deconvolve(sample, model, default_config(), 0.75)
    assert major["AUT0"] == [15.0, 17.0]
    assert minor["AUT0"] == [12.0, 14.0]
    assert major_method["AUT0"] == "resolved"
    assert minor_method["AUT0"] == "resolved"


def test_shared_allele_recovered_by_dosage():
    # major 16/19, minor 14/16 - the 16 is shared, so its atom carries a copy from both people.
    # at phi=0.75 the 16 atom sits at 0.375 (major) + 0.125 (minor) = 0.5, and the dosage fit
    # splits it out instead of leaving the minor's 16 hidden under the major.
    sample, model = build(
        {
            "AUT0": [
                (".", "AGATn", "[AGAT]16", 16, 500),
                (".", "AGATn", "[AGAT]19", 19, 375),
                (".", "AGATn", "[AGAT]14", 14, 125),
            ]
        }
    )
    major, minor, _major_method, minor_method = deconvolve(sample, model, default_config(), 0.75)
    assert major["AUT0"] == [16.0, 19.0]
    assert minor["AUT0"] == [14.0, 16.0]  # the shared 16 is recovered into the minor
    assert minor_method["AUT0"] == "resolved"  # and the depth pins it uniquely


def test_separated_by_snp_at_the_same_length():
    # both people are length 13 but on different flank bases - two atoms, same CE, different SNP.
    # the fit still separates them because it works on the atoms, not on the pooled length.
    sample, model = build(
        {"AUT0": [("A", "AGATn", "[AGAT]13", 13, 750), ("T", "AGATn", "[AGAT]13", 13, 250)]}
    )
    major, minor, _mm, _nm = deconvolve(sample, model, default_config(), 0.75)
    assert major["AUT0"] == [13.0, 13.0]  # major homozygous 13 on the A haplotype
    assert minor["AUT0"] == [13.0, 13.0]  # minor homozygous 13 on the T haplotype


def test_candidates_are_the_top_atoms_by_depth():
    sample, model = build(
        {
            "AUT0": [
                (".", "AGATn", "[AGAT]12", 12, 500),
                ("A", "AGATn", "[AGAT]12", 12, 300),
                (".", "AGATn", "[AGAT]20", 20, 100),
            ]
        }
    )
    cands = candidate_alleles(sample, model, default_config(), "AUT0")
    assert cands[0][0] == (".", "AGATn", "[AGAT]12", 12.0)  # biggest first, full identity
    assert cands[0][1] > cands[1][1] > cands[2][1]


def test_possibilities_lists_a_minor_tie():
    # depths put the minor exactly between homozygous 13/13 and the shared 13/15, so both fit
    # equally well and should be listed rather than one being forced.
    sample, model = build(
        {"AUT0": [(".", "AGATn", "[AGAT]15", 15, 812), (".", "AGATn", "[AGAT]13", 13, 188)]}
    )
    major, _minor, major_method, minor_method = deconvolve(sample, model, default_config(), 0.75)
    assert major["AUT0"] == [15.0, 15.0]
    assert major_method["AUT0"] == "resolved"  # the major is clear
    assert minor_method["AUT0"] == "unresolved"  # the minor is the near-tie
    rows = possibilities(sample, model, default_config(), 0.75, major)
    reasons = {genotype: reason for who, genotype, reason in rows.get("AUT0", []) if who == "minor"}
    assert reasons.get((13.0, 13.0)) == "homozygous minor"
    assert reasons.get((13.0, 15.0)) == "heterozygous, one allele under major"  # 15 is the major's


def test_candidate_shares_sum_to_one():
    # the fit compares these against predicted shares adding to 1, so anything less is error
    # before the fit even starts. max_candidates=2 forces a discarded tail - with nothing cut
    # the kept and full totals agree and dividing by either would pass.
    sample, model = build(
        {
            "AUT0": [
                (".", "AGATn", "[AGAT]15", 15, 1000),
                (".", "AGATn", "[AGAT]12", 12, 250),
                (".", "AGATn", "[AGAT]20", 20, 300),
            ]
        }
    )
    cands = candidate_alleles(sample, model, default_config(max_candidates=2), "AUT0")
    assert [identity[3] for identity, _share in cands] == [15.0, 20.0]  # only the top two survive
    assert sum(share for _identity, share in cands) == pytest.approx(1.0)


def test_y_locus_gives_no_allele_to_a_female_contributor():
    # a woman has no Y. this used to hand both contributors a copy of the man's haplotype, so
    # minor_profile.tsv had her down as a homozygous Y carrier.
    sample, model = build({"DYS391": [(".", "AGATn", "[AGAT]11", 11, 1000)]})

    two_men = deconvolve(sample, model, default_config(), 0.75, n_males=2, n_females=0)
    assert two_men[0]["DYS391"] == [11.0] and two_men[1]["DYS391"] == [11.0]
    assert two_men[2]["DYS391"] == "resolved" and two_men[3]["DYS391"] == "resolved"

    # one man and one woman: only one of them has the Y and one locus can't say which, so
    # neither comes out resolved instead of both being given the allele
    mixed = deconvolve(sample, model, default_config(), 0.75, n_males=1, n_females=1)
    assert mixed[2]["DYS391"] == "unresolved"
    assert mixed[3]["DYS391"] == "unresolved"

    # no man at all means there is nothing to call here
    no_men = deconvolve(sample, model, default_config(), 0.75, n_males=0, n_females=2)
    assert "DYS391" not in no_men[0]


def test_the_not_applicable_status_is_never_reached():
    # pins current behaviour: the case surfaces as a possibilities reason under "unresolved",
    # never as its own status; _ploidy_options carries the why
    sample, model = build({"DYS391": [(".", "AGATn", "[AGAT]11", 11, 1000)]})
    config = default_config()
    major, _minor, major_method, minor_method = deconvolve(
        sample, model, config, 0.75, n_males=1, n_females=1
    )
    assert major_method["DYS391"] == "unresolved"
    assert minor_method["DYS391"] == "unresolved"
    rows = possibilities(sample, model, config, 0.75, major, n_males=1, n_females=1)["DYS391"]
    assert ("major", (), "no chromosome at this locus") in rows
    assert ("minor", (), "no chromosome at this locus") in rows
    assert ("major", (11.0,), "haploid") in rows  # the tied real alternative


def test_reason_labels():
    # every branch of _reason and _zygosity, so the reason column in possibilities.tsv stays
    # meaningful for minor and major rows alike
    assert _reason((13.0, 13.0), [15.0, 15.0]) == "homozygous minor"
    assert _reason((13.0, 15.0), [15.0, 17.0]) == "heterozygous, one allele under major"
    assert _reason((15.0, 17.0), [15.0, 17.0]) == "heterozygous, both alleles under major"
    assert _reason((11.0, 12.0), [15.0, 17.0]) == "heterozygous, distinct from major"
    assert _reason((13.0,), [13.0]) == "matches major Y"  # haploid Y, same allele as the major man
    assert _reason((11.0,), [13.0]) == "other Y allele"  # a different Y allele
    assert _reason((), [13.0]) == "no chromosome at this locus"  # a woman's side at a mixed Y locus
    assert _zygosity(()) == "no chromosome at this locus"
    assert _zygosity((13.0,)) == "haploid"
    assert _zygosity((13.0, 13.0)) == "homozygous"
    assert _zygosity((13.0, 15.0)) == "heterozygous"


def test_an_identity_the_fit_did_not_pin_is_blanked_not_guessed():
    # status is decided on CE alone, so two splits agreeing on length but differing on the
    # haplotype both count as the same genotype and the locus reads resolved. _best_split then
    # reports whichever it reached first, and the profile printed it as though it were settled.
    candidates = [
        (("A", "Xn", "[X]12", 12.0), 0.5),
        (("T", "Xn", "[X]12", 12.0), 0.5),
    ]
    chosen = [("A", "[X]12", 12.0), ("A", "[X]12", 12.0)]
    pinned = _pinned(candidates, [(2, 2)], 0.5, which="major", chosen=chosen, tolerance=0.0075)
    assert pinned == [(".", ".", 12.0), (".", ".", 12.0)]


def test_an_identity_with_nothing_to_confuse_it_is_kept():
    solo = [(("A", "Xn", "[X]12", 12.0), 1.0)]
    chosen = [("A", "[X]12", 12.0), ("A", "[X]12", 12.0)]
    pinned = _pinned(solo, [(2, 2)], 0.5, which="major", chosen=chosen, tolerance=0.0075)
    assert pinned == chosen


def test_possibilities_and_assignments_cover_the_three_output_files():
    # possibilities.tsv, assignments.tsv and the profile identity columns are three of the six
    # outputs and none of the functions producing them had a test
    sample, model = build(
        {"AUT0": [(".", "AGATn", "[AGAT]15", 15, 812), (".", "AGATn", "[AGAT]13", 13, 188)]}
    )
    config = default_config()
    major, _minor, _mm, _nm = deconvolve(sample, model, config, 0.75)

    rows = possibilities(sample, model, config, 0.75, major)
    assert [who for who, _g, _r in rows["AUT0"]].count("minor") > 1  # the near-tie is listed

    assigned = assignments(sample, model, config, 0.75)
    who_by_ce = {(who, identity[3]) for who, identity, _share in assigned["AUT0"]}
    assert ("major", 15.0) in who_by_ce  # the major's copies point at the atom they came from

    identities = called_identities(sample, model, config, 0.75)
    assert len(identities["AUT0"]["major"]) == 2  # one entry per chromosome copy
    assert all(len(entry) == 3 for entry in identities["AUT0"]["major"])


def test_a_locus_with_no_reads_is_left_out_rather_than_called():
    sample, model = build({"AUT0": [(".", "AGATn", "[AGAT]15", 15, 0)]})
    major, minor, _mm, _nm = deconvolve(sample, model, default_config(), 0.75)
    assert "AUT0" not in major and "AUT0" not in minor
