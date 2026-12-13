"""Synthetic checks of scope, exclusions, imported model evaluation and missing folds."""

import numpy as np
import pandas as pd
import pytest

from src import config, heldout_validation, variance_split
from src import conservation_gain_by_context as gain


def sample():
    rng = np.random.default_rng(2026)
    n = 200
    ids = [f"e{i:03d}" for i in range(n)]
    fimo = rng.uniform(21, 29, n)
    phylo = rng.normal(size=n)
    frames = []
    for cell, enhancer in gain.CONTEXTS:
        off = rng.normal(size=n)
        dr = 0.2 * fimo + phylo + rng.normal(size=n)
        frames.append(
            pd.DataFrame(
                dict(
                    element_id=ids,
                    population="motif",
                    reference_type="scrambled",
                    cell_type=cell,
                    enhancer=enhancer,
                    fimo_score=fimo,
                    on_activity=off + dr,
                    off_activity=off,
                    dynamic_range=dr,
                )
            )
        )
    gate = pd.concat(frames, ignore_index=True)
    features = pd.DataFrame(
        dict(element_id=ids, phyloP_motif_mean=phylo, phyloP_motif_coverage_status="complete")
    )
    assignments = pd.DataFrame(
        dict(
            element_id=ids,
            fold=np.arange(n) % 5,
            cluster_id=ids,
            chrom=[f"chr{i % 5}" for i in range(n)],
            component_id=[f"c{i % 5}" for i in range(n)],
        )
    )
    regions = pd.DataFrame(
        [
            dict(
                cell_type=cell,
                enhancer=enhancer,
                median_on=0.5,
                median_dynamic_range=0.2,
                median_on_scrambled=0.6,
                median_dr_scrambled=0.3,
                usable=False,
            )
            for cell, enhancer in gain.CONTEXTS
        ]
    )
    return gate, features, assignments, regions


def test_all_twenty_failing_contexts_use_existing_models_and_keep_fold_values():
    gate, features, assignments, regions = sample()
    cases, audit = gain.prepare_cases(gate, features)
    table, scores, predictions, coefficients = gain.evaluate_contexts(
        cases, audit, regions, assignments
    )
    assert len(table) == 20 and table.status.eq("measured").all()
    assert not table.screen_pass.any()
    assert table.loc[table.cell_type.eq("GM12878"), "cancer_status"].eq("non-cancer").all()
    expected = heldout_validation.evaluate(cases, assignments)
    for actual, reference in zip((scores, predictions, coefficients), expected, strict=True):
        pd.testing.assert_frame_equal(actual, reference)
    for row in table.itertuples():
        group = scores[scores.cell_type.eq(row.cell_type) & scores.enhancer.eq(row.enhancer)]
        assert row.gain == pytest.approx(group.delta.mean())
        for fold in range(config.N_FOLDS):
            assert getattr(row, f"fold_{fold}_gain") == pytest.approx(group.iloc[fold].delta)
    shuffled, _ = gain.prepare_cases(gate.sample(frac=1, random_state=2), features)
    replay = gain.evaluate_contexts(shuffled, audit, regions, assignments)
    for actual, repeated in zip((table, scores, predictions, coefficients), replay, strict=True):
        pd.testing.assert_frame_equal(actual, repeated)


def test_exclusions_are_audited_without_imputation_or_reference_mixing():
    gate, features, _, _ = sample()
    gate.loc[0, "on_activity"] = np.nan
    gate.loc[1, "reference_type"] = "NegCtrl"
    gate.loc[2, "fimo_score"] = 10
    features.loc[3, "phyloP_motif_coverage_status"] = "partial"
    features.loc[4, "phyloP_motif_mean"] = np.nan
    cases, audit = gain.prepare_cases(gate, features)
    first = audit[audit.cell_type.eq("GM12878") & audit.enhancer.eq("En02")]
    assert len(first) == 198 and first.complete_case.sum() == 195
    assert first.loc[first.element_id.eq("e000"), "missing_pair"].all()
    assert set(cases.element_id).isdisjoint({"e003", "e004"})
    with pytest.raises(ValueError, match="Duplicate"):
        gain.prepare_cases(pd.concat([gate, gate.iloc[[0]]]), features)
    gate.loc[5, "dynamic_range"] += 1
    with pytest.raises(ValueError, match="scrambled ON"):
        gain.prepare_cases(gate, features)


def test_tiny_fold_suppresses_whole_context_and_constant_outcome_is_unmeasurable():
    gate, features, assignments, regions = sample()
    mask = gate.cell_type.eq("GM12878") & gate.enhancer.eq("En02")
    gate.loc[
        mask & gate.element_id.isin(assignments[assignments.fold.eq(0)].element_id),
        ["on_activity", "dynamic_range"],
    ] = np.nan
    constant = gate.cell_type.eq("GM12878") & gate.enhancer.eq("En09")
    gate.loc[constant, "dynamic_range"] = 0
    gate.loc[constant, "on_activity"] = gate.loc[constant, "off_activity"]
    cases, audit = gain.prepare_cases(gate, features)
    table, scores, _, _ = gain.evaluate_contexts(cases, audit, regions, assignments)
    assert table.iloc[0].status == "suppressed_small_fold" and np.isnan(table.iloc[0].gain)
    assert table.iloc[1].status == "unmeasurable" and np.isnan(table.iloc[1].gain)
    assert len(scores) == 18 * config.N_FOLDS
    assignments.loc[1, "chrom"] = assignments.loc[0, "chrom"]
    with pytest.raises(ValueError, match="Leakage"):
        gain.evaluate_contexts(cases, audit, regions, assignments)


def test_variance_main_effect_can_dominate_without_result_dependent_failure():
    frame = pd.DataFrame(
        [
            dict(
                cell_type=cell,
                enhancer=enhancer,
                **{outcome: float(i * 10 + j) for outcome in variance_split.OUTCOMES},
            )
            for i, cell in enumerate(config.CELL_TYPES)
            for j, enhancer in enumerate(variance_split.ENHANCERS)
        ]
    )
    table, _, _ = variance_split.variance_table(frame, variance_split.require_complete(frame))
    assert (
        table[table.outcome.isin(variance_split.DR_OUTCOMES)]
        .wording.str.contains("not the largest")
        .all()
    )


def test_small_raw_magnitude_does_not_imply_unmeasurable_gain():
    gate, features, assignments, regions = sample()
    gate.dynamic_range *= 0.00001
    gate.on_activity = gate.off_activity + gate.dynamic_range
    cases, audit = gain.prepare_cases(gate, features)
    table, _, _, _ = gain.evaluate_contexts(cases, audit, regions, assignments)
    assert table.status.eq("measured").all()
    assert "(a)" in gain.interpretation(table)[0]


def test_screen_mismatch_fails_without_relabeling():
    gate, features, assignments, regions = sample()
    cases, audit = gain.prepare_cases(gate, features)
    regions.loc[0, "usable"] = True
    with pytest.raises(ValueError, match="screen flag"):
        gain.evaluate_contexts(cases, audit, regions, assignments)
