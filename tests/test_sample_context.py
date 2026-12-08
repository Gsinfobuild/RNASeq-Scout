"""Sample-level metadata interpretation, independent of particular accessions."""
from rnaseq_nav.intelligence.design_intelligence import generate_design_insight
from tests.test_intelligence_layers import make_metadata, SampleAttribute


def inspect(title, *attributes):
    m = make_metadata(title=title)
    m.sample.attributes = [SampleAttribute(name=k, value=v) for k,v in attributes]
    return generate_design_insight(m)


def test_keep_age_and_exposure_distinct():
    d = inspect("sample", ("age","11 weeks"), ("treatment","compound (2 h)"))
    assert d.sample_age == "11 weeks" and d.sample_time_point == "2 h"
    assert "unconfirmed" in d.sample_time_context
    assert not d.time_point


def test_collection_overrides_exposure():
    d = inspect("sample", ("collection_time","T9"), ("treatment","compound 2 h"))
    assert d.sample_time_point == "T9"


def test_mixed_samples_are_flagged():
    d = inspect("pooled", ("treatment","vehicle or treated"))
    assert not d.sample_condition and not d.sample_treatment
    assert any("ambiguous sample treatment" in w for w in d.warnings)


def test_conflicting_groups_do_not_choose_first():
    d = inspect("record", ("study_group","one"), ("condition","two"))
    assert not d.sample_condition


def test_species_is_not_a_condition():
    assert not inspect("library", ("phenotype","Mouse")).sample_condition


def test_replication_needs_explicit_wording():
    assert not inspect("sample_R2_lane1").sample_replicate_status
    assert inspect("sample_rep4_lane1").sample_replicate_status == "Replicate 4; type unspecified"
    assert not inspect("rep1 and rep2").sample_replicate_status


def test_control_with_another_intervention():
    d = inspect("control group", ("treatment","control material; additional exposure"))
    assert d.sample_control == "control" and d.sample_treatment.endswith("additional exposure")


def test_no_time_from_age_or_preparation():
    d = inspect("ligation 2 h", ("age","3 months"))
    assert not d.sample_time_point and d.sample_age == "3 months"


def test_clock_phase_and_explicit_stage():
    assert inspect("sample", ("zeitgeber time","5")).sample_time_point == "ZT5"
    d = inspect("sample E12.5", ("age","E12.5"))
    assert "Developmental stage" in d.sample_time_context


def test_unresolved_collection_values():
    d = inspect("library", ("sampling day","D3"), ("collection day","D5"))
    assert not d.sample_time_point
    assert any("ambiguous sample time" in w for w in d.warnings)


def test_negative_control_flag_overrides_title_hint():
    assert not inspect("Control", ("is control", "no")).sample_control


def test_conflicting_typed_replicates_are_unresolved():
    assert not inspect("biological rep 1 and biological rep 2").sample_replicate_status


def test_group_conflict_keeps_control_unresolved():
    d = inspect("control", ("group", "control"), ("condition", "exposed"))
    assert not d.sample_control and not d.sample_condition
