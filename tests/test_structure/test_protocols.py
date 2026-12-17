"""Whole-layout recovery, not merely adapter recognition."""

from dataclasses import replace
from types import SimpleNamespace

import pytest
import yaml

from getRPF.core.structure.model import Status
from getRPF.core.structure.protocols import (
    ProtocolLibrary,
    load_protocols,
    parse_protocol,
)
from getRPF.core.structure.seqspec_io import from_seqspec, read_seqspec

INSERT = "CGTACGCTAGCTGATCGTACCTGACGTC"
ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"


def spec(identifier="custom", prefix=0, suffix=0, adapter=ADAPTER):
    return {
        "assay_id": identifier,
        "sequence_spec": [
            {
                "region_id": "prefix",
                "region_type": "umi",
                "min_len": prefix,
                "max_len": prefix,
            },
            {
                "region_id": "insert",
                "region_type": "cdna",
                "min_len": 0,
                "max_len": 1000,
            },
            {
                "region_id": "suffix",
                "region_type": "umi",
                "min_len": suffix,
                "max_len": suffix,
            },
            {
                "region_id": "adapter",
                "region_type": "adapter",
                "sequence": adapter,
                "min_len": len(adapter),
                "max_len": len(adapter),
            },
        ],
    }


def prepared(protocol, read, inferred=None):
    selection = ProtocolLibrary((protocol,)).assess([read] * 5, inferred=inferred)
    return selection.prepare(read, "I" * len(read))


def test_explicit_layout_recovers_insert_without_rediscovering_random_blocks():
    protocol = parse_protocol(spec(prefix=5, suffix=4), explicit=True)
    read = "ATGCA" + INSERT + "CGTA" + ADAPTER
    result = prepared(protocol, read)
    assert result.sequence == INSERT
    assert result.cut_5p == 5 and result.cut_3p == 4 + len(ADAPTER)
    assert result.endpoint_5p == result.endpoint_3p == "protocol"


def test_adapter_identity_alone_does_not_prove_random_block_lengths():
    protocol = parse_protocol(spec(prefix=5, suffix=4))
    read = "ATGCA" + INSERT + "CGTA" + ADAPTER
    result = prepared(protocol, read)
    assert result.sequence == "ATGCA" + INSERT + "CGTA"
    assert result.endpoint_5p == result.endpoint_3p == "unresolved"


def test_all_n_sequence_is_not_observable_prefix_evidence():
    data = spec(prefix=5)
    data["sequence_spec"][0]["sequence"] = "NNNNN"
    result = prepared(parse_protocol(data), "GATCA" + INSERT + ADAPTER)
    assert result.sequence == "GATCA" + INSERT
    assert result.cut_5p == 0
    assert result.endpoint_5p == "unresolved"


def test_nonmatching_uncertain_protocol_does_not_taint_resolved_adapter():
    certain = parse_protocol(spec("certain"))
    uncertain_data = spec("uncertain", adapter="TGCATAGACCTGACTA")
    uncertain_data["getrpf_protocol"] = {"uncertain_3p": True}
    uncertain = parse_protocol(uncertain_data)
    read = INSERT + ADAPTER
    other = INSERT + "TGCATAGACCTGACTA"
    selection = ProtocolLibrary((certain, uncertain)).assess([read, other])
    result = selection.prepare(read, "I" * len(read))
    assert result.sequence == INSERT
    assert result.endpoint_3p == "protocol"


def test_independent_junction_calls_can_support_an_automatic_layout():
    protocol = parse_protocol(spec(prefix=5, suffix=4))
    inferred = SimpleNamespace(
        q2=SimpleNamespace(
            status=Status.RESOLVED, value=SimpleNamespace(technical_length=5)
        ),
        q3=SimpleNamespace(
            status=Status.RESOLVED, value=SimpleNamespace(technical_length=4)
        ),
    )
    result = prepared(protocol, "ATGCA" + INSERT + "CGTA" + ADAPTER, inferred)
    assert result.sequence == INSERT


def test_interval_junction_calls_carry_only_confirmed_technical_bases():
    protocol = parse_protocol(spec(prefix=2, suffix=5))
    read = "AC" + INSERT + "GATCA" + ADAPTER
    inferred = SimpleNamespace(
        q2=SimpleNamespace(
            status=Status.INTERVAL, value=SimpleNamespace(technical_length=2)
        ),
        q3=SimpleNamespace(
            status=Status.AMBIGUOUS, value=SimpleNamespace(technical_length=5)
        ),
    )
    selection = ProtocolLibrary((protocol,)).assess([read] * 5, inferred=inferred)
    result = selection.prepare(read, "I" * len(read))
    assert result.sequence == INSERT + "GATCA"
    assert (result.cut_5p, result.cut_3p) == (2, len(ADAPTER))
    assert selection.to_dict()["endpoint_support"][protocol.identifier] == {
        "5p": True,
        "3p": False,
    }
    evidence = selection.to_dict()["candidates"][0]["endpoint_evidence"]
    assert "Q2_confirmed_technical_length:2" in evidence["5p"]
    assert "no_independent_junction_or_constant_edge_evidence" in evidence["3p"]

    supported = SimpleNamespace(
        q2=inferred.q2,
        q3=SimpleNamespace(
            status=Status.INTERVAL, value=SimpleNamespace(technical_length=5)
        ),
    )
    result = prepared(protocol, read, supported)
    assert result.sequence == INSERT


def test_incompatible_junction_evidence_declines_layout():
    protocol = parse_protocol(spec(prefix=5))
    inferred = SimpleNamespace(
        q2=SimpleNamespace(
            status=Status.RESOLVED, value=SimpleNamespace(technical_length=0)
        ),
        q3=SimpleNamespace(
            status=Status.RESOLVED, value=SimpleNamespace(technical_length=0)
        ),
    )
    assert prepared(protocol, INSERT + ADAPTER, inferred) is None


def test_different_names_same_coordinates_support_the_cut():
    protocols = tuple(
        parse_protocol(spec(name, prefix=2), explicit=True) for name in ("a", "b")
    )
    selection = ProtocolLibrary(protocols).assess(["AC" + INSERT + ADAPTER])
    result = selection.prepare(
        "AC" + INSERT + ADAPTER, "I" * (len(INSERT) + len(ADAPTER) + 2)
    )
    assert result.sequence == INSERT
    assert result.endpoint_5p == result.endpoint_3p == "protocol"


def test_competing_coordinates_retain_the_disputed_bases():
    protocols = tuple(
        parse_protocol(spec(str(n), prefix=n), explicit=True) for n in (2, 3)
    )
    read = "ACG" + INSERT + ADAPTER
    result = ProtocolLibrary(protocols).assess([read]).prepare(read, "I" * len(read))
    assert result.sequence == "G" + INSERT
    assert result.endpoint_5p == "unresolved"
    assert result.endpoint_3p == "protocol"


def test_missing_adapter_retains_supported_explicit_prefix():
    protocol = parse_protocol(spec(prefix=2), explicit=True)
    result = prepared(protocol, "AC" + INSERT)
    assert result.sequence == INSERT
    assert result.endpoint_5p == "protocol"
    assert result.endpoint_3p == "unresolved"


def test_all_sequence_alternatives_are_retained():
    data = spec()
    data["sequence_spec"][-1].pop("sequence")
    data["sequence_spec"][-1]["sequences"] = [ADAPTER, "TGGAATTCTCGGGTGCCAAGG"]
    data["sequence_spec"][-1]["min_len"] = 21
    protocol = parse_protocol(data, explicit=True)
    for adapter in data["sequence_spec"][-1]["sequences"]:
        assert prepared(protocol, INSERT + adapter).sequence == INSERT


def test_iupac_prefix_and_five_prime_adapter_are_terminal_constraints():
    data = spec(prefix=3)
    data["sequence_spec"][0].update(region_type="adapter", sequence="ARY")
    protocol = parse_protocol(data, explicit=True)
    assert prepared(protocol, "AGC" + INSERT + ADAPTER).sequence == INSERT
    assert prepared(protocol, "TGC" + INSERT + ADAPTER) is None


def test_nested_layout_and_reverse_complement_orientation():
    data = spec(prefix=2, adapter="ACTGGTACCGTTA")
    data["sequence_spec"] = [{"region_type": "read", "regions": data["sequence_spec"]}]
    data["getrpf_protocol"] = {"read_orientation": "reverse_complement"}
    protocol = parse_protocol(data, explicit=True)
    read = (
        "ACTGGTACCGTTA".translate(str.maketrans("ACGT", "TGCA"))[::-1] + INSERT + "AC"
    )
    assert prepared(protocol, read).sequence == INSERT


def test_variable_random_length_does_not_silently_choose_maximum():
    data = spec(prefix=2)
    data["sequence_spec"][0]["max_len"] = 3
    protocol = parse_protocol(data, explicit=True)
    result = prepared(protocol, "ACG" + INSERT + ADAPTER)
    assert result.sequence == "G" + INSERT
    assert result.endpoint_5p == "unresolved"


def test_explicit_inferred_seqspec_preserves_declared_kept_junction_bases():
    data = spec(prefix=2)
    data["sequence_spec"].insert(
        1,
        {
            "region_type": "linker",
            "min_len": 0,
            "max_len": 1,
            "getrpf": {"type": "nta", "remove": False},
        },
    )
    result = prepared(parse_protocol(data, explicit=True), "ACT" + INSERT + ADAPTER)
    assert result.sequence == "T" + INSERT


def test_short_overlap_does_not_nominate_a_protocol():
    protocol = parse_protocol(spec())
    assert not ProtocolLibrary((protocol,)).assess([INSERT + ADAPTER[:7]]).protocols
    selection = ProtocolLibrary((protocol,)).assess([INSERT + ADAPTER])
    assert (
        selection.prepare(INSERT + ADAPTER[:7], "I" * (len(INSERT) + 7)).sequence
        == INSERT
    )


def test_loading_custom_and_explicit_architectures(tmp_path):
    path = tmp_path / "custom.yaml"
    path.write_text(yaml.safe_dump(spec(prefix=4)))
    library = load_protocols(seqspec_dir=tmp_path)
    assert "custom" in {p.identifier for p in library.protocols}
    explicit = load_protocols(architecture_path=path)
    assert len(explicit.protocols) == 1 and explicit.protocols[0].explicit


def test_adapter_catalogue_uses_all_exact_variants_but_no_wrong_edge():
    data = spec(prefix=12, adapter="TGCATAGACCTGACTA")
    data["sequence_spec"][0].update(region_type="adapter", sequence="CGTACCGATGCA")
    data["sequence_spec"][-1]["sequences"] = ["CATGACTGTAGCATGC", "NNNNGACTACGTACGT"]
    data["sequence_spec"].append(
        {
            "region_type": "adapter",
            "sequence": "ATCTCGTATGCCGTCTTCTGCTTG",
            "min_len": 24,
            "max_len": 24,
        }
    )
    protocol = parse_protocol(data)
    sequences = {
        a.sequence
        for a in ProtocolLibrary((protocol,)).adapter_catalogue()
        if a.name.startswith("protocol:")
    }
    assert sequences == {"TGCATAGACCTGACTA", "CATGACTGTAGCATGC"}


def test_strict_replay_refuses_to_silently_select_first_sequence(tmp_path):
    data = spec()
    data["sequence_spec"][-1]["sequences"] = [ADAPTER, "T" * len(ADAPTER)]
    path = tmp_path / "variants.yaml"
    path.write_text(yaml.safe_dump(data))
    with pytest.raises(ValueError, match="sequence alternatives"):
        read_seqspec(path)


def test_strict_replay_refuses_to_silently_select_maximum_span(tmp_path):
    data = spec(prefix=2)
    data["sequence_spec"][0]["max_len"] = 3
    path = tmp_path / "variable.yaml"
    path.write_text(yaml.safe_dump(data))
    with pytest.raises(ValueError, match="variable technical span"):
        read_seqspec(path)


def test_plain_five_prime_adapter_replay_keeps_its_terminal_frame():
    data = spec(prefix=3)
    data["sequence_spec"][0].update(region_type="adapter", sequence="ACG")
    architecture = from_seqspec(data)
    assert architecture.blocks[0].type == "fixed"
    assert architecture.blocks[0].frame == "read_start"


@pytest.mark.parametrize(
    "mutation", ["missing_insert", "two_inserts", "bad_sequence", "bad_lengths"]
)
def test_invalid_layouts_fail_with_context(mutation):
    data = spec()
    if mutation == "missing_insert":
        data["sequence_spec"].pop(1)
    elif mutation == "two_inserts":
        data["sequence_spec"].append(dict(data["sequence_spec"][1]))
    elif mutation == "bad_sequence":
        data["sequence_spec"][-1]["sequence"] = "ACGTZ"
    else:
        data["sequence_spec"][0]["max_len"] = -1
    with pytest.raises(ValueError):
        parse_protocol(data)


def test_duplicate_custom_ids_are_not_resolved_by_file_order(tmp_path):
    for name in ("one", "two"):
        (tmp_path / f"{name}.yaml").write_text(yaml.safe_dump(spec()))
    with pytest.raises(ValueError, match="duplicate protocol id"):
        load_protocols(seqspec_dir=tmp_path)


def test_bundled_verified_layouts_and_mcglincy_barcode_accounting():
    library = load_protocols()
    names = {p.identifier for p in library.protocols}
    assert {
        "mcglincy_ingolia_2017",
        "nextflex_small_rna_v3_4n",
        "qiaseq_mirna_illumina",
        "ottr_rp_published_7nt",
        "ingolia_2012",
    } <= names
    mcglincy = replace(
        next(p for p in library.protocols if p.identifier == "mcglincy_ingolia_2017"),
        explicit=True,
    )
    for adapter in mcglincy.regions[-1].sequences:
        result = prepared(mcglincy, "AC" + INSERT + "GATCA" + adapter)
        assert result.sequence == INSERT
    assert len(mcglincy.regions[-1].sequences) == 8


def test_automatic_mcglincy_interval_cuts_prefix_but_retains_uncertain_suffix():
    protocol = next(
        p for p in load_protocols().protocols if p.identifier == "mcglincy_ingolia_2017"
    )
    read = "AC" + INSERT + "GATCA" + protocol.regions[-1].sequences[0]
    inferred = SimpleNamespace(
        q2=SimpleNamespace(
            status=Status.INTERVAL, value=SimpleNamespace(technical_length=2)
        ),
        q3=SimpleNamespace(status=Status.UNDERPOWERED, value=None),
    )
    selection = ProtocolLibrary((protocol,)).assess([read] * 300, inferred=inferred)
    result = selection.prepare(read, "I" * len(read))
    assert selection.to_dict()["selected"] == ["mcglincy_ingolia_2017"]
    assert result.sequence == INSERT + "GATCA"
    assert result.cut_5p == 2
    assert result.endpoint_3p == "unresolved"


def test_published_degenerate_prefix_requires_independent_adapter_and_tail():
    library = load_protocols()
    assert library.degenerate_prefixes(ADAPTER, "A") == (
        ("NNNNBBNNNBBBNGGG", "https://patents.google.com/patent/EP3798319A1/en"),
    )
    assert not library.degenerate_prefixes(ADAPTER, None)
    assert not library.degenerate_prefixes("TGGAATTCTCGGGTGCCAAGG", "A")
    protocol = next(
        p for p in library.protocols if p.identifier == "diagenode_degenerate_tso"
    )
    # The patent establishes the prefix, not exact per-read tail boundaries.
    selection = ProtocolLibrary((protocol,)).assess(
        ["ACGTCGACGCGTCGGG" + INSERT + "A" * 15 + ADAPTER] * 300
    )
    assert not selection.protocols
    assert "prefix inference" in selection.evidence[0]["reason"]


@pytest.mark.parametrize(
    "identifier,prefix,suffix,adapter",
    [
        ("nextflex_small_rna_v3_4n", "ACGT", "GTAC", "TGGAATTCTCGGGTGCCAAGG"),
        ("qiaseq_mirna_illumina", "", "", "AACTGTAGGCACCATCAAT"),
        ("ottr_rp_published_7nt", "ACGTATC", "", ADAPTER),
    ],
)
def test_source_backed_protocols_recover_constructed_insert(
    identifier, prefix, suffix, adapter
):
    protocol = replace(
        next(p for p in load_protocols().protocols if p.identifier == identifier),
        explicit=True,
    )
    read = prefix + INSERT + suffix + adapter
    assert prepared(protocol, read).sequence == INSERT
