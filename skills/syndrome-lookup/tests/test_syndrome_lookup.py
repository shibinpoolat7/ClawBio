"""Tests for syndrome-lookup.

Every expected value in the known-answer tests is a row of the HPO file
genes_to_phenotype.txt, release v2026-09-01
(https://github.com/obophenotype/human-phenotype-ontology/releases/tag/v2026-09-01),
columns gene_symbol, hpo_id, frequency, disease_id. All variants are synthetic.
"""

import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

sys.path.insert(0, str(Path(__file__).parent.parent))

from syndrome_lookup import (  # noqa: E402
    FREQUENCY_LABELS,
    HPO_FILE,
    InputError,
    load_table,
    lookup,
    main,
    parse_features,
    parse_genes,
    parse_vcf,
    read_vcf,
)

from clawbio.common.report import DISCLAIMER  # noqa: E402

GENES, NAMES = load_table()
HEADER = "##fileformat=VCFv4.2\n##source=synthetic, not a real person\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsynthetic_child\n"


def vcf(*gene_genotypes: tuple[str, str]) -> str:
    """A synthetic VCF with one variant per (gene, genotype)."""
    lines = [f"1\t{1000 + i}\tsynthetic_{i}\tG\tA\t.\t.\tGENE={g}\tGT\t{gt}" for i, (g, gt) in enumerate(gene_genotypes)]
    return HEADER + "\n".join(lines) + "\n"


def find(text: str, features: str) -> list[dict]:
    findings, _ = lookup(parse_vcf(text), parse_features(features, NAMES), GENES, NAMES)
    return findings


def by_disease(findings: list[dict]) -> dict[str, dict]:
    return {f["disease_id"]: f for f in findings}


def listed(finding: dict) -> dict[str, str]:
    return {f["hpo_id"]: f["frequency"] for f in finding["features_listed"]}


# ── The bundled source is the release, unaltered ──────────────────────────────

def test_bundled_hpo_file_is_the_release_byte_for_byte():
    """SHA-256 of genes_to_phenotype.txt as downloaded from the v2026-09-01 release on 2026-12-01.

    The HPO licence asks that the content is not altered; the bundle is the whole file, only compressed.
    """
    digest = hashlib.sha256(gzip.open(HPO_FILE).read()).hexdigest()
    assert digest == "507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c"


# ── Known answers ─────────────────────────────────────────────────────────────

def test_known_answer_sall1_dominant():
    """SALL1, OMIM:107480: Anal atresia [105/158], Triphalangeal thumb [9/21], Sensorineural hearing
    impairment [17/21], and an HP:0000006 Autosomal dominant inheritance row. Source: module docstring."""
    f = by_disease(find(vcf(("SALL1", "0/1")), "HP:0002023,HP:0001199,HP:0000407"))["OMIM:107480"]
    assert f["gene"] == "SALL1"
    assert listed(f) == {"HP:0002023": "105/158", "HP:0001199": "9/21", "HP:0000407": "17/21"}
    assert [m["hpo_id"] for m in f["inheritance"]] == ["HP:0000006"]
    assert f["recessive_statement"] is None


def test_known_answer_mnx1_dominant():
    """MNX1, OMIM:176450: Anal atresia [-], Hemisacrum [21/22], Presacral teratoma [-]; HP:0000006."""
    f = by_disease(find(vcf(("MNX1", "0/1")), "HP:0002023,HP:0009790,HP:0009793"))["OMIM:176450"]
    assert listed(f) == {"HP:0002023": "-", "HP:0009790": "21/22", "HP:0009793": "-"}
    assert [m["hpo_id"] for m in f["inheritance"]] == ["HP:0000006"]


def test_known_answer_hbb_has_no_anal_atresia_row():
    """HBB has 268 rows in the release and none for HP:0002023, so the result is empty."""
    findings, without = lookup(parse_vcf(vcf(("HBB", "0/1"))), parse_features("HP:0002023", NAMES), GENES, NAMES)
    assert findings == []
    assert without == [{"gene": "HBB", "reason": "in the source, but no disease of this gene lists a given feature"}]


def test_known_answer_ubr1_recessive_on_both_copies():
    """UBR1, OMIM:243800: Anal atresia, Sensorineural hearing impairment, Hepatomegaly, each [1/1], and an
    HP:0000007 Autosomal recessive inheritance row."""
    f = by_disease(find(vcf(("UBR1", "1/1")), "HP:0002023,HP:0000407,HP:0002240"))["OMIM:243800"]
    assert listed(f) == {"HP:0002023": "1/1", "HP:0000407": "1/1", "HP:0002240": "1/1"}
    assert [m["hpo_id"] for m in f["inheritance"]] == ["HP:0000007"]
    assert "on both copies" in f["recessive_statement"]
    assert "autosomal recessive" in f["recessive_statement"]


def test_known_answer_ubr1_recessive_on_one_copy():
    """Same rows as above; the genotype 0/1 changes only the copies statement."""
    f = by_disease(find(vcf(("UBR1", "0/1")), "HP:0002023"))["OMIM:243800"]
    assert "on one copy" in f["recessive_statement"]
    assert "both copies" not in f["recessive_statement"]


def test_known_answer_tbxt_mode_and_match_are_per_disease():
    """TBXT: OMIM:615709 has Anal atresia [1/3] and HP:0000007; OMIM:182940 has HP:0000006 and no
    Anal atresia row. The dominant disease must not appear."""
    found = by_disease(find(vcf(("TBXT", "1/1")), "HP:0002023"))
    assert listed(found["OMIM:615709"]) == {"HP:0002023": "1/3"}
    assert [m["hpo_id"] for m in found["OMIM:615709"]["inheritance"]] == ["HP:0000007"]
    assert "OMIM:182940" not in found


def test_known_answer_eif2ak3_two_disease_ids_are_never_merged():
    """EIF2AK3 has exactly two disease ids. OMIM:226980: Epiphyseal dysplasia [3/3], HP:0000007, no
    Neonatal insulin-dependent diabetes mellitus row. ORPHA:1667: Neonatal insulin-dependent diabetes
    mellitus [HP:0040281], no Epiphyseal dysplasia row, no inheritance row."""
    found = by_disease(find(vcf(("EIF2AK3", "1/1")), "HP:0000857,HP:0002656"))
    assert set(found) == {"OMIM:226980", "ORPHA:1667"}
    omim, orpha = found["OMIM:226980"], found["ORPHA:1667"]
    assert listed(omim) == {"HP:0002656": "3/3"}
    assert [f["hpo_id"] for f in omim["features_not_listed"]] == ["HP:0000857"]
    assert "on both copies" in omim["recessive_statement"]
    assert listed(orpha) == {"HP:0000857": "HP:0040281"}
    assert orpha["inheritance"] == []
    assert orpha["recessive_statement"] is None
    assert find(vcf(("EIF2AK3", "1/1")), "HP:0002023") == []


def test_a_feature_reported_in_zero_patients_is_not_a_match():
    """The release has rows with frequency 0/N: the feature was looked for and not seen. Such a row must
    be shown as reported absent, never counted as listed."""
    gene, disease, hpo = next(
        (g, d, h) for g, ds in sorted(GENES.items()) for d, rows in sorted(ds.items())
        for h, freq in sorted(rows.items()) if freq.startswith("0/")
    )
    assert GENES[gene][disease][hpo].startswith("0/")
    for f in find(vcf((gene, "0/1")), hpo):
        if f["disease_id"] == disease:
            pytest.fail("a 0/N row produced a finding on its own")
    other = next(h for h, freq in sorted(GENES[gene][disease].items()) if not freq.startswith("0/") and not NAMES[h].endswith("inheritance"))
    f = by_disease(find(vcf((gene, "0/1")), f"{hpo},{other}"))[disease]
    assert hpo not in listed(f)
    assert [a["hpo_id"] for a in f["features_reported_absent"]] == [hpo]


def test_findings_are_ordered_by_the_printed_count():
    findings = find(vcf(("SALL1", "0/1"), ("UBR1", "1/1")), "HP:0002023,HP:0001199,HP:0000407")
    counts = [len(f["features_listed"]) for f in findings]
    assert counts == sorted(counts, reverse=True)
    assert findings[0]["disease_id"] == "OMIM:107480"


# ── Frequency term labels ─────────────────────────────────────────────────────

def test_frequency_labels_equal_the_committed_hpo_documentation_table():
    """Source: HPO repository, docs/annotations/frequency.md (commit and blob in the reference file)."""
    text = (HPO_FILE.parent / "hpo_frequency_terms.md").read_text(encoding="utf-8")
    table = {m[2]: f"{m[1].strip()}, {m[3].strip()}"
             for m in re.finditer(r"^\| ([A-Za-z ]+?) +\| \[(HP:\d{7})\]\S+ +\| (.+?) +\|$", text, re.M)}
    assert len(table) == 6
    assert FREQUENCY_LABELS == {k: v for k, v in table.items() if k != "HP:0040285"}
    used = {f for rows in GENES.values() for d in rows.values() for f in d.values() if f.startswith("HP:")}
    assert used == set(FREQUENCY_LABELS)  # every frequency term in the release has a label, and no other


def test_a_frequency_term_is_printed_with_its_label_and_kept_as_given(tmp_path):
    path = tmp_path / "one.vcf"
    path.write_text(vcf(("SALL1", "0/1")))
    assert main(["--input", str(path), "--features", "HP:0002023", "--output", str(tmp_path / "out")]) == 0
    report = (tmp_path / "out" / "report.md").read_text(encoding="utf-8")
    assert "| HP:0002023 Anal atresia | listed | HP:0040281 (Very frequent, 80–99% of affected individuals) |" in report
    assert "| HP:0002023 Anal atresia | listed | 105/158 |" in report
    findings = json.loads((tmp_path / "out" / "result.json").read_text())["data"]["findings"]
    orpha = next(f for f in findings if f["disease_id"] == "ORPHA:857")["features_listed"][0]
    assert orpha["frequency"] == "HP:0040281"
    assert orpha["frequency_label"] == "Very frequent, 80–99% of affected individuals"
    omim = next(f for f in findings if f["disease_id"] == "OMIM:107480")["features_listed"][0]
    assert omim["frequency_label"] is None


# ── Genotype ──────────────────────────────────────────────────────────────────

@pytest.mark.parametrize(
    "genotype, copies",
    [("1/1", "both"), ("1|1", "both"), ("0/1", "one"), ("1/0", "one"), ("0|1", "one"), ("1|0", "one"),
     ("1/2", "not stated"), ("0/2", "not stated"), ("1", "not stated")],
)
def test_genotype_to_copies(genotype, copies):
    assert parse_vcf(vcf(("SALL1", genotype)))[0]["copies"] == copies


def test_a_variant_the_sample_does_not_carry_is_left_out():
    assert parse_vcf(vcf(("SALL1", "0/0"))) == []


@pytest.mark.parametrize("genotype", ["./.", ".|.", "."])
def test_a_no_call_is_not_a_carried_variant(genotype):
    text = vcf(("UBR1", genotype), ("SALL1", "0/1"))
    variants, facts = read_vcf(text)
    assert [v["gene"] for v in variants] == ["SALL1"]
    assert facts["no_calls"] == 1
    assert all(f["gene"] != "UBR1" for f in find(text, "HP:0002023"))


def test_a_family_file_names_the_sample_it_read(tmp_path):
    text = ("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsynthetic_mother\tsynthetic_child\n"
            "1\t1000\t.\tG\tA\t.\t.\tGENE=SALL1\tGT\t0/0\t0/1\n")
    _, facts = read_vcf(text)
    assert facts == {"sample": "synthetic_mother", "other_samples": 1, "no_calls": 0}
    path = tmp_path / "family.vcf"
    path.write_text(text)
    assert main(["--input", str(path), "--features", "HP:0002023", "--output", str(tmp_path / "out")]) == 0
    report = (tmp_path / "out" / "report.md").read_text()
    assert "**Sample read**: synthetic_mother, the first sample column (1 other sample column not read)" in report
    data = json.loads((tmp_path / "out" / "result.json").read_text())["data"]
    assert data["sample_read"] == "synthetic_mother" and data["other_samples_not_read"] == 1


def test_vcf_without_a_sample_column_has_copies_not_stated():
    text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t1000\t.\tG\tA\t.\t.\tGENE=UBR1\n"
    f = by_disease(find(text, "HP:0002023"))["OMIM:243800"]
    assert f["variants"][0]["copies"] == "not stated"
    assert "does not state" in f["recessive_statement"]


# ── The report ────────────────────────────────────────────────────────────────

FORBIDDEN = ("pathogenic", "causes", "diagnos", "carrier", "should order", "recommend")


def test_demo_writes_report_with_disclaimer_word_for_word(tmp_path):
    assert main(["--demo", "--output", str(tmp_path)]) == 0
    report = (tmp_path / "report.md").read_text()
    assert DISCLAIMER in report
    assert "Research use only" in report
    assert "HPO v2026-09-01" in report
    body = report.replace(DISCLAIMER, "").lower()
    for word in FORBIDDEN:
        assert word not in body, word
    result = json.loads((tmp_path / "result.json").read_text())
    assert result["skill"] == "syndrome-lookup"
    assert result["datasets"] == [{
        "namespace": "https://github.com",
        "name": "obophenotype/human-phenotype-ontology/genes_to_phenotype.txt",
        "version": "v2026-09-01",
    }]
    diseases = {f["disease_id"] for f in result["data"]["findings"]}
    assert {"OMIM:107480", "OMIM:243800"} <= diseases
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (tmp_path / "reproducibility" / name).is_file()


def test_empty_result_says_so(tmp_path):
    v = tmp_path / "synthetic.vcf"
    v.write_text(vcf(("HBB", "0/1")))
    out = tmp_path / "out"
    assert main(["--input", str(v), "--features", "HP:0002023", "--output", str(out)]) == 0
    report = (out / "report.md").read_text()
    assert "No gene carrying a variant in this file is linked in HPO v2026-09-01 to any of the given features." in report
    assert "An empty result does not exclude a genetic cause" in report
    assert "OMIM:" not in report and "ORPHA:" not in report
    assert json.loads((out / "result.json").read_text())["summary"]["findings"] == 0


# ── Bad input: named reason, exit 2, no report ────────────────────────────────

@pytest.mark.parametrize(
    "text, features, reason",
    [
        (vcf(("SALL1", "0/1")), "HP:12", "'HP:12' is not an HPO id"),
        (vcf(("SALL1", "0/1")), "HP:9999999", "HP:9999999 has no row in HPO v2026-09-01"),
        (vcf(("SALL1", "0/1")), " , ", "no features given"),
        (HEADER + "1\t1000\t.\tG\n", "HP:0002023", "line 4 has 4 columns, a VCF data line needs at least 8"),
        ("1\t1000\t.\tG\tA\t.\t.\tGENE=SALL1\n", "HP:0002023", "no #CHROM header line"),
        ("", "HP:0002023", "no #CHROM header line"),
    ],
)
def test_bad_input_is_refused(tmp_path, capsys, text, features, reason):
    v = tmp_path / "in.vcf"
    v.write_text(text)
    out = tmp_path / "out"
    assert main(["--input", str(v), "--features", features, "--output", str(out)]) == 2
    assert reason in capsys.readouterr().err
    assert not out.exists()


def test_missing_arguments_are_refused(tmp_path, capsys):
    v = tmp_path / "in.vcf"
    v.write_text(vcf(("SALL1", "0/1")))
    assert main(["--output", str(tmp_path / "a")]) == 2
    assert "--input" in capsys.readouterr().err
    assert main(["--input", str(v), "--output", str(tmp_path / "b")]) == 2
    assert "--features" in capsys.readouterr().err
    assert main(["--input", str(tmp_path / "nope.vcf"), "--features", "HP:0002023", "--output", str(tmp_path / "c")]) == 2
    assert "cannot read" in capsys.readouterr().err


def test_parse_features_raises_on_bad_shape():
    with pytest.raises(InputError):
        parse_features("HP:0002023;HP:0001199", NAMES)


# ── Properties ────────────────────────────────────────────────────────────────

FEATURE_POOL = ["HP:0002023", "HP:0001199", "HP:0000407", "HP:0002240", "HP:0009790", "HP:0000857", "HP:0002656"]
GENE_POOL = ["SALL1", "UBR1", "MNX1", "TBXT", "EIF2AK3", "HBB"]
SOME_FEATURES = st.lists(st.sampled_from(FEATURE_POOL), min_size=1, max_size=7)
SOME_GENES = st.lists(st.tuples(st.sampled_from(GENE_POOL), st.sampled_from(["0/1", "1/1", "./."])), min_size=1, max_size=5)


@given(SOME_GENES, SOME_FEATURES, st.randoms())
def test_feature_order_and_duplicates_never_change_the_result(genes, features, rnd):
    text = vcf(*genes)
    shuffled = features + features[:2]
    rnd.shuffle(shuffled)
    assert find(text, ",".join(features)) == find(text, ",".join(shuffled))


@given(st.from_regex(r"[A-Z][A-Z0-9]{1,9}", fullmatch=True).filter(lambda s: s not in GENES), SOME_FEATURES)
def test_a_gene_not_in_the_source_never_produces_a_finding(symbol, features):
    findings, without = lookup(parse_vcf(vcf((symbol, "1/1"))), parse_features(",".join(features), NAMES), GENES, NAMES)
    assert findings == []
    assert without == [{"gene": symbol, "reason": "not in the source"}]


@given(SOME_GENES, SOME_FEATURES)
def test_every_finding_is_backed_by_rows_of_the_source(genes, features):
    for f in find(vcf(*genes), ",".join(features)):
        rows = GENES[f["gene"]][f["disease_id"]]
        assert f["features_listed"], "a finding needs at least one listed feature"
        for item in f["features_listed"]:
            assert rows[item["hpo_id"]] == item["frequency"]
            assert not item["frequency"].startswith("0/")
        for item in f["features_not_listed"]:
            assert item["hpo_id"] not in rows


@settings(deadline=None)
@given(st.lists(st.tuples(st.sampled_from(GENE_POOL), st.sampled_from(["0/1", "1/1", "1|1", "./."])), min_size=1, max_size=6))
def test_parse_vcf_round_trips(genes):
    parsed = parse_vcf(vcf(*genes))
    assert [(v["gene"], v["genotype"]) for v in parsed] == [g for g in genes if g[1] != "./."]


# ── A gene list in place of a variant file ────────────────────────────────────

def no_sample_vcf(*genes: str) -> str:
    lines = [f"1\t{1000 + i}\t.\tG\tA\t.\t.\tGENE={g}" for i, g in enumerate(genes)]
    return "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "\n".join(lines) + "\n"


def what_the_source_says(findings: list[dict]) -> list[tuple]:
    """A finding without the parts that describe a variant."""
    return [(f["gene"], f["disease_id"], f["features_listed"], f["features_reported_absent"],
             f["features_not_listed"], f["inheritance"]) for f in findings]


@given(st.lists(st.sampled_from(GENE_POOL + ["NOTAGENE"]), min_size=1, max_size=5), SOME_FEATURES)
def test_a_gene_list_gives_the_findings_of_a_vcf_without_genotypes(genes, features):
    wanted = parse_features(",".join(features), NAMES)
    from_list = lookup(parse_genes(",".join(genes)), wanted, GENES, NAMES)
    from_vcf = lookup(parse_vcf(no_sample_vcf(*genes)), wanted, GENES, NAMES)
    assert what_the_source_says(from_list[0]) == what_the_source_says(from_vcf[0])
    assert from_list[1] == from_vcf[1]


def test_a_gene_list_never_gets_a_copies_sentence(tmp_path):
    f = by_disease(lookup(parse_genes("UBR1"), ["HP:0002023"], GENES, NAMES)[0])["OMIM:243800"]
    assert f["recessive_statement"] is None
    assert f["variants"] == []
    assert main(["--genes", " UBR1, SALL1,UBR1 ,NOTAGENE", "--features", "HP:0002023", "--output", str(tmp_path)]) == 0
    report = (tmp_path / "report.md").read_text()
    assert "**Genes given** (3), no variant file: NOTAGENE, SALL1, UBR1" in report
    assert "- **Gene given, no variant file**: no variant or genotype was read for UBR1" in report
    assert "Autosomal recessive inheritance (HP:0000007)" in report
    assert "- NOTAGENE: not in the source (HPO v2026-09-01)" in report
    for words in ("Copies and mode", "Variant in the file", "Sample read", "on one copy", "on both copies", "carrying a variant"):
        assert words not in report, words
    assert DISCLAIMER in report
    result = json.loads((tmp_path / "result.json").read_text())
    assert result["input_checksum"] == ""
    assert result["data"]["genes_given"] == ["NOTAGENE", "SALL1", "UBR1"]
    assert result["summary"]["variants_carried"] == 0
    commands = (tmp_path / "reproducibility" / "commands.sh").read_text()
    assert "--genes" in commands and "NOTAGENE,SALL1,UBR1" in commands and "--input" not in commands


def test_a_gene_list_with_no_finding_says_so(tmp_path):
    assert main(["--genes", "HBB", "--features", "HP:0002023", "--output", str(tmp_path)]) == 0
    report = (tmp_path / "report.md").read_text()
    assert "None of the genes given is linked in HPO v2026-09-01 to any of the given features." in report
    assert "OMIM:" not in report and "ORPHA:" not in report


def test_a_gene_list_is_refused_with_a_variant_file_or_when_empty(tmp_path, capsys):
    v = tmp_path / "in.vcf"
    v.write_text(vcf(("SALL1", "0/1")))
    out = tmp_path / "out"
    assert main(["--genes", "SALL1", "--input", str(v), "--features", "HP:0002023", "--output", str(out)]) == 2
    assert "--genes and --input cannot be given together" in capsys.readouterr().err
    assert main(["--genes", " , ", "--features", "HP:0002023", "--output", str(out)]) == 2
    assert "no genes given" in capsys.readouterr().err
    assert main(["--genes", "SALL1", "--output", str(out)]) == 2
    assert "--features" in capsys.readouterr().err
    assert not out.exists()


# ── Demo output snapshot ──────────────────────────────────────────────────────
# Fails when a code change alters the demo output. If the change is intended, run
# `uv run pytest skills/syndrome-lookup/tests --inline-snapshot=fix`.

from inline_snapshot import snapshot  # noqa: E402

from clawbio.common import demo_runner  # noqa: E402


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("syndrome-lookup", tmp_path) == snapshot({'report.md': """\
# Syndrome Lookup Report

**Research use only.** This report lists what one public source states about the genes that carry a
variant and the features given. It does not say that the person has any disease, and it does not say
what any variant does.

**Variants**: synthetic_child.vcf (3 carried by the sample, 0 with no gene name, 0 without a genotype call left out)
**Sample read**: synthetic_child, the first sample column (0 other sample columns not read)
**Features given** (3): HP:0000407 Sensorineural hearing impairment; HP:0001199 Triphalangeal thumb; HP:0002023 Anal atresia
**Source**: genes_to_phenotype.txt, HPO v2026-09-01, Human Phenotype Ontology Consortium, content unaltered

## Findings (4)

### 1. SALL1, OMIM:107480: 3 of 3 given features listed

| Feature | In the source for this disease id | Frequency as the source gives it | Source |
|---------|-----------------------------------|----------------------------------|--------|
| HP:0000407 Sensorineural hearing impairment | listed | 17/21 | HPO v2026-09-01 |
| HP:0001199 Triphalangeal thumb | listed | 9/21 | HPO v2026-09-01 |
| HP:0002023 Anal atresia | listed | 105/158 | HPO v2026-09-01 |

- **Inheritance as the source states it**: Autosomal dominant inheritance (HP:0000006) (HPO v2026-09-01)
- **Variant in the file**: 16:1001 G>A, on one copy (genotype 0/1)

### 2. SALL1, ORPHA:857: 2 of 3 given features listed

| Feature | In the source for this disease id | Frequency as the source gives it | Source |
|---------|-----------------------------------|----------------------------------|--------|
| HP:0001199 Triphalangeal thumb | listed | HP:0040281 (Very frequent, 80–99% of affected individuals) | HPO v2026-09-01 |
| HP:0002023 Anal atresia | listed | HP:0040281 (Very frequent, 80–99% of affected individuals) | HPO v2026-09-01 |
| HP:0000407 Sensorineural hearing impairment | not listed | | HPO v2026-09-01 |

- **Inheritance as the source states it**: not stated in this file for this disease id (HPO v2026-09-01)
- **Variant in the file**: 16:1001 G>A, on one copy (genotype 0/1)

### 3. UBR1, OMIM:243800: 2 of 3 given features listed

| Feature | In the source for this disease id | Frequency as the source gives it | Source |
|---------|-----------------------------------|----------------------------------|--------|
| HP:0000407 Sensorineural hearing impairment | listed | 1/1 | HPO v2026-09-01 |
| HP:0002023 Anal atresia | listed | 1/1 | HPO v2026-09-01 |
| HP:0001199 Triphalangeal thumb | not listed | | HPO v2026-09-01 |

- **Inheritance as the source states it**: Autosomal recessive inheritance (HP:0000007) (HPO v2026-09-01)
- **Variant in the file**: 15:1002 C>T, on both copies (genotype 1/1)
- **Copies and mode**: A variant is on both copies, and the source lists this disease as autosomal recessive.

### 4. UBR1, ORPHA:2315: 2 of 3 given features listed

| Feature | In the source for this disease id | Frequency as the source gives it | Source |
|---------|-----------------------------------|----------------------------------|--------|
| HP:0000407 Sensorineural hearing impairment | listed | HP:0040282 (Frequent, 30–79% of affected individuals) | HPO v2026-09-01 |
| HP:0002023 Anal atresia | listed | HP:0040282 (Frequent, 30–79% of affected individuals) | HPO v2026-09-01 |
| HP:0001199 Triphalangeal thumb | not listed | | HPO v2026-09-01 |

- **Inheritance as the source states it**: not stated in this file for this disease id (HPO v2026-09-01)
- **Variant in the file**: 15:1002 C>T, on both copies (genotype 1/1)

## Genes with a variant and no finding

- HBB: in the source, but no disease of this gene lists a given feature (HPO v2026-09-01)

## How to read this

- A finding is one gene with a variant, one disease id of that gene, and at least one given feature
  listed for that disease id. Findings are ordered by the count in each heading, then by name.
- Disease ids are shown exactly as the source gives them. Two ids of one gene are never merged.
- A frequency is a count of patients (9/21), an HPO frequency term, a percentage, or a dash where the
  source gives none. It is printed as given. The words in brackets after a frequency term are its
  label and range in the HPO documentation (docs/annotations/frequency.md), added for reading.
- Only direct annotations are matched: a broader or narrower HPO term than the one in the source
  does not match.
- The gene name and the genotype are read from the variant file as given. No variant is assessed.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "syndrome-lookup",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:9c25433e00ba371089f35d534398c231938af16a8e639e3a87df89f624e9aa0d",
  "datasets": [
    {
      "namespace": "https://github.com",
      "name": "obophenotype/human-phenotype-ontology/genes_to_phenotype.txt",
      "version": "v2026-09-01"
    }
  ],
  "summary": {
    "findings": 4,
    "features_given": 3,
    "variants_carried": 3
  },
  "data": {
    "features": [
      {
        "hpo_id": "HP:0000407",
        "hpo_name": "Sensorineural hearing impairment"
      },
      {
        "hpo_id": "HP:0001199",
        "hpo_name": "Triphalangeal thumb"
      },
      {
        "hpo_id": "HP:0002023",
        "hpo_name": "Anal atresia"
      }
    ],
    "findings": [
      {
        "gene": "SALL1",
        "disease_id": "OMIM:107480",
        "features_listed": [
          {
            "hpo_id": "HP:0000407",
            "hpo_name": "Sensorineural hearing impairment",
            "frequency": "17/21",
            "frequency_label": null
          },
          {
            "hpo_id": "HP:0001199",
            "hpo_name": "Triphalangeal thumb",
            "frequency": "9/21",
            "frequency_label": null
          },
          {
            "hpo_id": "HP:0002023",
            "hpo_name": "Anal atresia",
            "frequency": "105/158",
            "frequency_label": null
          }
        ],
        "features_reported_absent": [],
        "features_not_listed": [],
        "inheritance": [
          {
            "hpo_id": "HP:0000006",
            "hpo_name": "Autosomal dominant inheritance"
          }
        ],
        "variants": [
          {
            "variant": "16:1001 G>A",
            "gene": "SALL1",
            "genotype": "0/1",
            "copies": "one"
          }
        ],
        "recessive_statement": null,
        "source": "HPO v2026-09-01"
      },
      {
        "gene": "SALL1",
        "disease_id": "ORPHA:857",
        "features_listed": [
          {
            "hpo_id": "HP:0001199",
            "hpo_name": "Triphalangeal thumb",
            "frequency": "HP:0040281",
            "frequency_label": "Very frequent, 80\\u201399% of affected individuals"
          },
          {
            "hpo_id": "HP:0002023",
            "hpo_name": "Anal atresia",
            "frequency": "HP:0040281",
            "frequency_label": "Very frequent, 80\\u201399% of affected individuals"
          }
        ],
        "features_reported_absent": [],
        "features_not_listed": [
          {
            "hpo_id": "HP:0000407",
            "hpo_name": "Sensorineural hearing impairment"
          }
        ],
        "inheritance": [],
        "variants": [
          {
            "variant": "16:1001 G>A",
            "gene": "SALL1",
            "genotype": "0/1",
            "copies": "one"
          }
        ],
        "recessive_statement": null,
        "source": "HPO v2026-09-01"
      },
      {
        "gene": "UBR1",
        "disease_id": "OMIM:243800",
        "features_listed": [
          {
            "hpo_id": "HP:0000407",
            "hpo_name": "Sensorineural hearing impairment",
            "frequency": "1/1",
            "frequency_label": null
          },
          {
            "hpo_id": "HP:0002023",
            "hpo_name": "Anal atresia",
            "frequency": "1/1",
            "frequency_label": null
          }
        ],
        "features_reported_absent": [],
        "features_not_listed": [
          {
            "hpo_id": "HP:0001199",
            "hpo_name": "Triphalangeal thumb"
          }
        ],
        "inheritance": [
          {
            "hpo_id": "HP:0000007",
            "hpo_name": "Autosomal recessive inheritance"
          }
        ],
        "variants": [
          {
            "variant": "15:1002 C>T",
            "gene": "UBR1",
            "genotype": "1/1",
            "copies": "both"
          }
        ],
        "recessive_statement": "A variant is on both copies, and the source lists this disease as autosomal recessive.",
        "source": "HPO v2026-09-01"
      },
      {
        "gene": "UBR1",
        "disease_id": "ORPHA:2315",
        "features_listed": [
          {
            "hpo_id": "HP:0000407",
            "hpo_name": "Sensorineural hearing impairment",
            "frequency": "HP:0040282",
            "frequency_label": "Frequent, 30\\u201379% of affected individuals"
          },
          {
            "hpo_id": "HP:0002023",
            "hpo_name": "Anal atresia",
            "frequency": "HP:0040282",
            "frequency_label": "Frequent, 30\\u201379% of affected individuals"
          }
        ],
        "features_reported_absent": [],
        "features_not_listed": [
          {
            "hpo_id": "HP:0001199",
            "hpo_name": "Triphalangeal thumb"
          }
        ],
        "inheritance": [],
        "variants": [
          {
            "variant": "15:1002 C>T",
            "gene": "UBR1",
            "genotype": "1/1",
            "copies": "both"
          }
        ],
        "recessive_statement": null,
        "source": "HPO v2026-09-01"
      }
    ],
    "genes_without_finding": [
      {
        "gene": "HBB",
        "reason": "in the source, but no disease of this gene lists a given feature"
      }
    ],
    "sample_read": "synthetic_child",
    "other_samples_not_read": 0,
    "no_calls_left_out": 0,
    "genes_given": null
  }
}\
"""})
