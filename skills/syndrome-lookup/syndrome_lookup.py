#!/usr/bin/env python3
"""syndrome-lookup: which diseases link the genes carrying a variant to the given HPO features.

A lookup in one public file (HPO genes_to_phenotype.txt). It ranks by a printed count only,
and makes no statement about what a variant does or what a person has.
"""

from __future__ import annotations

import argparse
import csv
import functools
import gzip
import html
import re
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SKILL_DIR.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from clawbio.common.checksums import sha256_file  # noqa: E402
from clawbio.common.html_report import HtmlReportBuilder, write_html_report  # noqa: E402
from clawbio.common.report import DISCLAIMER, Dataset, skill_version, write_result_json  # noqa: E402
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)
from clawbio.common.textio import write_text_lf_atomic  # noqa: E402

SKILL = "syndrome-lookup"
VERSION = skill_version(__file__)
HPO_RELEASE = "v2026-09-01"
HPO_FILE = SKILL_DIR / "reference" / f"genes_to_phenotype.{HPO_RELEASE}.txt.gz"
SOURCE = f"HPO {HPO_RELEASE}"
HPO_DATASET = Dataset("https://github.com", "obophenotype/human-phenotype-ontology/genes_to_phenotype.txt", HPO_RELEASE)
RECESSIVE = "HP:0000007"
DEMO_VCF = SKILL_DIR / "demo" / "synthetic_child.vcf"
DEMO_FEATURES = "HP:0002023,HP:0001199,HP:0000407"
# Labels of the HPO frequency terms, from the HPO documentation (reference/hpo_frequency_terms.md names
# the file and commit; a test checks this table against it). The term itself is always printed as given.
FREQUENCY_LABELS = {
    "HP:0040280": "Obligate, 100% of affected individuals",
    "HP:0040281": "Very frequent, 80–99% of affected individuals",
    "HP:0040282": "Frequent, 30–79% of affected individuals",
    "HP:0040283": "Occasional, 5–29% of affected individuals",
    "HP:0040284": "Very rare, 1–4% of affected individuals",
}
HPO_ID = re.compile(r"HP:\d{7}")
BOTH = {"1/1", "1|1"}
ONE = {"0/1", "1/0", "0|1", "1|0"}
ABSENT = {"0/0", "0|0"}
NO_CALL = {"./.", ".|.", "."}


class InputError(ValueError):
    """Input the skill refuses; the message names the reason."""


@functools.lru_cache(maxsize=1)
def load_table() -> tuple[dict[str, dict[str, dict[str, str]]], dict[str, str]]:
    """(gene -> disease id -> HPO id -> frequency as the file gives it, HPO id -> name)."""
    genes: dict[str, dict[str, dict[str, str]]] = {}
    names: dict[str, str] = {}
    with gzip.open(HPO_FILE, "rt", encoding="utf-8", newline="") as fh:
        rows = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        next(rows)  # ncbi_gene_id, gene_symbol, hpo_id, hpo_name, frequency, disease_id
        for _, gene, hpo_id, hpo_name, frequency, disease_id in rows:
            names[hpo_id] = hpo_name
            genes.setdefault(gene, {}).setdefault(disease_id, {})[hpo_id] = frequency
    return genes, names


def parse_features(text: str, names: dict[str, str]) -> list[str]:
    """HPO ids from a comma-separated list: checked, de-duplicated, sorted."""
    ids = {part.strip() for part in text.split(",")} - {""}
    if not ids:
        raise InputError("no features given")
    for hpo_id in sorted(ids):
        if not HPO_ID.fullmatch(hpo_id):
            raise InputError(f"'{hpo_id}' is not an HPO id (expected HP: and seven digits)")
        # shortcut: direct annotations only, so a valid HPO term that no gene is annotated to is refused
        # too; bundle the ontology (hp.obo) to tell the two apart and to match parent and child terms.
        if hpo_id not in names:
            raise InputError(f"{hpo_id} has no row in {SOURCE}: not an HPO id, or no gene is annotated to it")
    return sorted(ids)


def parse_genes(text: str) -> list[dict]:
    """Genes given without a variant file, from a comma-separated list: de-duplicated, sorted.
    Each is an entry with no variant, so a finding for it carries no variant and no copies sentence."""
    symbols = {part.strip() for part in text.split(",")} - {""}
    if not symbols:
        raise InputError("no genes given")
    return [{"variant": None, "gene": g, "genotype": "", "copies": "no variant file"} for g in sorted(symbols)]


def parse_vcf(text: str) -> list[dict]:
    """Variants the first sample carries, with the gene named in INFO and the copies from its genotype."""
    return read_vcf(text)[0]


def read_vcf(text: str) -> tuple[list[dict], dict]:
    """(variants the first sample carries, which sample was read and how many no-calls were skipped)."""
    variants: list[dict] = []
    facts: dict = {"sample": None, "other_samples": 0, "no_calls": 0}
    seen_header = False
    for number, line in enumerate(text.splitlines(), start=1):
        if line.startswith("##") or not line.strip():
            continue
        if line.startswith("#CHROM"):
            seen_header = True
            # shortcut: the first sample column is read and named in the report; add a --sample flag
            # (with a metadata.runtime block) when family files are a routine input.
            samples = line.split("\t")[9:]
            facts["sample"] = samples[0] if samples else None
            facts["other_samples"] = max(len(samples) - 1, 0)
            continue
        if not seen_header:
            raise InputError("no #CHROM header line")
        cols = line.split("\t")
        if len(cols) < 8:
            raise InputError(f"line {number} has {len(cols)} columns, a VCF data line needs at least 8")
        # shortcut: reads the gene from INFO GENE=<symbol> only; add ANN (SnpEff) and CSQ (VEP) parsing,
        # or a coordinate lookup, when real annotated files are the input.
        gene = next((kv[5:] for kv in cols[7].split(";") if kv.startswith("GENE=")), "")
        genotype = ""
        if len(cols) > 9 and "GT" in cols[8].split(":"):
            sample = cols[9].split(":")
            index = cols[8].split(":").index("GT")
            genotype = sample[index] if index < len(sample) else ""
        if genotype in ABSENT:
            continue
        if genotype in NO_CALL:  # the position was not read in this sample: not a carried variant
            facts["no_calls"] += 1
            continue
        copies = "both" if genotype in BOTH else "one" if genotype in ONE else "not stated"
        variants.append({
            "variant": f"{cols[0]}:{cols[1]} {cols[3]}>{cols[4]}",
            "gene": gene,
            "genotype": genotype,
            "copies": copies,
        })
    if not seen_header:
        raise InputError("no #CHROM header line")
    return variants, facts


def recessive_statement(variants: list[dict]) -> str:
    """What the file shows about copies, for a disease the source lists as autosomal recessive."""
    mode = "the source lists this disease as autosomal recessive"
    if any(v["copies"] == "both" for v in variants):
        return f"A variant is on both copies, and {mode}."
    if len(variants) > 1:
        return f"{len(variants)} variants in this gene; the file does not show whether they are on the same copy; {mode}."
    if variants[0]["copies"] == "one":
        return f"The variant is on one copy; {mode}."
    return f"The file does not state how many copies carry the variant; {mode}."


def lookup(variants: list[dict], features: list[str], genes: dict, names: dict) -> tuple[list[dict], list[dict]]:
    """(findings, genes without a finding). A finding is a gene with a variant, one of its disease ids,
    and at least one given feature listed for that disease with a frequency that is not 0/N."""
    by_gene: dict[str, list[dict]] = {}
    for v in variants:
        if v["gene"]:
            by_gene.setdefault(v["gene"], []).append(v)
    findings: list[dict] = []
    without: list[dict] = []
    for gene in sorted(by_gene):
        if gene not in genes:
            without.append({"gene": gene, "reason": "not in the source"})
            continue
        found = False
        for disease_id, rows in sorted(genes[gene].items()):
            given = [(h, rows[h]) for h in features if h in rows]
            listed = [{"hpo_id": h, "hpo_name": names[h], "frequency": f, "frequency_label": FREQUENCY_LABELS.get(f)}
                      for h, f in given if not f.startswith("0/")]
            if not listed:
                continue
            found = True
            recessive = RECESSIVE in rows
            carried = [v for v in by_gene[gene] if v["variant"]]  # empty for a gene given without a variant file
            findings.append({
                "gene": gene,
                "disease_id": disease_id,
                "features_listed": listed,
                "features_reported_absent": [{"hpo_id": h, "hpo_name": names[h], "frequency": f} for h, f in given if f.startswith("0/")],
                "features_not_listed": [{"hpo_id": h, "hpo_name": names[h]} for h in features if h not in rows],
                "inheritance": [{"hpo_id": h, "hpo_name": names[h]} for h in sorted(rows) if names[h].endswith("inheritance")],
                "variants": carried,
                "recessive_statement": recessive_statement(carried) if recessive and carried else None,
                "source": SOURCE,
            })
        if not found:
            without.append({"gene": gene, "reason": "in the source, but no disease of this gene lists a given feature"})
    findings.sort(key=lambda f: (-len(f["features_listed"]), f["gene"], f["disease_id"]))
    return findings, without


COPIES_TEXT = {"both": "on both copies", "one": "on one copy", "not stated": "copies not stated in the file"}


def report_parts(source_name: str, variants: list[dict], facts: dict, features: list[str], names: dict,
                 genes_given: list[str] | None) -> dict:
    """The wording both report files share, so report.md and report.html cannot say different things.
    genes_given is the gene list when no variant file was read; the wording then never mentions copies."""
    listed = "; ".join(f"{h} {names[h]}" for h in features)
    source = f"genes_to_phenotype.txt, {SOURCE}, Human Phenotype Ontology Consortium, content unaltered"
    if genes_given is None:
        unnamed = sum(1 for v in variants if not v["gene"])
        others = facts["other_samples"]
        sample = (f"{facts['sample']}, the first sample column ({others} other sample column{'' if others == 1 else 's'} not read)"
                  if facts["sample"] else "none, the file has no sample column")
        return {
            "opening": [
                "**Research use only.** This report lists what one public source states about the genes that carry a",
                "variant and the features given. It does not say that the person has any disease, and it does not say",
                "what any variant does.",
            ],
            "read": [
                ("Variants", "", f"{source_name} ({len(variants)} carried by the sample, {unnamed} with no gene name, "
                             f"{facts['no_calls']} without a genotype call left out)"),
                ("Sample read", "", sample),
                ("Features given", f" ({len(features)})", listed),
                ("Source", "", source),
            ],
            "nothing": f"No gene carrying a variant in this file is linked in {SOURCE} to any of the given features.",
            "without_heading": "Genes with a variant and no finding",
            "finding_is": "- A finding is one gene with a variant, one disease id of that gene, and at least one given feature",
            "read_as": "- The gene name and the genotype are read from the variant file as given. No variant is assessed.",
        }
    return {
        "opening": [
            "**Research use only.** This report lists what one public source states about the genes given and the",
            "features given. No variant file was read. It does not say that the person has any disease, and it",
            "does not say what any variant does.",
        ],
        "read": [
            ("Genes given", f" ({len(genes_given)}), no variant file", ", ".join(genes_given)),
            ("Features given", f" ({len(features)})", listed),
            ("Source", "", source),
        ],
        "nothing": f"None of the genes given is linked in {SOURCE} to any of the given features.",
        "without_heading": "Genes given with no finding",
        "finding_is": "- A finding is one gene given, one disease id of that gene, and at least one given feature",
        "read_as": "- The gene names are read as given. No variant file was read, so nothing is said about any variant.",
    }


NOTHING_MORE = "An empty result does not exclude a genetic cause; the source lists only published gene-disease links."
TABLE_HEADERS = ["Feature", "In the source for this disease id", "Frequency as the source gives it", "Source"]


def how_to_read(parts: dict) -> list[str]:
    return [
        parts["finding_is"],
        "  listed for that disease id. Findings are ordered by the count in each heading, then by name.",
        "- Disease ids are shown exactly as the source gives them. Two ids of one gene are never merged.",
        "- A frequency is a count of patients (9/21), an HPO frequency term, a percentage, or a dash where the",
        "  source gives none. It is printed as given. The words in brackets after a frequency term are its",
        "  label and range in the HPO documentation (docs/annotations/frequency.md), added for reading.",
        "- Only direct annotations are matched: a broader or narrower HPO term than the one in the source",
        "  does not match.",
        parts["read_as"],
    ]


def finding_heading(number: int, f: dict, features: list[str]) -> str:
    return f"{number}. {f['gene']}, {f['disease_id']}: {len(f['features_listed'])} of {len(features)} given features listed"


def finding_rows(f: dict) -> list[list[str]]:
    """One table row per given feature: listed, reported absent, then not listed."""
    rows = [[f"{x['hpo_id']} {x['hpo_name']}", "listed",
             x["frequency"] + (f" ({x['frequency_label']})" if x["frequency_label"] else ""), SOURCE] for x in f["features_listed"]]
    rows += [[f"{x['hpo_id']} {x['hpo_name']}", "reported in none of the patients counted", x["frequency"], SOURCE]
             for x in f["features_reported_absent"]]
    rows += [[f"{x['hpo_id']} {x['hpo_name']}", "not listed", "", SOURCE] for x in f["features_not_listed"]]
    return rows


def finding_notes(f: dict, genes_given: list[str] | None) -> list[tuple[str, str]]:
    """(label, text) lines under a finding's table."""
    mode = "; ".join(f"{m['hpo_name']} ({m['hpo_id']})" for m in f["inheritance"]) or "not stated in this file for this disease id"
    notes = [("Inheritance as the source states it", f"{mode} ({SOURCE})")]
    notes += [("Variant in the file", f"{v['variant']}, {COPIES_TEXT[v['copies']]}"
               + (f" (genotype {v['genotype']})" if v["genotype"] else "")) for v in f["variants"]]
    if genes_given is not None:
        notes.append(("Gene given, no variant file", f"no variant or genotype was read for {f['gene']}"))
    if f["recessive_statement"]:
        notes.append(("Copies and mode", f["recessive_statement"]))
    return notes


def write_report(output_dir: Path, parts: dict, features: list[str], findings: list[dict], without: list[dict],
                 genes_given: list[str] | None = None) -> None:
    lines = ["# Syndrome Lookup Report", "", *parts["opening"], ""]
    lines += [f"**{label}**{count}: {text}" for label, count, text in parts["read"]]
    lines += ["", f"## Findings ({len(findings)})", ""]
    if not findings:
        lines += [parts["nothing"], "", NOTHING_MORE, ""]
    for number, f in enumerate(findings, start=1):
        lines += [f"### {finding_heading(number, f, features)}", "", "| " + " | ".join(TABLE_HEADERS) + " |",
                  "|---------|-----------------------------------|----------------------------------|--------|"]
        lines += [f"| {feature} | {status} | {frequency + ' ' if frequency else ''}| {source} |"
                  for feature, status, frequency, source in finding_rows(f)]
        lines += ["", *[f"- **{label}**: {text}" for label, text in finding_notes(f, genes_given)], ""]
    if without:
        lines += [f"## {parts['without_heading']}", ""]
        lines += [f"- {w['gene']}: {w['reason']} ({SOURCE})" for w in without]
        lines.append("")
    lines += ["## How to read this", "", *how_to_read(parts), "", f"*{DISCLAIMER}*", ""]
    write_text_lf_atomic(output_dir / "report.md", "\n".join(lines))


def write_html(output_dir: Path, parts: dict, features: list[str], findings: list[dict], without: list[dict],
               genes_given: list[str] | None = None) -> None:
    """report.html: the content of report.md, in the same order, on ClawBio's shared page."""
    esc = html.escape
    page = HtmlReportBuilder("Syndrome Lookup Report", SKILL)
    page.add_header_block("Syndrome Lookup Report", f"Research use only. Source: {SOURCE}")
    page.add_alert_box("info", "Research use only", " ".join(parts["opening"]).removeprefix("**Research use only.** "))
    page.add_metadata({label + count: text for label, count, text in parts["read"]})
    page.add_section(f"Findings ({len(findings)})")
    if not findings:
        page.add_paragraph(parts["nothing"]).add_paragraph(NOTHING_MORE)
    for number, f in enumerate(findings, start=1):
        page.add_section(finding_heading(number, f, features), level=3)
        page.add_table(TABLE_HEADERS, finding_rows(f))
        page.add_raw_html("<ul>" + "".join(f"<li><strong>{esc(label)}:</strong> {esc(text)}</li>"
                                           for label, text in finding_notes(f, genes_given)) + "</ul>")
    if without:
        page.add_section(parts["without_heading"])
        page.add_raw_html("<ul>" + "".join(f"<li>{esc(w['gene'])}: {esc(w['reason'])} ({SOURCE})</li>" for w in without) + "</ul>")
    page.add_section("How to read this")
    bullets = "\n".join(how_to_read(parts)).replace("\n  ", " ").split("\n")
    page.add_raw_html("<ul>" + "".join(f"<li>{esc(b.removeprefix('- '))}</li>" for b in bullets) + "</ul>")
    page.add_disclaimer()
    page.add_footer_block(SKILL, VERSION)
    write_html_report(output_dir, "report.html", page.render())


def write_reproducibility(output_dir: Path, input_path: Path | None, features: str, demo: bool, genes: str = "") -> None:
    """Written last, so the checksums cover every other output."""
    repro = output_dir / "reproducibility"
    outputs = sorted(p for p in output_dir.rglob("*") if p.is_file() and repro not in p.parents)
    source: list[str | ReproPath] = ["--genes", genes] if input_path is None else ["--input", ReproPath(input_path)]
    replay: list[str | ReproPath] = ["--demo"] if demo else [*source, "--features", features]
    replay += ["--output", ReproPath(output_dir, anchor="output_dir")]
    commands = write_portable_commands_sh(
        output_dir,
        ReproCommand(
            script_path=Path("skills/syndrome-lookup/syndrome_lookup.py"),
            args=replay,
            comment="Reproduce this syndrome-lookup run",
        ),
        repo_root=PROJECT_ROOT,
    )
    environment = write_environment_yml(output_dir, env_name="clawbio-syndrome-lookup", pip_deps=[])
    write_checksums([*outputs, commands, environment], output_dir, anchor=output_dir)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Diseases that link genes carrying a variant to given HPO features")
    parser.add_argument("--input", type=Path, help="VCF file with the gene named in INFO as GENE=<symbol>")
    parser.add_argument("--genes", help="Gene symbols, comma-separated, in place of --input: no variant file is read")
    parser.add_argument("--features", help="HPO ids, comma-separated, for example HP:0002023,HP:0001199")
    parser.add_argument("--output", type=Path, required=True, help="Output directory")
    parser.add_argument("--demo", action="store_true", help="Run on the bundled synthetic VCF and features")
    args = parser.parse_args(argv)

    input_path: Path | None
    if args.demo:
        input_path, features_text = DEMO_VCF, DEMO_FEATURES
    elif args.genes is not None and args.input is not None:
        print("error: --genes and --input cannot be given together", file=sys.stderr)
        return 2
    elif args.genes is None and args.input is None:
        print("error: --input or --genes is required unless --demo is given", file=sys.stderr)
        return 2
    elif args.features is None:
        print("error: --features is required unless --demo is given", file=sys.stderr)
        return 2
    else:
        input_path, features_text = args.input, args.features

    genes, names = load_table()
    genes_given: list[str] | None = None
    try:
        features = parse_features(features_text, names)
        if input_path is None:
            variants, facts = parse_genes(args.genes), {"sample": None, "other_samples": 0, "no_calls": 0}
            genes_given = [v["gene"] for v in variants]
        else:
            variants, facts = read_vcf(input_path.read_text())
    except (OSError, UnicodeDecodeError) as exc:
        print(f"error: cannot read {args.input.name if args.input else DEMO_VCF.name}: {exc}", file=sys.stderr)
        return 2
    except InputError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    findings, without = lookup(variants, features, genes, names)
    output_dir = args.output.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    parts = report_parts(input_path.name if input_path else "", variants, facts, features, names, genes_given)
    write_report(output_dir, parts, features, findings, without, genes_given)
    write_html(output_dir, parts, features, findings, without, genes_given)
    write_result_json(
        output_dir, SKILL, VERSION,
        summary={"findings": len(findings), "features_given": len(features), "variants_carried": 0 if input_path is None else len(variants)},
        data={
            "features": [{"hpo_id": h, "hpo_name": names[h]} for h in features],
            "findings": findings,
            "genes_without_finding": without,
            "sample_read": facts["sample"],
            "other_samples_not_read": facts["other_samples"],
            "no_calls_left_out": facts["no_calls"],
            "genes_given": genes_given,  # null when a variant file was read
        },
        input_checksum=sha256_file(input_path) if input_path else "",  # a gene list is no file: it is in data.genes_given
        datasets=[HPO_DATASET],
    )
    write_reproducibility(output_dir, input_path.resolve() if input_path else None, ",".join(features),
                          demo=args.demo, genes=",".join(genes_given or []))
    print(f"Report: {output_dir / 'report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
