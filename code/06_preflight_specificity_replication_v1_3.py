#!/usr/bin/env python3
"""Result-blind preflight for PRJ-2026-008 Specificity Replication Gate v1.3.

The script verifies the four user-authorized processed datasets, reconstructs
sample/treatment/replicate mappings from GEO metadata, audits species and gene
identifier mappings, checks author normalization declarations and structural
value properties, and counts frozen hUSI/SenMayo gene coverage.

It deliberately does not load hUSI weights, calculate either model score,
compare treatment groups, estimate contrasts, or read clinical outcomes.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import re
from collections import OrderedDict
from dataclasses import dataclass
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
DATA = PROJECT / "data"
OUTPUT = PROJECT / "outputs" / "specificity_replication_v1_3_preflight"
DOWNLOAD_MANIFEST = DATA / "specificity_replication_v1_3_download_manifest.tsv"
DATASET_SPEC = DATA / "specificity_replication_v1_3_dataset_spec.tsv"
CONTRAST_MANIFEST = DATA / "specificity_replication_v1_3_contrast_manifest.tsv"
HUSI_SOURCE = (
    ROOT
    / "raw"
    / "code"
    / "PRJ-2026-008"
    / "HUSI-hUSI"
    / "sc"
    / "SenOCLR_features.csv"
)
HGNC_SOURCE = (
    ROOT
    / "raw"
    / "gene-sets"
    / "PRJ-2026-008"
    / "HGNC"
    / "hgnc_complete_set_2026-07-28.txt"
)
SENMAYO_SOURCE = next(
    (ROOT / "projects" / "active").glob("PRJ-2026-006-*/data/score_manifest.tsv")
)

EXPECTED_HUSI_SHA256 = (
    "ED5E7E6796F902B40E57ABEE8C5396142E1CFFDB60E26F22375D9DC306116AD1"
)
EXPECTED_HGNC_SHA256 = (
    "84DDFFCBDB7761B065C8C45E4FC7F626C3BF055B3AB054DBF039AC738A935170"
)
EXPECTED_SENMAYO_SHA256 = (
    "58C2C9C91D432298EBFCDD6A7F3AE6D1FD61E78F8082BE074B9DB809E3074F36"
)
HUSI_TOTAL = 13_346
HUSI_MINIMUM = 10_677
SENMAYO_TOTAL = 125
SENMAYO_MINIMUM = 100
EXPECTED_SAMPLE_COUNTS = {
    "GSE153123": 6,
    "GSE17546": 12,
    "GSE61110": 3,
    "GSE162175": 32,
}


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write an empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


@dataclass
class ValueAudit:
    count: int = 0
    finite: bool = True
    nonnegative: bool = True
    integer_like: bool = True
    positive_sum: float = 0.0
    first_value: float | None = None
    has_second_distinct_value: bool = False

    def add(self, raw: str) -> None:
        value = float(raw)
        self.count += 1
        if not math.isfinite(value):
            self.finite = False
            return
        if value < 0:
            self.nonnegative = False
        if abs(value - round(value)) > 1e-9:
            self.integer_like = False
        self.positive_sum += value
        if self.first_value is None:
            self.first_value = value
        elif value != self.first_value:
            self.has_second_distinct_value = True


def load_hgnc() -> tuple[set[str], dict[str, str], dict[str, str]]:
    if sha256_file(HGNC_SOURCE) != EXPECTED_HGNC_SHA256:
        raise RuntimeError("Frozen HGNC source hash mismatch.")
    approved: set[str] = set()
    alias_to_approved: dict[str, str] = {}
    ensembl_to_approved: dict[str, str] = {}
    with HGNC_SOURCE.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            symbol = row["symbol"].strip().upper()
            if row["status"] != "Approved" or not symbol:
                continue
            approved.add(symbol)
            ensembl = row["ensembl_gene_id"].strip().split(".", 1)[0]
            if ensembl:
                ensembl_to_approved[ensembl] = symbol
            for field in ("alias_symbol", "prev_symbol"):
                for alias in row[field].split("|"):
                    alias = alias.strip().upper()
                    if alias and alias not in alias_to_approved:
                        alias_to_approved[alias] = symbol
    return approved, alias_to_approved, ensembl_to_approved


def load_model_gene_names() -> tuple[set[str], set[str]]:
    if sha256_file(HUSI_SOURCE) != EXPECTED_HUSI_SHA256:
        raise RuntimeError("Frozen hUSI source hash mismatch.")
    if sha256_file(SENMAYO_SOURCE) != EXPECTED_SENMAYO_SHA256:
        raise RuntimeError("Frozen SenMayo source hash mismatch.")
    with HUSI_SOURCE.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        gene_index = header.index("Gene")
        husi = {
            row[gene_index].strip().upper()
            for row in reader
            if row[gene_index].strip()
        }
    senmayo = {
        row["gene"].strip().upper()
        for row in read_tsv(SENMAYO_SOURCE)
        if row["signature"] == "SenMayo" and row["gene"].strip()
    }
    if len(husi) != HUSI_TOTAL or len(senmayo) != SENMAYO_TOTAL:
        raise RuntimeError("Frozen model gene count mismatch.")
    return husi, senmayo


def canonicalize_symbol(
    token: str,
    approved: set[str],
    alias_to_approved: dict[str, str],
) -> str | None:
    candidate = token.strip().strip('"').upper()
    if not candidate or candidate in {"---", "NA", "N/A", "NULL"}:
        return None
    if candidate in approved:
        return candidate
    return alias_to_approved.get(candidate)


def symbols_from_annotation(
    value: str,
    approved: set[str],
    alias_to_approved: dict[str, str],
) -> set[str]:
    symbols: set[str] = set()
    for token in re.split(r"\s*///\s*|\s*//\s*|[;,|]", value):
        canonical = canonicalize_symbol(token, approved, alias_to_approved)
        if canonical:
            symbols.add(canonical)
    return symbols


def parse_soft(
    path: Path,
    approved: set[str],
    alias_to_approved: dict[str, str],
    read_sample_tables: bool,
) -> tuple[
    str,
    dict[str, set[str]],
    OrderedDict[str, dict[str, object]],
    list[str],
]:
    platform_id = ""
    probe_to_symbols: dict[str, set[str]] = {}
    samples: OrderedDict[str, dict[str, object]] = OrderedDict()
    processing: list[str] = []
    current_sample: str | None = None

    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
        iterator = iter(handle)
        for raw_line in iterator:
            line = raw_line.rstrip("\r\n")
            if line.startswith("^PLATFORM = "):
                platform_id = line.split(" = ", 1)[1].strip()
                continue
            if line.lower() == "!platform_table_begin":
                header = next(iterator).rstrip("\r\n").split("\t")
                id_index = header.index("ID")
                symbol_candidates = [
                    "GENE_SYMBOL",
                    "Gene Symbol",
                    "gene_assignment",
                ]
                symbol_column = next(
                    (name for name in symbol_candidates if name in header), None
                )
                symbol_index = header.index(symbol_column) if symbol_column else None
                for platform_line in iterator:
                    platform_line = platform_line.rstrip("\r\n")
                    if platform_line.lower() == "!platform_table_end":
                        break
                    fields = platform_line.split("\t")
                    if len(fields) <= id_index:
                        continue
                    probe = fields[id_index].strip().strip('"')
                    symbols: set[str] = set()
                    if symbol_index is not None and len(fields) > symbol_index:
                        symbols = symbols_from_annotation(
                            fields[symbol_index], approved, alias_to_approved
                        )
                    probe_to_symbols[probe] = symbols
                continue
            if line.startswith("^SAMPLE = "):
                current_sample = line.split(" = ", 1)[1].strip()
                samples[current_sample] = {
                    "gsm": current_sample,
                    "title": "",
                    "organism": "",
                    "platform": "",
                    "source": "",
                    "characteristics": [],
                    "treatment": [],
                    "sample_probe_ids": set(),
                    "value_audit": ValueAudit(),
                }
                continue
            if current_sample and line.startswith("!Sample_") and " = " in line:
                key, value = line.split(" = ", 1)
                if key == "!Sample_title":
                    samples[current_sample]["title"] = value
                elif key == "!Sample_organism_ch1":
                    samples[current_sample]["organism"] = value
                elif key == "!Sample_platform_id":
                    samples[current_sample]["platform"] = value
                elif key == "!Sample_source_name_ch1":
                    samples[current_sample]["source"] = value
                elif key == "!Sample_characteristics_ch1":
                    samples[current_sample]["characteristics"].append(value)
                elif key == "!Sample_treatment_protocol_ch1":
                    samples[current_sample]["treatment"].append(value)
                elif key == "!Sample_data_processing":
                    if value not in processing:
                        processing.append(value)
                continue
            if current_sample and line.lower() == "!sample_table_begin":
                header = next(iterator).rstrip("\r\n").split("\t")
                if not read_sample_tables:
                    for table_line in iterator:
                        if table_line.rstrip("\r\n").lower() == "!sample_table_end":
                            break
                    continue
                id_index = header.index("ID_REF")
                value_index = header.index("VALUE")
                audit = samples[current_sample]["value_audit"]
                probe_ids = samples[current_sample]["sample_probe_ids"]
                assert isinstance(audit, ValueAudit)
                assert isinstance(probe_ids, set)
                for table_line in iterator:
                    table_line = table_line.rstrip("\r\n")
                    if table_line.lower() == "!sample_table_end":
                        break
                    fields = table_line.split("\t")
                    probe_ids.add(fields[id_index].strip().strip('"'))
                    audit.add(fields[value_index])
    return platform_id, probe_to_symbols, samples, processing


def parse_series_matrix(
    path: Path,
) -> tuple[list[str], set[str], dict[str, ValueAudit]]:
    sample_ids: list[str] = []
    feature_ids: set[str] = set()
    audits: dict[str, ValueAudit] = {}
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
        iterator = iter(handle)
        for raw_line in iterator:
            line = raw_line.rstrip("\r\n")
            if line.lower() != "!series_matrix_table_begin":
                continue
            header = next(iterator)
            fields = next(csv.reader([header], delimiter="\t"))
            sample_ids = [field.strip().strip('"') for field in fields[1:]]
            audits = {sample: ValueAudit() for sample in sample_ids}
            for matrix_line in iterator:
                matrix_line = matrix_line.rstrip("\r\n")
                if matrix_line.lower() == "!series_matrix_table_end":
                    break
                row = next(csv.reader([matrix_line], delimiter="\t"))
                if len(row) != len(fields):
                    raise ValueError(f"Column mismatch in {path.name}")
                feature_ids.add(row[0].strip().strip('"'))
                for sample, raw in zip(sample_ids, row[1:]):
                    audits[sample].add(raw.strip().strip('"'))
            break
    if not sample_ids or not feature_ids:
        raise RuntimeError(f"No matrix table found in {path}")
    return sample_ids, feature_ids, audits


def parse_count_matrix(
    path: Path,
) -> tuple[list[str], set[str], dict[str, ValueAudit]]:
    feature_ids: set[str] = set()
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="strict") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if header[0] != "ID":
            raise ValueError("GSE162175 count matrix does not begin with ID.")
        sample_ids = [value.strip() for value in header[1:]]
        audits = {sample: ValueAudit() for sample in sample_ids}
        for row in reader:
            if len(row) != len(header):
                raise ValueError("GSE162175 count matrix column mismatch.")
            feature_ids.add(row[0].strip().split(".", 1)[0])
            for sample, raw in zip(sample_ids, row[1:]):
                audits[sample].add(raw)
    return sample_ids, feature_ids, audits


def parse_replicate(title: str) -> str:
    match = re.search(r"(?:rep)?(\d+)$", title, flags=re.IGNORECASE)
    if not match:
        raise ValueError(f"Cannot parse replicate from {title}")
    return match.group(1)


def sample_group(dataset: str, title: str) -> tuple[str, str, str]:
    if dataset == "GSE153123":
        group = "RB7LP" if "_RB7LP_" in title else "control"
        return group, parse_replicate(title), "independent_biological_replicate"
    if dataset == "GSE17546":
        clone = title.split(" ", 1)[0]
        state = "senescent" if "senescen" in title.lower() else "immortal"
        return (
            f"{clone}_{state}",
            parse_replicate(title),
            "within_clone_culture_replicate",
        )
    if dataset == "GSE61110":
        dose_match = re.search(r"_(0|10|100)etoposide$", title)
        if not dose_match:
            raise ValueError(f"Cannot parse etoposide dose from {title}")
        return f"etoposide_{dose_match.group(1)}uM", "1", "single_array"
    if dataset == "GSE162175":
        lowered = title.lower()
        if "control" in lowered:
            group = "growing_control"
        elif "quiesc" in lowered:
            group = "quiescence"
        elif "doxo" in lowered:
            group = "doxorubicin_senescence"
        elif re.search(r"(?:^|_)eto_", lowered):
            group = "etoposide_senescence"
        elif "palbo" in lowered:
            group = "palbociclib_senescence"
        elif "irrad" in lowered:
            group = "irradiation_senescence"
        elif "iras_pos" in lowered:
            group = "RAS_OIS"
        elif "iras_neg" in lowered:
            group = "RAS_negative_control"
        else:
            raise ValueError(f"Cannot parse GSE162175 group from {title}")
        return group, parse_replicate(title), "independent_biological_replicate"
    raise ValueError(dataset)


def map_matrix_sample_to_metadata(
    dataset: str,
    matrix_sample: str,
    samples: OrderedDict[str, dict[str, object]],
) -> dict[str, object]:
    if matrix_sample in samples:
        return samples[matrix_sample]
    title_map = {str(row["title"]): row for row in samples.values()}
    if matrix_sample in title_map:
        return title_map[matrix_sample]
    if dataset == "GSE162175" and matrix_sample.startswith("IMR90_iRas_"):
        alias = matrix_sample.removeprefix("IMR90_")
        if alias in title_map:
            return title_map[alias]
    raise KeyError(f"No GEO metadata mapping for {dataset} sample {matrix_sample}")


def audit_normalization(
    audits: dict[str, ValueAudit],
    frozen_transform: str,
) -> tuple[bool, str, str, str, str]:
    finite = all(item.finite for item in audits.values())
    nonnegative = all(item.nonnegative for item in audits.values())
    integer_like = all(item.integer_like for item in audits.values())
    nonconstant = all(item.has_second_distinct_value for item in audits.values())
    positive_libraries = all(item.positive_sum > 0 for item in audits.values())
    if frozen_transform == "log1p_cpm":
        gate = (
            finite
            and nonnegative
            and integer_like
            and nonconstant
            and positive_libraries
        )
    elif frozen_transform == "author_normalized_as_is":
        gate = finite and nonconstant
    else:
        raise ValueError(f"Unknown frozen transform {frozen_transform}")
    return (
        gate,
        "PASS" if finite else "FAIL",
        "PASS" if nonnegative else "FAIL",
        "PASS" if integer_like else "NOT_INTEGER_OR_FAIL",
        "PASS" if nonconstant else "FAIL",
    )


def main() -> None:
    downloads = read_tsv(DOWNLOAD_MANIFEST)
    specs = {row["dataset"]: row for row in read_tsv(DATASET_SPEC)}
    contrasts = read_tsv(CONTRAST_MANIFEST)
    if len(contrasts) != 13:
        raise RuntimeError("Frozen v1.3 contrast count is not 13.")

    download_audit: list[dict[str, object]] = []
    for row in downloads:
        path = ROOT / row["relative_path"]
        actual_hash = sha256_file(path)
        actual_bytes = path.stat().st_size
        passed = (
            actual_hash == row["sha256"].upper()
            and actual_bytes == int(row["bytes"])
        )
        download_audit.append(
            {
                "dataset": row["dataset"],
                "file_role": row["file_role"],
                "relative_path": row["relative_path"],
                "bytes": actual_bytes,
                "sha256": actual_hash,
                "integrity_gate": "PASS" if passed else "FAIL",
            }
        )
    if any(row["integrity_gate"] != "PASS" for row in download_audit):
        raise RuntimeError("Downloaded file integrity gate failed.")

    approved, alias_to_approved, ensembl_to_approved = load_hgnc()
    husi_genes, senmayo_genes = load_model_gene_names()

    dataset_audits: list[dict[str, object]] = []
    normalization_audits: list[dict[str, object]] = []
    coverage_rows: list[dict[str, object]] = []
    coverage_diagnostics: list[dict[str, object]] = []
    sample_rows: list[dict[str, object]] = []

    for dataset in ("GSE153123", "GSE17546", "GSE61110", "GSE162175"):
        spec = specs[dataset]
        dataset_dir = (
            ROOT
            / "raw"
            / "public"
            / "PRJ-2026-008"
            / "specificity_replication_v1_3"
            / dataset
        )
        soft_path = dataset_dir / f"{dataset}_family.soft.gz"
        (
            platform,
            probe_to_symbols,
            samples,
            processing,
        ) = parse_soft(
            soft_path,
            approved,
            alias_to_approved,
            read_sample_tables=dataset == "GSE153123",
        )

        if dataset == "GSE153123":
            matrix_samples = list(samples)
            sample_probe_sets = [
                set(row["sample_probe_ids"]) for row in samples.values()
            ]
            if not sample_probe_sets or any(
                probe_set != sample_probe_sets[0]
                for probe_set in sample_probe_sets[1:]
            ):
                raise RuntimeError("GSE153123 sample feature sets are not identical.")
            feature_ids = sample_probe_sets[0]
            value_audits = {
                gsm: row["value_audit"] for gsm, row in samples.items()
            }
        elif dataset in {"GSE17546", "GSE61110"}:
            matrix_path = dataset_dir / f"{dataset}_series_matrix.txt.gz"
            matrix_samples, feature_ids, value_audits = parse_series_matrix(
                matrix_path
            )
        else:
            matrix_path = dataset_dir / "GSE162175_Rawcounts.txt.gz"
            matrix_samples, feature_ids, value_audits = parse_count_matrix(
                matrix_path
            )

        mapped_symbols: set[str] = set()
        platform_symbols: set[str] = set()
        if dataset == "GSE162175":
            if not all(re.fullmatch(r"ENSG\d+", item) for item in feature_ids):
                raise RuntimeError("GSE162175 contains non-human-Ensembl gene IDs.")
            mapped_symbols = {
                ensembl_to_approved[item]
                for item in feature_ids
                if item in ensembl_to_approved
            }
            platform_symbols = set(mapped_symbols)
            feature_id_gate = True
        else:
            for symbols in probe_to_symbols.values():
                platform_symbols.update(symbols)
            for feature in feature_ids:
                mapped_symbols.update(probe_to_symbols.get(feature, set()))
            feature_id_gate = (
                len(feature_ids) > 10_000
                and len(mapped_symbols) > 8_000
                and all(feature in probe_to_symbols for feature in feature_ids)
            )

        mapped_metadata: list[dict[str, object]] = []
        for order, matrix_sample in enumerate(matrix_samples, start=1):
            metadata = map_matrix_sample_to_metadata(
                dataset, matrix_sample, samples
            )
            mapped_metadata.append(metadata)
            group, replicate, unit = sample_group(
                dataset, str(metadata["title"])
            )
            clone = (
                str(metadata["title"]).split(" ", 1)[0]
                if dataset == "GSE17546"
                else ""
            )
            sample_rows.append(
                {
                    "dataset": dataset,
                    "matrix_order": order,
                    "matrix_sample_id": matrix_sample,
                    "gsm": metadata["gsm"],
                    "sample_title": metadata["title"],
                    "organism": metadata["organism"],
                    "platform": metadata["platform"],
                    "treatment_group": group,
                    "replicate_label": replicate,
                    "clone_lineage": clone,
                    "analysis_unit": unit,
                    "included": "YES",
                }
            )

        organisms = {str(row["organism"]) for row in mapped_metadata}
        platforms = {str(row["platform"]) for row in mapped_metadata}
        species_gate = organisms == {"Homo sapiens"}
        platform_gate = platforms == {spec["platform"]} and platform == spec["platform"]
        sample_gate = (
            len(matrix_samples) == EXPECTED_SAMPLE_COUNTS[dataset]
            and len(matrix_samples) == len(set(matrix_samples))
            and len(mapped_metadata) == len(matrix_samples)
        )
        normalization_gate, finite_gate, nonnegative_gate, integer_gate, nonconstant_gate = (
            audit_normalization(value_audits, spec["frozen_pre_score_transform"])
        )
        husi_present = len(mapped_symbols & husi_genes)
        senmayo_present = len(mapped_symbols & senmayo_genes)
        husi_gate = husi_present >= HUSI_MINIMUM
        senmayo_gate = senmayo_present >= SENMAYO_MINIMUM
        structural_gate = all(
            [
                species_gate,
                platform_gate,
                sample_gate,
                feature_id_gate,
                normalization_gate,
            ]
        )
        if structural_gate and husi_gate and senmayo_gate:
            status = "PASS_DUAL_MODEL_PREFLIGHT"
        elif structural_gate and husi_gate:
            status = "PASS_HUSI_ONLY_SENMAYO_COVERAGE_FAIL"
        elif structural_gate and senmayo_gate:
            status = "PASS_SENMAYO_ONLY_HUSI_COVERAGE_FAIL"
        else:
            status = "FAIL_PREFLIGHT"

        dataset_audits.append(
            {
                "dataset": dataset,
                "construct_role": spec["construct_role"],
                "organism": "|".join(sorted(organisms)),
                "platform": platform,
                "sample_count": len(matrix_samples),
                "matrix_feature_ids": len(feature_ids),
                "current_hgnc_symbols_mapped": len(mapped_symbols),
                "species_gate": "PASS" if species_gate else "FAIL",
                "platform_gate": "PASS" if platform_gate else "FAIL",
                "sample_mapping_gate": "PASS" if sample_gate else "FAIL",
                "feature_id_gate": "PASS" if feature_id_gate else "FAIL",
                "normalization_gate": "PASS" if normalization_gate else "FAIL",
                "husi_coverage_gate": "PASS" if husi_gate else "FAIL",
                "senmayo_coverage_gate": "PASS" if senmayo_gate else "FAIL",
                "status": status,
            }
        )
        normalization_audits.append(
            {
                "dataset": dataset,
                "author_value_scale": spec["author_value_scale"],
                "frozen_pre_score_transform": spec[
                    "frozen_pre_score_transform"
                ],
                "finite_value_gate": finite_gate,
                "nonnegative_value_gate": nonnegative_gate,
                "integer_like_gate": (
                    integer_gate
                    if dataset == "GSE162175"
                    else "NOT_REQUIRED_AUTHOR_NORMALIZED"
                ),
                "per_sample_nonconstant_gate": nonconstant_gate,
                "author_processing_steps": " || ".join(processing),
                "normalization_gate": "PASS" if normalization_gate else "FAIL",
                "groupwise_distributions_compared": "NO",
            }
        )
        for model_id, model_genes, present, total, minimum, passed in (
            (
                "hUSI_rawrho_v1",
                husi_genes,
                husi_present,
                HUSI_TOTAL,
                HUSI_MINIMUM,
                husi_gate,
            ),
            (
                "SenMayo_rank_v1",
                senmayo_genes,
                senmayo_present,
                SENMAYO_TOTAL,
                SENMAYO_MINIMUM,
                senmayo_gate,
            ),
        ):
            coverage_rows.append(
                {
                    "dataset": dataset,
                    "model_id": model_id,
                    "genes_present": present,
                    "genes_total": total,
                    "minimum_genes": minimum,
                    "coverage_fraction": f"{present / total:.12f}",
                    "coverage_gate": "PASS" if passed else "FAIL",
                    "model_scores_computed": "NO",
                }
            )
            platform_present = model_genes & platform_symbols
            matrix_present = model_genes & mapped_symbols
            missing_from_matrix = model_genes - matrix_present
            removed_after_platform = platform_present - matrix_present
            coverage_diagnostics.append(
                {
                    "dataset": dataset,
                    "model_id": model_id,
                    "model_genes_on_platform_or_reference": len(platform_present),
                    "model_genes_in_processed_matrix": len(matrix_present),
                    "missing_from_processed_matrix_count": len(
                        missing_from_matrix
                    ),
                    "present_on_platform_but_absent_after_processing_count": len(
                        removed_after_platform
                    ),
                    "missing_gene_list": (
                        "|".join(sorted(missing_from_matrix))
                        if model_id == "SenMayo_rank_v1"
                        else "OMITTED_LARGE_LIST"
                    ),
                    "coverage_only_no_scores": "YES",
                }
            )

    write_tsv(OUTPUT / "download_integrity.tsv", download_audit)
    write_tsv(OUTPUT / "dataset_preflight.tsv", dataset_audits)
    write_tsv(OUTPUT / "normalization_audit.tsv", normalization_audits)
    write_tsv(OUTPUT / "sample_mapping.tsv", sample_rows)
    write_tsv(OUTPUT / "coverage.tsv", coverage_rows)
    write_tsv(OUTPUT / "coverage_diagnostics.tsv", coverage_diagnostics)

    sample_group_counts: dict[tuple[str, str], int] = {}
    for row in sample_rows:
        key = (str(row["dataset"]), str(row["treatment_group"]))
        sample_group_counts[key] = sample_group_counts.get(key, 0) + 1
    contrast_mapping_gate = True
    for row in contrasts:
        dataset = row["dataset"]
        for group in (row["target_group"], row["reference_group"]):
            if group in {"senescent_clone_pair", "immortal_clone_pair"}:
                continue
            if (dataset, group) not in sample_group_counts:
                contrast_mapping_gate = False

    all_structural = all(
        all(
            row[field] == "PASS"
            for field in (
                "species_gate",
                "platform_gate",
                "sample_mapping_gate",
                "feature_id_gate",
                "normalization_gate",
            )
        )
        for row in dataset_audits
    )
    all_husi = all(row["husi_coverage_gate"] == "PASS" for row in dataset_audits)
    dual_model_datasets = [
        row["dataset"]
        for row in dataset_audits
        if row["status"] == "PASS_DUAL_MODEL_PREFLIGHT"
    ]
    exact_hcc_core_gate = False
    ready = all_structural and all_husi and contrast_mapping_gate
    decision = {
        "project_id": "PRJ-2026-008",
        "protocol_id": "PRJ008_SPECIFICITY_REPLICATION_GATE_V1_3",
        "date": "2026-07-29",
        "scope": "result_blind_small_processed_matrix_preflight",
        "authorized_datasets": [
            "GSE153123",
            "GSE17546",
            "GSE61110",
            "GSE162175",
        ],
        "processed_matrix_dataset_count": 4,
        "downloaded_file_count": len(downloads),
        "raw_CEL_FASTQ_SRA_downloaded": False,
        "download_integrity_gate": "PASS",
        "species_gene_id_sample_normalization_gate": (
            "PASS" if all_structural else "FAIL"
        ),
        "dual_model_coverage_datasets": dual_model_datasets,
        "coverage_panel_gate": (
            "PARTIAL_GSE153123_HUSI_ONLY"
            if len(dual_model_datasets) == 3 and all_husi
            else "PASS_ALL_DUAL"
            if len(dual_model_datasets) == 4
            else "FAIL"
        ),
        "contrast_manifest_frozen": True,
        "frozen_contrast_count": len(contrasts),
        "effective_n_frozen": True,
        "contrast_to_sample_mapping_gate": (
            "PASS" if contrast_mapping_gate else "FAIL"
        ),
        "exact_hcc_core_specificity_replication_gate": "NOT_CLOSED_ZERO_PASS",
        "expression_values_read_for_structure_and_normalization_only": True,
        "groupwise_expression_or_score_direction_viewed": False,
        "husi_weight_values_used": False,
        "model_gene_names_loaded_for_coverage_only": True,
        "model_scores_computed": False,
        "group_effects_computed": False,
        "statistical_tests_computed": False,
        "outcomes_read": False,
        "ready_for_v1_3_score_execution_protocol_freeze": ready,
        "ready_for_v1_3_scoring_now": False,
        "decision": (
            "MODIFY_GO_FOR_TIERED_RESULT_BLIND_V1_3_SCORE_PROTOCOL_FREEZE"
            if ready
            else "HOLD_PREFLIGHT_FAILURE"
        ),
        "dataset_status": {
            row["dataset"]: row["status"] for row in dataset_audits
        },
        "prohibited_next_actions": [
            "do_not_score_before_v1_3_execution_protocol_is_frozen",
            "do_not_pool_HCC_sensitivity_descriptive_and_cross_tissue_tiers",
            "do_not_treat_GSE17546_culture_replicates_as_independent_clones",
            "do_not_compute_inferential_P_for_GSE61110",
            "do_not_claim_specificity_replication_from_cross_tissue_calibration",
            "do_not_modify_v1_2_results",
        ],
    }
    (OUTPUT / "preflight_decision.json").write_text(
        json.dumps(decision, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )

    integrity_rows: list[dict[str, object]] = []
    for path in (
        Path(__file__).resolve(),
        HUSI_SOURCE,
        HGNC_SOURCE,
        SENMAYO_SOURCE,
        DOWNLOAD_MANIFEST,
        DATASET_SPEC,
        CONTRAST_MANIFEST,
        OUTPUT / "download_integrity.tsv",
        OUTPUT / "dataset_preflight.tsv",
        OUTPUT / "normalization_audit.tsv",
        OUTPUT / "sample_mapping.tsv",
        OUTPUT / "coverage.tsv",
        OUTPUT / "coverage_diagnostics.tsv",
        OUTPUT / "preflight_decision.json",
    ):
        integrity_rows.append(
            {
                "relative_path": path.relative_to(ROOT).as_posix(),
                "sha256": sha256_file(path),
                "role": (
                    "frozen_code"
                    if path == Path(__file__).resolve()
                    else "frozen_reference"
                    if path in {HUSI_SOURCE, HGNC_SOURCE, SENMAYO_SOURCE}
                    else "frozen_input"
                    if path.parent == DATA
                    else "generated_output"
                ),
            }
        )
    write_tsv(OUTPUT / "preflight_integrity.tsv", integrity_rows)
    print(json.dumps(decision, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
