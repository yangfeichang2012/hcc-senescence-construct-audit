#!/usr/bin/env python3
"""Result-blind input preflight for HCC model-development protocol v2.0.

The script verifies the post-freeze GSE279929 download, audits its six
per-sample FPKM files, closes sample/cell-line/treatment mappings, and counts
coverage of all nine frozen modules across the ten frozen development
datasets. It does not calculate module scores, compare groups, fit a model,
or view any control-versus-hypoxia direction.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import importlib.util
import io
import json
import math
import re
import sys
import tarfile
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
DATA = PROJECT / "data"
OUTPUT = PROJECT / "outputs" / "model_development_v2_preflight"
PROTOCOL_OUTPUT = PROJECT / "outputs" / "model_development_v2_protocol"

PROTOCOL = DATA / "model_development_v2_protocol.json"
MODULES = DATA / "model_development_v2_module_manifest.tsv"
DATASETS = DATA / "model_development_v2_dataset_manifest.tsv"
DOWNLOADS = DATA / "model_development_v2_download_manifest.tsv"
FREEZE_MANIFEST = PROTOCOL_OUTPUT / "protocol_freeze_manifest.tsv"
INPUT_AMENDMENT = DATA / "model_development_v2_input_amendment_v2_0_1.json"
INPUT_AMENDMENT_REPORT = PROJECT / "14b-HCC衰老模型开发输入实现修订-v2.0.1.md"
EXPECTED_AMENDMENT_HASHES = {
    INPUT_AMENDMENT:
        "66347C98E0DC3DF8F81EECE4B2B0D2066FDA1F6DA74CFE7EEC90329538C02CCA",
    INPUT_AMENDMENT_REPORT:
        "13D937FE49437834E5246B7F6A87FCCC0B72EF8ECF350E204F669D1579F3EE99",
}

EXPECTED_DOWNLOAD_HASHES = {
    "GSE279929_RAW.tar":
        "C3FFF270D1E1707488F49653E4FBD271EEEBCDBFE09A86AF70E753CE0FC17E5A",
    "GSE279929_series_matrix.txt.gz":
        "5EDFCCA9635173A9BC60E0EFE04A96B19F7E6466282C81ACE0565DF444FA3354",
    "GSE279929_family.soft.gz":
        "84BFCCE8ADF1E558AA0935E5FFB5615BFD1F6915832BD9C49AE10A0EFF40E3BE",
}
EXPECTED_GSE279929 = {
    "GSM8583534": ("Huh7", "control", "GSM8583534_Ctrl_1.gene.fpkm.txt.gz"),
    "GSM8583535": ("97H", "control", "GSM8583535_Ctrl_2.gene.fpkm.txt.gz"),
    "GSM8583536": ("HepG2", "control", "GSM8583536_Ctrl_3.gene.fpkm.txt.gz"),
    "GSM8583537": ("Huh7", "hypoxia", "GSM8583537_Hyp_1.gene.fpkm.txt.gz"),
    "GSM8583538": ("97H", "hypoxia", "GSM8583538_Hyp_2.gene.fpkm.txt.gz"),
    "GSM8583539": ("HepG2", "hypoxia", "GSM8583539_Hyp_3.gene.fpkm.txt.gz"),
}
CANDIDATE_MODULES = {
    "HUSI_CORE", "E2F_EXIT", "P53_DAMAGE", "APOPTOSIS", "HYPOXIA", "EMT"
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise RuntimeError(f"Refusing to write empty table: {path}")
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


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def load_previous_preflight_module():
    path = PROJECT / "code" / "06_preflight_specificity_replication_v1_3.py"
    spec = importlib.util.spec_from_file_location("prj008_preflight_v13", path)
    require(spec is not None and spec.loader is not None,
            "Cannot create previous preflight module spec.")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def load_module_gene_sets(
    module_rows: list[dict[str, str]],
) -> dict[str, set[str]]:
    result: dict[str, set[str]] = {}
    for row in module_rows:
        path = ROOT / row["source_path"]
        if row["feature_id"] == "HUSI_CORE":
            with path.open("r", encoding="utf-8-sig", newline="") as handle:
                result[row["feature_id"]] = {
                    item["Gene"].strip().upper()
                    for item in csv.DictReader(handle)
                    if item["Gene"].strip()
                }
        elif row["feature_id"] == "SENMAYO_SASP":
            result[row["feature_id"]] = {
                item["gene"].strip().upper()
                for item in read_tsv(path)
                if item["signature"] == "SenMayo" and item["gene"].strip()
            }
        else:
            first = path.read_text(encoding="utf-8-sig").splitlines()[0]
            result[row["feature_id"]] = {
                token.strip().upper()
                for token in first.split("\t")[2:]
                if token.strip()
            }
        require(
            len(result[row["feature_id"]]) == int(row["expected_gene_count"]),
            f"Frozen module gene count mismatch: {row['feature_id']}",
        )
    return result


def canonicalize(
    token: str,
    approved: set[str],
    alias_to_approved: dict[str, str],
) -> str | None:
    candidate = token.strip().strip('"').upper()
    if not candidate or candidate in {"NA", "N/A", "NULL", "---"}:
        return None
    if candidate in approved:
        return candidate
    return alias_to_approved.get(candidate)


def collapsed_matrix_symbols(
    path: Path,
    approved: set[str],
    alias_to_approved: dict[str, str],
) -> set[str]:
    result: set[str] = set()
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="strict") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        require(header[0].strip().lower() in {"gene", "symbol", "gene_symbol"},
                f"Unexpected collapsed matrix first column: {path}")
        for row in reader:
            if not row:
                continue
            symbol = canonicalize(row[0], approved, alias_to_approved)
            if symbol:
                result.add(symbol)
    return result


def series_matrix_feature_ids(path: Path) -> set[str]:
    result: set[str] = set()
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
        in_table = False
        for line in handle:
            stripped = line.rstrip("\r\n")
            if stripped.lower() == "!series_matrix_table_begin":
                in_table = True
                next(handle)
                continue
            if stripped.lower() == "!series_matrix_table_end":
                break
            if in_table:
                result.add(stripped.split("\t", 1)[0].strip().strip('"'))
    return result


def symbols_for_existing_dataset(
    dataset: str,
    path: Path,
    previous,
    approved: set[str],
    alias_to_approved: dict[str, str],
    ensembl_to_approved: dict[str, str],
) -> set[str]:
    if dataset in {"GSE261099", "GSE288534", "GSE47739",
                   "GSE260862", "GSE29084"}:
        return collapsed_matrix_symbols(path, approved, alias_to_approved)

    dataset_dir = (
        ROOT / "raw" / "public" / "PRJ-2026-008"
        / "specificity_replication_v1_3" / dataset
    )
    soft = dataset_dir / f"{dataset}_family.soft.gz"
    _, probe_to_symbols, samples, _ = previous.parse_soft(
        soft,
        approved,
        alias_to_approved,
        read_sample_tables=dataset == "GSE153123",
    )
    if dataset == "GSE153123":
        sample_feature_sets = [
            set(row["sample_probe_ids"]) for row in samples.values()
        ]
        require(sample_feature_sets and all(
            item == sample_feature_sets[0] for item in sample_feature_sets[1:]
        ), "GSE153123 sample feature sets differ.")
        feature_ids = sample_feature_sets[0]
    elif dataset in {"GSE17546", "GSE61110"}:
        feature_ids = series_matrix_feature_ids(path)
    elif dataset == "GSE162175":
        feature_ids: set[str] = set()
        with gzip.open(path, "rt", encoding="utf-8-sig", errors="strict") as handle:
            reader = csv.reader(handle, delimiter="\t")
            header = next(reader)
            require(header[0] == "ID", "GSE162175 first column is not ID.")
            for row in reader:
                feature_ids.add(row[0].strip().split(".", 1)[0])
        require(all(re.fullmatch(r"ENSG\d+", item) for item in feature_ids),
                "GSE162175 includes non-Ensembl feature IDs.")
        return {
            ensembl_to_approved[item]
            for item in feature_ids
            if item in ensembl_to_approved
        }
    else:
        raise RuntimeError(f"Unknown existing dataset: {dataset}")
    mapped: set[str] = set()
    for feature in feature_ids:
        mapped.update(probe_to_symbols.get(feature, set()))
    return mapped


def parse_series_metadata(path: Path) -> dict[str, dict[str, str]]:
    fields: dict[str, list[str]] = {}
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="strict") as handle:
        for line in handle:
            if not line.startswith("!Sample_"):
                continue
            row = next(csv.reader([line.rstrip("\r\n")], delimiter="\t"))
            fields[row[0]] = [item.strip().strip('"') for item in row[1:]]
    accessions = fields["!Sample_geo_accession"]
    titles = fields["!Sample_title"]
    organisms = fields["!Sample_organism_ch1"]
    sources = fields["!Sample_source_name_ch1"]
    characteristics_rows: list[list[str]] = []
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="strict") as handle:
        for line in handle:
            if line.startswith("!Sample_characteristics_ch1"):
                row = next(csv.reader([line.rstrip("\r\n")], delimiter="\t"))
                characteristics_rows.append(
                    [item.strip().strip('"') for item in row[1:]]
                )
    result: dict[str, dict[str, str]] = {}
    for index, gsm in enumerate(accessions):
        characteristics = [row[index] for row in characteristics_rows]
        treatment = next(
            item.split(":", 1)[1].strip()
            for item in characteristics if item.lower().startswith("treatment:")
        )
        cell_line = next(
            item.split(":", 1)[1].strip()
            for item in characteristics if item.lower().startswith("cell line:")
        )
        result[gsm] = {
            "title": titles[index],
            "organism": organisms[index],
            "source": sources[index],
            "cell_line": cell_line,
            "treatment": treatment,
        }
    return result


def audit_gse279929_archive(
    path: Path,
    approved: set[str],
    alias_to_approved: dict[str, str],
    metadata: dict[str, dict[str, str]],
) -> tuple[list[dict[str, object]], list[dict[str, object]], set[str]]:
    sample_rows: list[dict[str, object]] = []
    gene_rows: list[dict[str, object]] = []
    union_symbols: set[str] = set()
    numeric_id_sets: list[set[str]] = []
    canonical_symbol_sets: list[set[str]] = []

    with tarfile.open(path, "r") as archive:
        members = archive.getmembers()
        require(len(members) == 6, "GSE279929 archive does not contain six files.")
        require(all(member.isfile() for member in members),
                "GSE279929 archive contains a non-file member.")
        require(all(
            "/" not in member.name
            and "\\" not in member.name
            and member.name.endswith(".gene.fpkm.txt.gz")
            for member in members
        ), "GSE279929 archive path/content contract failed.")
        observed_names = {member.name for member in members}
        require(observed_names == {
            item[2] for item in EXPECTED_GSE279929.values()
        }, "GSE279929 archive member names mismatch.")

        for member in sorted(members, key=lambda item: item.name):
            gsm = member.name.split("_", 1)[0]
            require(gsm in metadata and gsm in EXPECTED_GSE279929,
                    f"Unknown GSE279929 GSM: {gsm}")
            expected_cell, expected_treatment, expected_file = EXPECTED_GSE279929[gsm]
            row_meta = metadata[gsm]
            require(
                row_meta["organism"] == "Homo sapiens"
                and row_meta["cell_line"] == expected_cell
                and row_meta["source"] == expected_cell
                and row_meta["treatment"] == expected_treatment
                and member.name == expected_file,
                f"GSE279929 metadata mapping mismatch: {gsm}",
            )
            compressed = archive.extractfile(member)
            require(compressed is not None, f"Cannot read archive member: {member.name}")
            raw = compressed.read()
            digest = hashlib.sha256(raw).hexdigest().upper()
            numeric_ids: set[str] = set()
            novel_ids: set[str] = set()
            nonhsag_ids: set[str] = set()
            symbols: set[str] = set()
            rows = 0
            finite = True
            nonnegative = True
            nonconstant = False
            first_value: float | None = None
            with gzip.open(
                io.BytesIO(raw), "rt", encoding="utf-8-sig", errors="strict"
            ) as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                require(reader.fieldnames is not None, "Missing FPKM header.")
                require(
                    {"gene_id", "FPKM", "Symbol"}.issubset(reader.fieldnames),
                    f"FPKM schema mismatch: {member.name}",
                )
                for item in reader:
                    rows += 1
                    gene_id = item["gene_id"].strip()
                    require(
                        gene_id.isdigit()
                        or re.fullmatch(r"BGI_novel_G\d+", gene_id) is not None
                        or re.fullmatch(r"NONHSAG\d+\.\d+", gene_id) is not None,
                        f"Unexpected gene ID namespace: {member.name}",
                    )
                    if gene_id.isdigit():
                        numeric_ids.add(gene_id)
                    elif gene_id.startswith("NONHSAG"):
                        nonhsag_ids.add(gene_id)
                    else:
                        novel_ids.add(gene_id)
                    value = float(item["FPKM"])
                    if not math.isfinite(value):
                        finite = False
                    if value < 0:
                        nonnegative = False
                    if first_value is None:
                        first_value = value
                    elif value != first_value:
                        nonconstant = True
                    symbol = canonicalize(
                        item["Symbol"], approved, alias_to_approved
                    )
                    if symbol:
                        symbols.add(symbol)
            require(rows > 10_000 and finite and nonnegative and nonconstant,
                    f"FPKM structure/value gate failed: {member.name}")
            numeric_id_sets.append(numeric_ids)
            canonical_symbol_sets.append(symbols)
            union_symbols.update(symbols)
            sample_rows.append(
                {
                    "dataset": "GSE279929",
                    "gsm": gsm,
                    "archive_member": member.name,
                    "sample_title": row_meta["title"],
                    "organism": row_meta["organism"],
                    "cell_line": expected_cell,
                    "treatment": expected_treatment,
                    "replicate_interpretation": (
                        "one_library_per_cell_line_state_not_three_replicates"
                    ),
                    "analysis_unit": "paired_cell_line_context",
                    "training_allowed": "NO",
                    "direction_viewed": "NO",
                    "mapping_gate": "PASS",
                }
            )
            gene_rows.append(
                {
                    "dataset": "GSE279929",
                    "gsm": gsm,
                    "archive_member": member.name,
                    "compressed_member_bytes": member.size,
                    "compressed_member_sha256": digest,
                    "data_rows": rows,
                    "unique_ncbi_gene_ids": len(numeric_ids),
                    "bgi_novel_gene_ids_excluded_from_modules": len(novel_ids),
                    "nonhsag_transcript_ids_excluded_from_modules":
                        len(nonhsag_ids),
                    "current_hgnc_symbols": len(symbols),
                    "finite_fpkm": "PASS" if finite else "FAIL",
                    "nonnegative_fpkm": "PASS" if nonnegative else "FAIL",
                    "nonconstant_fpkm": "PASS" if nonconstant else "FAIL",
                    "gene_id_concordance_across_samples":
                        "EXPECTED_POSITIVE_ONLY_FILTER_VARIATION",
                    "normalization_contract": "AUTHOR_FPKM_LOG1P_ONLY_AFTER_TRAINING_GO",
                    "groupwise_direction_viewed": "NO",
                    "status": "PASS",
                }
            )
    require(
        len(set.intersection(*numeric_id_sets)) == 12_639
        and len(set.union(*numeric_id_sets)) == 16_588,
        "GSE279929 annotated gene intersection/union differs from frozen amendment.",
    )
    require(
        all(len(item) > 12_000 for item in canonical_symbol_sets),
        "GSE279929 canonical symbol coverage is unexpectedly small.",
    )
    return sample_rows, gene_rows, union_symbols


def verify_protocol_freeze() -> None:
    for row in read_tsv(FREEZE_MANIFEST):
        path = ROOT / row["file"]
        require(path.exists(), f"Missing frozen protocol file: {path}")
        require(path.stat().st_size == int(row["bytes"]),
                f"Frozen protocol size mismatch: {path}")
        require(sha256_file(path) == row["sha256"],
                f"Frozen protocol hash mismatch: {path}")


def main() -> None:
    protocol = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    require(
        protocol["protocol_id"]
        == "PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_V2_0",
        "Wrong protocol ID.",
    )
    require(protocol["current_authorization"]["real_model_training"] is False,
            "Real model training is authorized unexpectedly.")
    require(protocol["current_authorization"]["score_direction_viewing"] is False,
            "Score direction viewing is authorized unexpectedly.")
    verify_protocol_freeze()
    for path, expected_hash in EXPECTED_AMENDMENT_HASHES.items():
        require(path.exists(), f"Missing frozen input amendment: {path}")
        require(sha256_file(path) == expected_hash,
                f"Input amendment hash mismatch: {path}")
    amendment = json.loads(INPUT_AMENDMENT.read_text(encoding="utf-8"))
    require(
        amendment["amendment_id"]
        == "PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_INPUT_V2_0_1"
        and amendment["status"] == "FROZEN_BEFORE_GSE279929_SCORE_OR_DIRECTION"
        and amendment["authorization"]["model_training"] is False,
        "Input amendment contract mismatch.",
    )

    module_rows = read_tsv(MODULES)
    dataset_rows = read_tsv(DATASETS)
    download_rows = read_tsv(DOWNLOADS)
    module_genes = load_module_gene_sets(module_rows)

    download_audit: list[dict[str, object]] = []
    for row in download_rows:
        path = ROOT / row["relative_path"]
        observed_hash = sha256_file(path)
        observed_bytes = path.stat().st_size
        expected_hash = EXPECTED_DOWNLOAD_HASHES[path.name]
        status = (
            observed_bytes == int(row["expected_bytes"])
            and observed_bytes <= int(row["maximum_allowed_bytes"])
            and observed_hash == expected_hash
        )
        download_audit.append(
            {
                "dataset": row["dataset"],
                "file_role": row["file_role"],
                "relative_path": row["relative_path"],
                "expected_bytes": row["expected_bytes"],
                "observed_bytes": observed_bytes,
                "sha256": observed_hash,
                "expected_sha256": expected_hash,
                "integrity_gate": "PASS" if status else "FAIL",
            }
        )
    require(all(row["integrity_gate"] == "PASS" for row in download_audit),
            "Download integrity failed.")

    previous = load_previous_preflight_module()
    approved, alias_to_approved, ensembl_to_approved = previous.load_hgnc()
    gse_dir = (
        ROOT / "raw" / "public" / "PRJ-2026-008"
        / "model_development_v2" / "GSE279929"
    )
    metadata = parse_series_metadata(
        gse_dir / "GSE279929_series_matrix.txt.gz"
    )
    require(set(metadata) == set(EXPECTED_GSE279929),
            "GSE279929 metadata GSM set mismatch.")
    sample_rows, gene_rows, gse279929_symbols = audit_gse279929_archive(
        gse_dir / "GSE279929_RAW.tar",
        approved,
        alias_to_approved,
        metadata,
    )

    symbols_by_dataset: dict[str, set[str]] = {"GSE279929": gse279929_symbols}
    for row in dataset_rows:
        dataset = row["dataset"]
        if dataset == "GSE279929":
            continue
        symbols_by_dataset[dataset] = symbols_for_existing_dataset(
            dataset,
            ROOT / row["matrix_path"],
            previous,
            approved,
            alias_to_approved,
            ensembl_to_approved,
        )

    coverage_rows: list[dict[str, object]] = []
    for dataset_row in dataset_rows:
        dataset = dataset_row["dataset"]
        symbols = symbols_by_dataset[dataset]
        for module_row in module_rows:
            feature = module_row["feature_id"]
            genes = module_genes[feature]
            present = len(genes & symbols)
            fraction = present / len(genes)
            passed = fraction >= float(module_row["minimum_coverage"])
            coverage_rows.append(
                {
                    "dataset": dataset,
                    "development_role": dataset_row["development_role"],
                    "training_allowed": dataset_row["training_allowed"],
                    "feature_id": feature,
                    "model_entry": module_row["model_entry"],
                    "mapped_dataset_symbols": len(symbols),
                    "genes_present": present,
                    "genes_total": len(genes),
                    "coverage_fraction": f"{fraction:.12f}",
                    "minimum_coverage": module_row["minimum_coverage"],
                    "coverage_gate": "PASS" if passed else "FAIL",
                    "module_score_computed": "NO",
                    "groupwise_direction_viewed": "NO",
                }
            )

    formal_training_failures = [
        row for row in coverage_rows
        if row["training_allowed"] == "YES"
        and row["feature_id"] in CANDIDATE_MODULES
        and row["coverage_gate"] != "PASS"
    ]
    require(not formal_training_failures,
            "Formal training candidate-module coverage gate failed.")

    gse279929_coverage = [
        row for row in coverage_rows if row["dataset"] == "GSE279929"
    ]
    gse279929_candidate_failures = [
        row for row in gse279929_coverage
        if row["feature_id"] in CANDIDATE_MODULES
        and row["coverage_gate"] != "PASS"
    ]
    require(not gse279929_candidate_failures,
            "GSE279929 candidate-module coverage gate failed.")

    OUTPUT.mkdir(parents=True, exist_ok=True)
    write_tsv(OUTPUT / "download_integrity.tsv", download_audit)
    write_tsv(OUTPUT / "sample_mapping.tsv", sample_rows)
    write_tsv(OUTPUT / "sample_gene_id_and_value_audit.tsv", gene_rows)
    write_tsv(OUTPUT / "module_coverage.tsv", coverage_rows)

    decision = {
        "project_id": "PRJ-2026-008",
        "protocol_id": protocol["protocol_id"],
        "preflight_scope":
            "download_species_gene_id_sample_mapping_normalization_and_coverage_only",
        "download_files": len(download_audit),
        "download_bytes": sum(int(row["observed_bytes"]) for row in download_audit),
        "download_integrity": "PASS",
        "gse279929_samples": len(sample_rows),
        "gse279929_cell_lines": sorted({row["cell_line"] for row in sample_rows}),
        "gse279929_control_libraries": sum(
            row["treatment"] == "control" for row in sample_rows
        ),
        "gse279929_hypoxia_libraries": sum(
            row["treatment"] == "hypoxia" for row in sample_rows
        ),
        "gse279929_effective_design":
            "three_paired_cell_line_contexts_one_library_per_state",
        "species_gate": "PASS_HOMO_SAPIENS",
        "gene_id_gate":
            "PASS_ANNOTATED_NCBI_GENE_ID_PLUS_CURRENT_HGNC_SYMBOL_WITH_BGI_NOVEL_ROWS_EXCLUDED_FROM_MODULES",
        "sample_mapping_gate": "PASS",
        "normalization_structure_gate": "PASS_AUTHOR_FPKM",
        "module_coverage_rows": len(coverage_rows),
        "formal_training_candidate_module_coverage_failures":
            len(formal_training_failures),
        "gse279929_candidate_module_coverage_failures":
            len(gse279929_candidate_failures),
        "input_gate": "PASS",
        "real_model_training_authorized": False,
        "real_model_training_performed": False,
        "module_scores_computed": False,
        "groupwise_direction_viewed": False,
        "ready_for_training_protocol_execution":
            "AWAITING_SEPARATE_USER_GO",
    }
    (OUTPUT / "preflight_decision.json").write_text(
        json.dumps(decision, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(decision, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
