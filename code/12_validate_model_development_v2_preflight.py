#!/usr/bin/env python3
"""Independent structural validation of model-development v2 input preflight."""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import tarfile
from collections import Counter
from pathlib import Path


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
DATA = PROJECT / "data"
OUTPUT = PROJECT / "outputs" / "model_development_v2_preflight"
PROTOCOL_OUTPUT = PROJECT / "outputs" / "model_development_v2_protocol"

EXPECTED_AMENDMENTS = {
    "projects/active/PRJ-2026-008-HCC衰老构念矩阵与跨模型特异性验证/"
    "14b-HCC衰老模型开发输入实现修订-v2.0.1.md":
        "13D937FE49437834E5246B7F6A87FCCC0B72EF8ECF350E204F669D1579F3EE99",
    "projects/active/PRJ-2026-008-HCC衰老构念矩阵与跨模型特异性验证/"
    "data/model_development_v2_input_amendment_v2_0_1.json":
        "66347C98E0DC3DF8F81EECE4B2B0D2066FDA1F6DA74CFE7EEC90329538C02CCA",
}

EXPECTED_DOWNLOADS = {
    "GSE279929_RAW.tar": (
        28_815_360,
        "C3FFF270D1E1707488F49653E4FBD271EEEBCDBFE09A86AF70E753CE0FC17E5A",
    ),
    "GSE279929_series_matrix.txt.gz": (
        2_191,
        "5EDFCCA9635173A9BC60E0EFE04A96B19F7E6466282C81ACE0565DF444FA3354",
    ),
    "GSE279929_family.soft.gz": (
        2_359,
        "84BFCCE8ADF1E558AA0935E5FFB5615BFD1F6915832BD9C49AE10A0EFF40E3BE",
    ),
}
EXPECTED_GSE279929_COVERAGE = {
    "HUSI_CORE": (11_808, 13_346),
    "SENMAYO_SASP": (100, 125),
    "E2F_EXIT": (199, 200),
    "P53_DAMAGE": (192, 200),
    "APOPTOSIS": (153, 161),
    "HYPOXIA": (186, 200),
    "EMT": (171, 200),
    "HOSHIDA_S3": (228, 266),
    "XENOBIOTIC": (173, 200),
}
CANDIDATE_MODULES = {
    "HUSI_CORE", "E2F_EXIT", "P53_DAMAGE", "APOPTOSIS", "HYPOXIA", "EMT"
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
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


def main() -> None:
    decision = json.loads(
        (OUTPUT / "preflight_decision.json").read_text(encoding="utf-8")
    )
    downloads = read_tsv(OUTPUT / "download_integrity.tsv")
    samples = read_tsv(OUTPUT / "sample_mapping.tsv")
    genes = read_tsv(OUTPUT / "sample_gene_id_and_value_audit.tsv")
    coverage = read_tsv(OUTPUT / "module_coverage.tsv")

    require(
        decision["protocol_id"]
        == "PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_V2_0",
        "Wrong protocol ID.",
    )
    require(decision["input_gate"] == "PASS", "Input gate is not PASS.")
    require(decision["real_model_training_authorized"] is False,
            "Training authorization flag is not false.")
    require(decision["real_model_training_performed"] is False,
            "Training performed flag is not false.")
    require(decision["module_scores_computed"] is False,
            "Module-score flag is not false.")
    require(decision["groupwise_direction_viewed"] is False,
            "Direction-view flag is not false.")

    freeze = read_tsv(PROTOCOL_OUTPUT / "protocol_freeze_manifest.tsv")
    for row in freeze:
        path = ROOT / row["file"]
        require(path.stat().st_size == int(row["bytes"]),
                f"Frozen file size mismatch: {path}")
        require(sha256_file(path) == row["sha256"],
                f"Frozen file hash mismatch: {path}")

    for relative_path, expected_hash in EXPECTED_AMENDMENTS.items():
        path = ROOT / relative_path
        require(path.exists(), f"Frozen input amendment missing: {path}")
        require(sha256_file(path) == expected_hash,
                f"Frozen input amendment hash mismatch: {path}")

    require(len(downloads) == 3, "Download row count is not 3.")
    for row in downloads:
        path = ROOT / row["relative_path"]
        expected_size, expected_hash = EXPECTED_DOWNLOADS[path.name]
        require(path.stat().st_size == expected_size,
                f"Download size mismatch: {path.name}")
        require(sha256_file(path) == expected_hash,
                f"Download hash mismatch: {path.name}")
        require(row["integrity_gate"] == "PASS",
                f"Download integrity row failed: {path.name}")

    expected_pairs = {
        ("Huh7", "control"), ("Huh7", "hypoxia"),
        ("97H", "control"), ("97H", "hypoxia"),
        ("HepG2", "control"), ("HepG2", "hypoxia"),
    }
    observed_pairs = {(row["cell_line"], row["treatment"]) for row in samples}
    require(len(samples) == 6 and observed_pairs == expected_pairs,
            "GSE279929 sample mapping mismatch.")
    require(all(
        row["organism"] == "Homo sapiens"
        and row["analysis_unit"] == "paired_cell_line_context"
        and row["training_allowed"] == "NO"
        and row["direction_viewed"] == "NO"
        and row["mapping_gate"] == "PASS"
        for row in samples
    ), "GSE279929 sample boundary mismatch.")
    require(
        Counter(row["cell_line"] for row in samples)
        == Counter({"Huh7": 2, "97H": 2, "HepG2": 2}),
        "GSE279929 cell-line counts mismatch.",
    )

    require(len(genes) == 6, "GSE279929 gene-audit row count is not 6.")
    require(all(
        row["finite_fpkm"] == "PASS"
        and row["nonnegative_fpkm"] == "PASS"
        and row["nonconstant_fpkm"] == "PASS"
        and row["groupwise_direction_viewed"] == "NO"
        and row["status"] == "PASS"
        for row in genes
    ), "GSE279929 value-structure gate mismatch.")
    require(
        min(int(row["unique_ncbi_gene_ids"]) for row in genes) == 14_218
        and max(int(row["unique_ncbi_gene_ids"]) for row in genes) == 14_806,
        "GSE279929 numeric gene-ID range mismatch.",
    )

    archive = (
        ROOT / "raw" / "public" / "PRJ-2026-008"
        / "model_development_v2" / "GSE279929" / "GSE279929_RAW.tar"
    )
    numeric_sets: list[set[str]] = []
    with tarfile.open(archive, "r") as handle:
        members = handle.getmembers()
        require(len(members) == 6, "Archive member count is not 6.")
        for member in members:
            require(member.name.endswith(".gene.fpkm.txt.gz"),
                    "Archive contains a non-FPKM file.")
            compressed = handle.extractfile(member)
            require(compressed is not None, "Cannot independently read archive member.")
            numeric_ids: set[str] = set()
            with gzip.open(io.BytesIO(compressed.read()), "rt",
                           encoding="utf-8-sig") as stream:
                reader = csv.DictReader(stream, delimiter="\t")
                require(
                    reader.fieldnames is not None
                    and {"gene_id", "FPKM", "Symbol"}.issubset(reader.fieldnames),
                    "Independent archive schema mismatch.",
                )
                for row in reader:
                    if row["gene_id"].isdigit():
                        numeric_ids.add(row["gene_id"])
            numeric_sets.append(numeric_ids)
    require(
        len(set.intersection(*numeric_sets)) == 12_639
        and len(set.union(*numeric_sets)) == 16_588,
        "Independent positive-only feature-axis audit mismatch.",
    )

    require(len(coverage) == 90, "Module coverage row count is not 90.")
    require(
        len({(row["dataset"], row["feature_id"]) for row in coverage}) == 90,
        "Module coverage keys are not unique.",
    )
    require(all(
        row["module_score_computed"] == "NO"
        and row["groupwise_direction_viewed"] == "NO"
        for row in coverage
    ), "Coverage table contains score/direction leakage.")

    gse279929 = {
        row["feature_id"]: (int(row["genes_present"]), int(row["genes_total"]))
        for row in coverage if row["dataset"] == "GSE279929"
    }
    require(gse279929 == EXPECTED_GSE279929_COVERAGE,
            "GSE279929 module coverage mismatch.")
    formal_failures = [
        row for row in coverage
        if row["training_allowed"] == "YES"
        and row["feature_id"] in CANDIDATE_MODULES
        and row["coverage_gate"] != "PASS"
    ]
    require(not formal_failures,
            "Formal training candidate-module coverage failure.")
    expected_audit_failure = [
        row for row in coverage
        if row["dataset"] == "GSE153123"
        and row["feature_id"] == "SENMAYO_SASP"
        and row["genes_present"] == "96"
        and row["coverage_gate"] == "FAIL"
        and row["model_entry"] == "ORTHOGONAL_AUDIT_ONLY"
    ]
    require(len(expected_audit_failure) == 1,
            "GSE153123 frozen SenMayo audit failure mismatch.")

    forbidden = [
        PROJECT / "outputs" / "model_development_v2_training",
        PROJECT / "outputs" / "model_development_v2_scores",
    ]
    require(not any(path.exists() for path in forbidden),
            "Training/score output exists.")

    validated_files = [
        OUTPUT / "download_integrity.tsv",
        OUTPUT / "sample_mapping.tsv",
        OUTPUT / "sample_gene_id_and_value_audit.tsv",
        OUTPUT / "module_coverage.tsv",
        OUTPUT / "preflight_decision.json",
    ]
    manifest = [
        {
            "file": path.relative_to(ROOT).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
            "status": "VALIDATED",
        }
        for path in validated_files
    ]
    write_tsv(OUTPUT / "preflight_output_manifest.tsv", manifest)

    result = {
        "project_id": "PRJ-2026-008",
        "protocol_id": decision["protocol_id"],
        "download_hashes": "PASS",
        "protocol_freeze_hashes": "PASS",
        "sample_mapping": "PASS",
        "gene_id_and_positive_only_axis": "PASS",
        "module_coverage_rows": len(coverage),
        "formal_training_candidate_module_coverage": "PASS",
        "expected_gse153123_senmayo_audit_failure": "PASS",
        "no_module_scores": "PASS",
        "no_groupwise_direction": "PASS",
        "no_real_model_training": "PASS",
        "validation": "PASS",
    }
    (OUTPUT / "independent_validation.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
