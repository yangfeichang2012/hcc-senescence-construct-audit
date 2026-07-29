#!/usr/bin/env python3
"""Fail-closed one-shot executor for HCC senescence model development v2.

Default invocation does not read real expression. ``--self-test`` validates
the frozen protocol and creates a pre-real execution lock. Real execution
requires the exact protocol ID plus the SHA-256 of that lock manifest.
No normalized expression matrix is written.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import importlib.util
import io
import json
import math
import re
import statistics
import sys
import tarfile
from collections import defaultdict
from pathlib import Path
from types import ModuleType

import numpy as np
import scipy
from scipy.optimize import minimize


PROJECT = Path(__file__).resolve().parents[1]
ROOT = Path(__file__).resolve().parents[4]
DATA = PROJECT / "data"
OUTPUTS = PROJECT / "outputs"

PROTOCOL_ID = "PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_V2_0"
EXECUTION_CONTRACT_ID = (
    "PRJ008_HCC_SENESCENCE_MODEL_DEVELOPMENT_EXEC_V2_0_3"
)
EXPECTED_SCIPY_VERSION = "1.16.3"

PROTOCOL = DATA / "model_development_v2_protocol.json"
CONTRACT = DATA / "model_development_v2_execution_contract.json"
MODULE_MANIFEST = DATA / "model_development_v2_module_manifest.tsv"
LABEL_MANIFEST = DATA / "model_development_v2_label_manifest.tsv"
DATASET_MANIFEST = DATA / "model_development_v2_dataset_manifest.tsv"
SPLIT_MANIFEST = DATA / "model_development_v2_split_manifest.tsv"
FREEZE_MANIFEST = (
    OUTPUTS / "model_development_v2_protocol" / "protocol_freeze_manifest.tsv"
)
PREFLIGHT_DECISION = (
    OUTPUTS / "model_development_v2_preflight" / "preflight_decision.json"
)
PREFLIGHT_VALIDATION = (
    OUTPUTS / "model_development_v2_preflight" / "independent_validation.json"
)
PREFLIGHT_COVERAGE = (
    OUTPUTS / "model_development_v2_preflight" / "module_coverage.tsv"
)
GSE279929_MAPPING = (
    OUTPUTS / "model_development_v2_preflight" / "sample_mapping.tsv"
)
V13_SAMPLE_MAPPING = (
    OUTPUTS / "specificity_replication_v1_3_preflight" / "sample_mapping.tsv"
)
PRJ006_SAMPLE_MANIFEST = (
    ROOT
    / "projects"
    / "active"
    / "PRJ-2026-006-HCC肿瘤-癌旁衰老极性与复发时间的跨队列验证"
    / "data"
    / "perturbation_v3_sample_manifest.tsv"
)
HUSI_SCORER = PROJECT / "code" / "03_score_husi_rawrho_v1.py"
SENMAYO_SCORER = PROJECT / "code" / "02_score_senmayo_rank_v1.py"
V13_EXECUTOR = PROJECT / "code" / "08_execute_specificity_replication_v1_3.py"
HGNC_SOURCE = (
    ROOT
    / "raw"
    / "gene-sets"
    / "PRJ-2026-008"
    / "HGNC"
    / "hgnc_complete_set_2026-07-28.txt"
)
EXPECTED_HGNC_HASH = (
    "84DDFFCBDB7761B065C8C45E4FC7F626C3BF055B3AB054DBF039AC738A935170"
)
EXPECTED_AMENDMENT_HASHES = {
    PROJECT / "14b-HCC衰老模型开发输入实现修订-v2.0.1.md":
        "13D937FE49437834E5246B7F6A87FCCC0B72EF8ECF350E204F669D1579F3EE99",
    DATA / "model_development_v2_input_amendment_v2_0_1.json":
        "66347C98E0DC3DF8F81EECE4B2B0D2066FDA1F6DA74CFE7EEC90329538C02CCA",
    PROJECT / "14c-HCC衰老模型开发执行实现修订-v2.0.2.md":
        "BC3FBEAB5C4FC864DE0EC7D8A6E5A34EC60D0F850C9012C66F93859B8A0797A5",
    OUTPUTS / "model_development_v2_aborted_prefit_v2_0_1" / "abort_audit.json":
        "9F013534C9933F4A4758196FD6D2ED8A6BDCEC0D828CE15B2AB2CEE441B720C9",
    PROJECT / "14d-HCC衰老模型开发执行实现修订-v2.0.3.md":
        "F62E95BC635E08DFD888A57FDC121FEBA191E5B54E0D79EDDE355A8CAE01AA97",
    OUTPUTS / "model_development_v2_aborted_prefit_v2_0_2" / "abort_audit.json":
        "8EAD3DF90CFA751B5A4E25EFAFC802E73C7F484A6C7A1DFE3311AB00D8116E72",
}
EXPECTED_GSE279929_HASH = (
    "C3FFF270D1E1707488F49653E4FBD271EEEBCDBFE09A86AF70E753CE0FC17E5A"
)
MODEL_MODULES = (
    "HUSI_CORE",
    "E2F_EXIT",
    "P53_DAMAGE",
    "APOPTOSIS",
    "HYPOXIA",
    "EMT",
)
ALL_MODULES = (
    "HUSI_CORE",
    "SENMAYO_SASP",
    "E2F_EXIT",
    "P53_DAMAGE",
    "APOPTOSIS",
    "HYPOXIA",
    "EMT",
    "HOSHIDA_S3",
    "XENOBIOTIC",
)
CONFOUNDER_COMPONENTS = ("P53_DAMAGE", "APOPTOSIS", "HYPOXIA", "EMT")


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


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
    require(bool(rows), f"Refusing to write empty table: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0]),
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def load_module(path: Path, name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    require(spec is not None and spec.loader is not None,
            f"Cannot import module: {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def verify_frozen_boundaries() -> None:
    require(scipy.__version__ == EXPECTED_SCIPY_VERSION,
            f"SciPy version mismatch: {scipy.__version__}")
    protocol = json.loads(PROTOCOL.read_text(encoding="utf-8"))
    contract = json.loads(CONTRACT.read_text(encoding="utf-8"))
    require(protocol["protocol_id"] == PROTOCOL_ID, "Protocol ID mismatch.")
    require(
        contract["execution_contract_id"] == EXECUTION_CONTRACT_ID
        and contract["protocol_id"] == PROTOCOL_ID,
        "Execution contract mismatch.",
    )
    require(
        contract["status"]
        == "FROZEN_BEFORE_GROUPWISE_DIRECTIONS_OR_MODEL_FIT_AFTER_UNVIEWED_IN_MEMORY_SCORES",
            "Execution contract is not result-blind frozen.")
    require(contract["implementation"]["scipy_version"] == EXPECTED_SCIPY_VERSION,
            "Contract SciPy version mismatch.")
    require(contract["implementation"]["l2_lambda"] == 1.0,
            "Contract lambda mismatch.")
    require(contract["implementation"]["probability_threshold"] == 0.5,
            "Contract threshold mismatch.")
    require(contract["execution_policy"]["threshold_tuning"] is False,
            "Threshold tuning is enabled.")
    require(contract["execution_policy"]["feature_selection"] is False,
            "Feature selection is enabled.")
    require(contract["execution_policy"]["hyperparameter_search"] is False,
            "Hyperparameter search is enabled.")
    for row in read_tsv(FREEZE_MANIFEST):
        path = ROOT / row["file"]
        require(path.stat().st_size == int(row["bytes"]),
                f"Frozen file size mismatch: {path}")
        require(sha256_file(path) == row["sha256"],
                f"Frozen file hash mismatch: {path}")
    for path, expected in EXPECTED_AMENDMENT_HASHES.items():
        require(sha256_file(path) == expected,
                f"Input amendment hash mismatch: {path}")
    decision = json.loads(PREFLIGHT_DECISION.read_text(encoding="utf-8"))
    validation = json.loads(PREFLIGHT_VALIDATION.read_text(encoding="utf-8"))
    require(decision["input_gate"] == "PASS", "Input gate is not PASS.")
    require(decision["real_model_training_performed"] is False,
            "Preflight training flag changed.")
    require(decision["module_scores_computed"] is False,
            "Preflight module-score flag changed.")
    require(decision["groupwise_direction_viewed"] is False,
            "Preflight direction-view flag changed.")
    require(validation["validation"] == "PASS",
            "Independent input validation is not PASS.")
    require(sha256_file(HGNC_SOURCE) == EXPECTED_HGNC_HASH,
            "Frozen HGNC hash mismatch.")
    modules = read_tsv(MODULE_MANIFEST)
    require({row["feature_id"] for row in modules} == set(ALL_MODULES),
            "Frozen module identity mismatch.")
    for row in modules:
        require(sha256_file(ROOT / row["source_path"]) == row["source_sha256"],
                f"Module source hash mismatch: {row['feature_id']}")
    datasets = read_tsv(DATASET_MANIFEST)
    require(len(datasets) == 10, "Dataset manifest must contain 10 rows.")
    for row in datasets:
        path = ROOT / row["matrix_path"]
        expected = row["matrix_sha256"]
        if row["dataset"] == "GSE279929":
            expected = EXPECTED_GSE279929_HASH
        require(sha256_file(path) == expected,
                f"Dataset hash mismatch: {row['dataset']}")
    coverage = read_tsv(PREFLIGHT_COVERAGE)
    require(len(coverage) == 90, "Preflight coverage must contain 90 rows.")
    candidate_failures = [
        row for row in coverage
        if row["training_allowed"] == "YES"
        and row["feature_id"] in MODEL_MODULES
        and row["coverage_gate"] != "PASS"
    ]
    require(not candidate_failures,
            "A formal-training candidate module failed coverage.")


def lock_asset_paths() -> list[Path]:
    paths = {
        Path(__file__).resolve(),
        PROTOCOL,
        CONTRACT,
        MODULE_MANIFEST,
        LABEL_MANIFEST,
        DATASET_MANIFEST,
        SPLIT_MANIFEST,
        FREEZE_MANIFEST,
        PREFLIGHT_DECISION,
        PREFLIGHT_VALIDATION,
        PREFLIGHT_COVERAGE,
        GSE279929_MAPPING,
        V13_SAMPLE_MAPPING,
        PRJ006_SAMPLE_MANIFEST,
        HUSI_SCORER,
        SENMAYO_SCORER,
        V13_EXECUTOR,
        HGNC_SOURCE,
        *EXPECTED_AMENDMENT_HASHES.keys(),
    }
    for row in read_tsv(MODULE_MANIFEST):
        paths.add(ROOT / row["source_path"])
    for row in read_tsv(DATASET_MANIFEST):
        paths.add(ROOT / row["matrix_path"])
    return sorted(paths, key=lambda item: item.as_posix())


def make_lock_manifest(lock_dir: Path) -> Path:
    require(not lock_dir.exists(), f"Lock directory already exists: {lock_dir}")
    verify_frozen_boundaries()
    rows = []
    for path in lock_asset_paths():
        require(path.is_file(), f"Lock asset missing: {path}")
        rows.append({
            "file": path.relative_to(ROOT).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
            "role": "PRE_REAL_LOCKED_ASSET",
        })
    lock_dir.mkdir(parents=True, exist_ok=False)
    manifest = lock_dir / "execution_lock_manifest.tsv"
    write_tsv(manifest, rows)
    return manifest


def verify_lock_manifest(path: Path, expected_sha256: str) -> None:
    require(sha256_file(path) == expected_sha256.upper(),
            "Execution lock manifest SHA-256 mismatch.")
    rows = read_tsv(path)
    require(bool(rows), "Execution lock manifest is empty.")
    for row in rows:
        asset = ROOT / row["file"]
        require(asset.stat().st_size == int(row["bytes"]),
                f"Locked asset size mismatch: {asset}")
        require(sha256_file(asset) == row["sha256"],
                f"Locked asset hash mismatch: {asset}")


def load_hgnc() -> tuple[set[str], dict[str, str], dict[str, str]]:
    approved: set[str] = set()
    aliases: dict[str, str] = {}
    ensembl: dict[str, str] = {}
    with HGNC_SOURCE.open("r", encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["status"] != "Approved":
                continue
            symbol = row["symbol"].strip().upper()
            if not symbol:
                continue
            approved.add(symbol)
            ens = row["ensembl_gene_id"].strip().split(".", 1)[0]
            if ens:
                ensembl[ens] = symbol
            for field in ("alias_symbol", "prev_symbol"):
                for alias in row[field].split("|"):
                    alias = alias.strip().upper()
                    if alias and alias not in aliases:
                        aliases[alias] = symbol
    return approved, aliases, ensembl


def canonicalize(
    value: str, approved: set[str], aliases: dict[str, str]
) -> str | None:
    token = value.strip().strip('"').upper()
    if not token or token in {"---", "NA", "N/A", "NULL"}:
        return None
    if token in approved:
        return token
    return aliases.get(token)


def read_collapsed_matrix(
    path: Path,
    approved: set[str],
    aliases: dict[str, str],
) -> tuple[list[str], dict[str, list[float]]]:
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="strict") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        require(header[0].lower() == "gene", f"Bad collapsed matrix: {path}")
        samples = header[1:]
        by_symbol: dict[str, list[list[float]]] = defaultdict(list)
        for row in reader:
            require(len(row) == len(header), f"Column mismatch: {path}")
            symbol = canonicalize(row[0], approved, aliases)
            if symbol is None:
                continue
            vector: list[float] = []
            for raw in row[1:]:
                value = float(raw)
                require(math.isfinite(value), f"Non-finite value: {path}")
                vector.append(value)
            by_symbol[symbol].append(vector)
    genes = sorted(by_symbol)
    values = {sample: [] for sample in samples}
    for symbol in genes:
        vectors = by_symbol[symbol]
        for position, sample in enumerate(samples):
            values[sample].append(
                statistics.median(vector[position] for vector in vectors)
            )
    return genes, values


def read_gse279929(
    path: Path,
    approved: set[str],
    aliases: dict[str, str],
) -> tuple[list[str], dict[str, list[float]]]:
    mapping = {
        row["archive_member"]: row for row in read_tsv(GSE279929_MAPPING)
    }
    by_member: dict[str, dict[str, tuple[float, str | None]]] = {}
    union_ids: set[str] = set()
    id_to_symbols: dict[str, set[str]] = defaultdict(set)
    with tarfile.open(path, "r") as archive:
        members = sorted(archive.getmembers(), key=lambda item: item.name)
        require(len(members) == 6, "GSE279929 archive must contain six files.")
        for member in members:
            require(member.name in mapping, f"Unmapped GSE279929 file: {member.name}")
            extracted = archive.extractfile(member)
            require(extracted is not None, f"Cannot read {member.name}")
            rows: dict[str, tuple[float, str | None]] = {}
            with gzip.open(
                io.BytesIO(extracted.read()),
                "rt",
                encoding="utf-8-sig",
                errors="strict",
            ) as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    gene_id = row["gene_id"].strip()
                    if not gene_id.isdigit():
                        continue
                    value = float(row["FPKM"])
                    require(math.isfinite(value) and value > 0,
                            "GSE279929 author row is not positive finite FPKM.")
                    symbol = canonicalize(row["Symbol"], approved, aliases)
                    rows[gene_id] = (value, symbol)
                    union_ids.add(gene_id)
                    if symbol:
                        id_to_symbols[gene_id].add(symbol)
            by_member[member.name] = rows
    require(len(union_ids) == 16_588, "GSE279929 numeric-ID union changed.")
    conflicts = {
        gene_id: symbols for gene_id, symbols in id_to_symbols.items()
        if len(symbols) > 1
    }
    require(not conflicts, "GSE279929 has conflicting canonical symbols per Gene ID.")
    id_to_symbol = {
        gene_id: next(iter(symbols))
        for gene_id, symbols in id_to_symbols.items() if symbols
    }
    symbol_to_ids: dict[str, list[str]] = defaultdict(list)
    for gene_id in sorted(union_ids, key=int):
        symbol = id_to_symbol.get(gene_id)
        if symbol:
            symbol_to_ids[symbol].append(gene_id)
    genes = sorted(symbol_to_ids)
    values: dict[str, list[float]] = {}
    for member_name, rows in by_member.items():
        sample = mapping[member_name]["gsm"]
        sample_values: list[float] = []
        for symbol in genes:
            transformed = [
                math.log1p(rows[gene_id][0]) if gene_id in rows else 0.0
                for gene_id in symbol_to_ids[symbol]
            ]
            sample_values.append(statistics.fmean(transformed))
        values[sample] = sample_values
    require(len(genes) == 15_593, "GSE279929 canonical symbol count changed.")
    return genes, values


def load_sample_metadata() -> dict[tuple[str, str], dict[str, str]]:
    result: dict[tuple[str, str], dict[str, str]] = {}
    for row in read_tsv(V13_SAMPLE_MAPPING):
        result[(row["dataset"], row["matrix_sample_id"])] = {
            "dataset": row["dataset"],
            "sample_id": row["matrix_sample_id"],
            "cell_model": (
                "HepG2" if row["dataset"] in {"GSE153123", "GSE61110"}
                else "IMR90" if row["dataset"] == "GSE162175"
                else "Huh7_clones"
            ),
            "group": row["treatment_group"],
            "analysis_unit": row["analysis_unit"],
        }
    prj006 = read_tsv(PRJ006_SAMPLE_MANIFEST)
    for row in prj006:
        series = row["series_key"]
        if series == "GSE261099":
            group = row["metadata_group"]
            replicate_match = re.search(
                r"replicate\s+([123])$", row["title"], flags=re.IGNORECASE
            )
            require(
                replicate_match is not None,
                f"Cannot parse GSE261099 biological replicate: {row['title']}",
            )
            index = int(replicate_match.group(1))
            sample = {
                "control": f"Huh7_{index}",
                "senescent": f"Huh7_TGF_{index}",
                "escape": f"Huh7_TR_{index}",
            }[group]
            dataset = "GSE261099"
            cell = "Huh7"
        elif series == "GSE288534_human" and row["metadata_group"] in {
            "control", "palbociclib"
        }:
            dataset = "GSE288534"
            group = row["metadata_group"]
            sample = row["title"].replace("_", " ")
            cell = "Huh7"
        elif series in {"GSE47739", "GSE260862", "GSE29084"}:
            dataset = series
            group = row["metadata_group"]
            sample = (
                row["geo_accession"]
                if dataset in {"GSE47739", "GSE29084"}
                else row["title"]
            )
            cell = "HepG2" if dataset != "GSE260862" else "Huh7"
        else:
            continue
        result[(dataset, sample)] = {
            "dataset": dataset,
            "sample_id": sample,
            "cell_model": cell,
            "group": group,
            "analysis_unit": "independent_biological_replicate",
        }
    for row in read_tsv(GSE279929_MAPPING):
        result[("GSE279929", row["gsm"])] = {
            "dataset": "GSE279929",
            "sample_id": row["gsm"],
            "cell_model": row["cell_line"],
            "group": row["treatment"],
            "analysis_unit": "paired_cell_line_context",
        }
    return result


def load_all_expression() -> tuple[
    dict[str, tuple[list[str], dict[str, list[float]]]],
    dict[tuple[str, str], dict[str, str]],
]:
    approved, aliases, ensembl = load_hgnc()
    v13 = load_module(V13_EXECUTOR, "prj008_v13_readers")
    metadata = load_sample_metadata()
    datasets: dict[str, tuple[list[str], dict[str, list[float]]]] = {}
    for row in read_tsv(DATASET_MANIFEST):
        dataset = row["dataset"]
        path = ROOT / row["matrix_path"]
        if dataset in {
            "GSE261099", "GSE288534", "GSE47739", "GSE260862", "GSE29084"
        }:
            genes, values = read_collapsed_matrix(path, approved, aliases)
        elif dataset == "GSE153123":
            features, _, raw = v13.read_soft_sample_matrix(path)
            feature_map = v13.read_platform_map(path, approved, aliases)
            genes, values = v13.expand_to_hgnc_rows(features, raw, feature_map)
        elif dataset in {"GSE17546", "GSE61110"}:
            features, _, raw = v13.read_series_matrix(path)
            soft = path.parent / f"{dataset}_family.soft.gz"
            feature_map = v13.read_platform_map(soft, approved, aliases)
            genes, values = v13.expand_to_hgnc_rows(features, raw, feature_map)
        elif dataset == "GSE162175":
            features, _, raw = v13.read_count_matrix(path)
            feature_map = {
                feature: {ensembl[feature]} if feature in ensembl else set()
                for feature in features
            }
            transformed = v13.transform_values(raw, "log1p_cpm")
            genes, values = v13.expand_to_hgnc_rows(
                features, transformed, feature_map
            )
        elif dataset == "GSE279929":
            genes, values = read_gse279929(path, approved, aliases)
        else:
            raise RuntimeError(f"Unknown dataset: {dataset}")
        expected = {
            sample for (dset, sample) in metadata if dset == dataset
        }
        require(set(values) == expected,
                f"Sample identity mismatch after load: {dataset}")
        datasets[dataset] = (genes, values)
    return datasets, metadata


def load_module_genes() -> dict[str, list[str]]:
    output: dict[str, list[str]] = {}
    for row in read_tsv(MODULE_MANIFEST):
        module_id = row["feature_id"]
        path = ROOT / row["source_path"]
        if module_id == "HUSI_CORE":
            continue
        if module_id == "SENMAYO_SASP":
            output[module_id] = [
                item["gene"].strip().upper()
                for item in read_tsv(path)
                if item["signature"] == "SenMayo" and item["gene"].strip()
            ]
        else:
            first = path.read_text(encoding="utf-8-sig").splitlines()[0]
            output[module_id] = [
                item.strip().upper() for item in first.split("\t")[2:]
                if item.strip()
            ]
        require(len(set(output[module_id])) == int(row["expected_gene_count"]),
                f"Module gene count mismatch: {module_id}")
    return output


def rank_module_score(
    genes: list[str],
    values: dict[str, list[float]],
    signature: list[str],
    negative: bool,
    senmayo_module: ModuleType,
) -> tuple[dict[str, float], int]:
    collapsed_genes, collapsed_values, _ = senmayo_module.collapse_duplicate_genes(
        genes, values
    )
    index = {gene: position for position, gene in enumerate(collapsed_genes)}
    available = [gene for gene in signature if gene in index]
    minimum = math.ceil(0.8 * len(signature))
    require(len(available) >= minimum,
            f"Module coverage {len(available)}/{len(signature)} below 80%.")
    scores: dict[str, float] = {}
    for sample, sample_values in collapsed_values.items():
        ranks = senmayo_module.average_ranks(sample_values)
        percentiles = [
            (rank - 0.5) / len(collapsed_genes) for rank in ranks
        ]
        score = statistics.fmean(
            percentiles[index[gene]] for gene in available
        )
        scores[sample] = 1.0 - score if negative else score
    return scores, len(available)


def calculate_module_scores(
    expression: dict[str, tuple[list[str], dict[str, list[float]]]],
    metadata: dict[tuple[str, str], dict[str, str]],
) -> list[dict[str, object]]:
    husi = load_module(HUSI_SCORER, "prj008_husi_v2")
    senmayo = load_module(SENMAYO_SCORER, "prj008_rank_v2")
    module_genes = load_module_genes()
    weights_path = ROOT / next(
        row["source_path"] for row in read_tsv(MODULE_MANIFEST)
        if row["feature_id"] == "HUSI_CORE"
    )
    weights = husi.load_weights(weights_path)
    preflight = {
        (row["dataset"], row["feature_id"]): (
            int(row["genes_present"]), row["coverage_gate"]
        )
        for row in read_tsv(PREFLIGHT_COVERAGE)
    }
    rows: list[dict[str, object]] = []
    for dataset, (genes, values) in expression.items():
        husi_results, husi_audit = husi.score_matrix(genes, values, weights)
        husi_scores = {
            str(row["sample_id"]): float(row["score"]) for row in husi_results
        }
        module_scores: dict[str, tuple[dict[str, float], int, str]] = {
            "HUSI_CORE": (
                husi_scores,
                int(husi_audit["weight_genes_present"]),
                "ESTIMATED",
            )
        }
        for module_id in ALL_MODULES[1:]:
            expected_present, gate = preflight[(dataset, module_id)]
            if gate != "PASS":
                module_scores[module_id] = ({}, expected_present,
                                             "NOT_ESTIMATED_COVERAGE_GATE")
                continue
            scores, present = rank_module_score(
                genes,
                values,
                module_genes[module_id],
                negative=module_id == "E2F_EXIT",
                senmayo_module=senmayo,
            )
            require(present == expected_present,
                    f"Runtime coverage changed: {dataset} {module_id}")
            module_scores[module_id] = (scores, present, "ESTIMATED")
        require(
            int(husi_audit["weight_genes_present"])
            == preflight[(dataset, "HUSI_CORE")][0],
            f"Runtime hUSI coverage changed: {dataset}",
        )
        for sample in values:
            meta = metadata[(dataset, sample)]
            for module_id in ALL_MODULES:
                scores, present, status = module_scores[module_id]
                total = int(next(
                    row["expected_gene_count"]
                    for row in read_tsv(MODULE_MANIFEST)
                    if row["feature_id"] == module_id
                ))
                rows.append({
                    "dataset": dataset,
                    "sample_id": sample,
                    "cell_model": meta["cell_model"],
                    "group": meta["group"],
                    "analysis_unit": meta["analysis_unit"],
                    "module_id": module_id,
                    "score": "" if status != "ESTIMATED" else scores[sample],
                    "genes_present": present,
                    "genes_total": total,
                    "status": status,
                })
    require(len(rows) == 92 * 9, "Unexpected sample-module row count.")
    return rows


def centered_module_rows(
    module_rows: list[dict[str, object]],
    labels: list[dict[str, str]],
) -> list[dict[str, object]]:
    label_lookup = {
        (row["dataset"], row["cell_model"], row["group_id"]): row
        for row in labels
    }
    for row in labels:
        reference = row["reference_group"]
        if not reference:
            continue
        key = (row["dataset"], row["cell_model"], reference)
        if key not in label_lookup:
            label_lookup[key] = {
                **row,
                "group_id": reference,
                "reference_group": reference,
                "label": "NA",
                "label_confidence": "NA",
                "group_total_weight": "0",
                "use_role": "ADVERSARIAL_REFERENCE",
                "notes": "deterministically derived from frozen target reference_group",
            }
    scores: dict[tuple[str, str, str, str], list[float]] = defaultdict(list)
    for row in module_rows:
        if row["status"] == "ESTIMATED":
            scores[
                (
                    str(row["dataset"]),
                    str(row["cell_model"]),
                    str(row["group"]),
                    str(row["module_id"]),
                )
            ].append(float(row["score"]))
    output: list[dict[str, object]] = []
    for row in module_rows:
        key = (
            str(row["dataset"]),
            str(row["cell_model"]),
            str(row["group"]),
        )
        label = label_lookup.get(key)
        require(label is not None, f"Missing frozen label row: {key}")
        reference = label["reference_group"] or label["group_id"]
        if row["status"] != "ESTIMATED":
            centered = ""
        else:
            ref_values = scores[
                (
                    str(row["dataset"]),
                    str(row["cell_model"]),
                    reference,
                    str(row["module_id"]),
                )
            ]
            require(bool(ref_values), f"Missing reference values: {key} {reference}")
            centered = float(row["score"]) - statistics.fmean(ref_values)
        output.append({
            **row,
            "reference_group": reference,
            "centered_score": centered,
            "label": label["label"],
            "label_confidence": label["label_confidence"],
            "group_total_weight": label["group_total_weight"],
            "perturbation_family": label["perturbation_family"],
            "use_role": label["use_role"],
        })
    return output


def training_samples(
    centered: list[dict[str, object]],
) -> list[dict[str, object]]:
    by_sample: dict[tuple[str, str], dict[str, object]] = {}
    for row in centered:
        if not str(row["use_role"]).startswith("TRAIN_"):
            continue
        key = (str(row["dataset"]), str(row["sample_id"]))
        item = by_sample.setdefault(key, {
            "dataset": row["dataset"],
            "sample_id": row["sample_id"],
            "cell_model": row["cell_model"],
            "group": row["group"],
            "label": 1 if row["label"] == "senescence" else 0,
            "group_total_weight": float(row["group_total_weight"]),
            "perturbation_family": row["perturbation_family"],
            "modules": {},
        })
        if row["module_id"] in MODEL_MODULES:
            require(row["centered_score"] != "",
                    f"Candidate module unavailable: {key} {row['module_id']}")
            item["modules"][row["module_id"]] = float(row["centered_score"])
    rows = list(by_sample.values())
    group_counts: dict[tuple[str, str, str], int] = defaultdict(int)
    for row in rows:
        group_counts[
            (str(row["dataset"]), str(row["cell_model"]), str(row["group"]))
        ] += 1
    for row in rows:
        count = group_counts[
            (str(row["dataset"]), str(row["cell_model"]), str(row["group"]))
        ]
        row["weight"] = float(row["group_total_weight"]) / count
        require(set(row["modules"]) == set(MODEL_MODULES),
                f"Incomplete candidate modules: {row['dataset']} {row['sample_id']}")
    require(len(rows) == 50, f"Unexpected training sample count: {len(rows)}")
    return rows


def robust_parameters(
    rows: list[dict[str, object]],
) -> dict[str, tuple[float, float]]:
    output: dict[str, tuple[float, float]] = {}
    for module_id in MODEL_MODULES:
        values = np.asarray([
            float(row["modules"][module_id]) for row in rows
        ], dtype=float)
        median = float(np.median(values))
        scale = 1.4826 * float(np.median(np.abs(values - median)))
        require(math.isfinite(scale) and scale > 0,
                f"Zero/nonfinite MAD scale: {module_id}")
        output[module_id] = (median, scale)
    return output


def feature_vector(
    modules: dict[str, float],
    robust: dict[str, tuple[float, float]],
) -> np.ndarray:
    z = {
        module: (float(modules[module]) - robust[module][0]) / robust[module][1]
        for module in MODEL_MODULES
    }
    confounder = max(0.0, *(z[module] for module in CONFOUNDER_COMPONENTS))
    return np.asarray([z["HUSI_CORE"], z["E2F_EXIT"], confounder], dtype=float)


def fit_model(
    rows: list[dict[str, object]],
) -> tuple[np.ndarray, dict[str, tuple[float, float]], dict[str, object]]:
    robust = robust_parameters(rows)
    x = np.vstack([
        feature_vector(row["modules"], robust) for row in rows
    ])
    y = np.asarray([int(row["label"]) for row in rows], dtype=float)
    weights = np.asarray([float(row["weight"]) for row in rows], dtype=float)
    require(set(y.tolist()) == {0.0, 1.0}, "Training fold lacks a class.")

    def objective(beta: np.ndarray) -> tuple[float, np.ndarray]:
        linear = beta[0] + x @ beta[1:]
        loss = np.sum(weights * (np.logaddexp(0.0, linear) - y * linear))
        loss += 0.5 * np.sum(beta[1:] ** 2)
        probability = 1.0 / (1.0 + np.exp(-np.clip(linear, -700, 700)))
        residual = weights * (probability - y)
        gradient = np.empty(4, dtype=float)
        gradient[0] = np.sum(residual)
        gradient[1:] = x.T @ residual + beta[1:]
        return float(loss), gradient

    result = minimize(
        objective,
        np.zeros(4, dtype=float),
        method="L-BFGS-B",
        jac=True,
        bounds=[(None, None), (0.0, None), (0.0, None), (None, 0.0)],
        options={"maxiter": 10_000, "ftol": 2.220446049250313e-09},
    )
    require(result.success, f"L-BFGS-B failed: {result.message}")
    beta = np.asarray(result.x, dtype=float)
    require(beta[1] >= -1e-12 and beta[2] >= -1e-12 and beta[3] <= 1e-12,
            "Coefficient bounds violated.")
    audit = {
        "success": bool(result.success),
        "message": str(result.message),
        "iterations": int(result.nit),
        "function_evaluations": int(result.nfev),
        "objective": float(result.fun),
        "training_samples": len(rows),
        "positive_samples": int(np.sum(y)),
        "negative_samples": int(len(y) - np.sum(y)),
        "total_weight": float(np.sum(weights)),
    }
    return beta, robust, audit


def probability(beta: np.ndarray, vector: np.ndarray) -> float:
    linear = float(beta[0] + vector @ beta[1:])
    return 1.0 / (1.0 + math.exp(-max(-700.0, min(700.0, linear))))


def module_lookup(
    centered: list[dict[str, object]],
) -> dict[tuple[str, str], dict[str, float]]:
    output: dict[tuple[str, str], dict[str, float]] = defaultdict(dict)
    for row in centered:
        if row["module_id"] in MODEL_MODULES and row["centered_score"] != "":
            output[(str(row["dataset"]), str(row["sample_id"]))][
                str(row["module_id"])
            ] = float(row["centered_score"])
    return output


def held_out(
    row: dict[str, object], split: dict[str, str]
) -> bool:
    if split["split_type"] == "leave_one_study_out":
        return row["dataset"] == split["held_out_unit"]
    if split["split_type"] == "leave_one_perturbation_family_out":
        return row["perturbation_family"] == split["held_out_unit"]
    if split["split_type"] == "final_development_fit":
        return False
    raise RuntimeError(f"Unknown split type: {split['split_type']}")


def run_fits(
    training: list[dict[str, object]],
    centered: list[dict[str, object]],
    metadata: dict[tuple[str, str], dict[str, str]],
) -> tuple[
    list[dict[str, object]],
    dict[str, dict[tuple[str, str], float]],
    dict[str, tuple[np.ndarray, dict[str, tuple[float, float]]]],
]:
    modules = module_lookup(centered)
    fit_rows: list[dict[str, object]] = []
    predictions: dict[str, dict[tuple[str, str], float]] = {}
    fit_objects: dict[
        str, tuple[np.ndarray, dict[str, tuple[float, float]]]
    ] = {}
    for split in read_tsv(SPLIT_MANIFEST):
        if split["split_type"] == "final_development_fit":
            train = list(training)
        else:
            train = [row for row in training if not held_out(row, split)]
        beta, robust, audit = fit_model(train)
        fit_objects[split["fold_id"]] = (beta, robust)
        fold_predictions: dict[tuple[str, str], float] = {}
        for key, sample_modules in modules.items():
            require(set(sample_modules) == set(MODEL_MODULES),
                    f"Prediction module set incomplete: {key}")
            fold_predictions[key] = probability(
                beta, feature_vector(sample_modules, robust)
            )
        predictions[split["fold_id"]] = fold_predictions
        fit_rows.append({
            "fold_id": split["fold_id"],
            "split_type": split["split_type"],
            "held_out_unit": split["held_out_unit"],
            "training_samples": audit["training_samples"],
            "positive_samples": audit["positive_samples"],
            "negative_samples": audit["negative_samples"],
            "total_weight": audit["total_weight"],
            "beta0_intercept": beta[0],
            "beta1_core": beta[1],
            "beta2_exit": beta[2],
            "beta3_confounder": beta[3],
            **{
                f"{module.lower()}_median": robust[module][0]
                for module in MODEL_MODULES
            },
            **{
                f"{module.lower()}_scale": robust[module][1]
                for module in MODEL_MODULES
            },
            "objective": audit["objective"],
            "iterations": audit["iterations"],
            "function_evaluations": audit["function_evaluations"],
            "convergence": "PASS",
            "optimizer_message": audit["message"],
        })
    require(len(fit_rows) == 10, "Expected 10 fitted rows.")
    return fit_rows, predictions, fit_objects


def grouped_probabilities(
    predictions: dict[tuple[str, str], float],
    metadata: dict[tuple[str, str], dict[str, str]],
) -> dict[tuple[str, str, str], list[float]]:
    output: dict[tuple[str, str, str], list[float]] = defaultdict(list)
    for key, value in predictions.items():
        meta = metadata[key]
        output[(meta["dataset"], meta["cell_model"], meta["group"])].append(value)
    return output


def internal_transport_rows(
    predictions: dict[str, dict[tuple[str, str], float]],
    labels: list[dict[str, str]],
) -> list[dict[str, object]]:
    output: list[dict[str, object]] = []
    for split in read_tsv(SPLIT_MANIFEST):
        if split["split_type"] == "final_development_fit":
            continue
        grouped = grouped_probabilities(predictions[split["fold_id"]],
                                        load_sample_metadata())
        for label in labels:
            if not label["use_role"].startswith("TRAIN_"):
                continue
            if label["use_role"] == "TRAIN_REFERENCE":
                continue
            pseudo = {
                "dataset": label["dataset"],
                "perturbation_family": label["perturbation_family"],
            }
            if not held_out(pseudo, split):
                continue
            reference = label["reference_group"]
            target_values = grouped[
                (label["dataset"], label["cell_model"], label["group_id"])
            ]
            reference_values = grouped[
                (label["dataset"], label["cell_model"], reference)
            ]
            require(target_values and reference_values,
                    f"Missing transport group: {split['fold_id']} {label['group_id']}")
            target_median = statistics.median(target_values)
            reference_median = statistics.median(reference_values)
            output.append({
                "fold_id": split["fold_id"],
                "split_type": split["split_type"],
                "held_out_unit": split["held_out_unit"],
                "dataset": label["dataset"],
                "cell_model": label["cell_model"],
                "target_group": label["group_id"],
                "reference_group": reference,
                "perturbation_family": label["perturbation_family"],
                "label": label["label"],
                "target_n": len(target_values),
                "reference_n": len(reference_values),
                "target_median_probability": target_median,
                "reference_median_probability": reference_median,
                "probability_delta": target_median - reference_median,
                "target_crosses_0_5": target_median >= 0.5,
            })
    return output


def adversarial_rows(
    predictions: dict[str, dict[tuple[str, str], float]],
    labels: list[dict[str, str]],
) -> list[dict[str, object]]:
    grouped = grouped_probabilities(
        predictions["FINAL_FIT"], load_sample_metadata()
    )
    output = []
    for label in labels:
        if "ADVERSARIAL" not in label["use_role"]:
            continue
        reference = label["reference_group"]
        target = grouped[
            (label["dataset"], label["cell_model"], label["group_id"])
        ]
        ref = grouped[
            (label["dataset"], label["cell_model"], reference)
        ]
        target_median = statistics.median(target)
        ref_median = statistics.median(ref)
        output.append({
            "dataset": label["dataset"],
            "cell_model": label["cell_model"],
            "target_group": label["group_id"],
            "reference_group": reference,
            "perturbation_family": label["perturbation_family"],
            "target_n": len(target),
            "reference_n": len(ref),
            "target_median_probability": target_median,
            "reference_median_probability": ref_median,
            "probability_delta": target_median - ref_median,
            "target_crosses_0_5": target_median >= 0.5,
            "training_allowed": "NO",
        })
    return output


def orthogonal_rows(
    centered: list[dict[str, object]],
) -> list[dict[str, object]]:
    grouped: dict[tuple[str, str, str, str], list[float]] = defaultdict(list)
    reference_lookup: dict[tuple[str, str, str], str] = {}
    role_lookup: dict[tuple[str, str, str], str] = {}
    for row in centered:
        key3 = (str(row["dataset"]), str(row["cell_model"]), str(row["group"]))
        reference_lookup[key3] = str(row["reference_group"])
        role_lookup[key3] = str(row["use_role"])
        if row["centered_score"] != "":
            grouped[(*key3, str(row["module_id"]))].append(
                float(row["centered_score"])
            )
    output = []
    for key3, reference in sorted(reference_lookup.items()):
        dataset, cell_model, group = key3
        if group == reference:
            continue
        for module_id in ALL_MODULES:
            values = grouped.get((dataset, cell_model, group, module_id), [])
            output.append({
                "dataset": dataset,
                "cell_model": cell_model,
                "target_group": group,
                "reference_group": reference,
                "use_role": role_lookup[key3],
                "module_id": module_id,
                "target_n": len(values),
                "median_control_centered_module_delta": (
                    "" if not values else statistics.median(values)
                ),
                "status": "NOT_ESTIMATED_COVERAGE_GATE" if not values
                else "ESTIMATED",
            })
    return output


def final_probability_rows(
    predictions: dict[str, dict[tuple[str, str], float]],
    centered: list[dict[str, object]],
    fit_objects: dict[
        str, tuple[np.ndarray, dict[str, tuple[float, float]]]
    ],
) -> list[dict[str, object]]:
    beta, robust = fit_objects["FINAL_FIT"]
    modules = module_lookup(centered)
    metadata = load_sample_metadata()
    output = []
    for key in sorted(modules):
        vector = feature_vector(modules[key], robust)
        meta = metadata[key]
        output.append({
            "dataset": key[0],
            "sample_id": key[1],
            "cell_model": meta["cell_model"],
            "group": meta["group"],
            "core_z": vector[0],
            "exit_z": vector[1],
            "confounder_max_z": vector[2],
            "candidate_probability": predictions["FINAL_FIT"][key],
            "threshold": 0.5,
            "classified_positive": predictions["FINAL_FIT"][key] >= 0.5,
        })
    return output


def imr90_quiescence_rows(
    predictions: dict[str, dict[tuple[str, str], float]]
) -> list[dict[str, object]]:
    grouped = grouped_probabilities(
        predictions["LOSO_GSE162175"], load_sample_metadata()
    )
    quiescence = grouped[("GSE162175", "IMR90", "quiescence")]
    output = []
    for group in (
        "doxorubicin_senescence",
        "etoposide_senescence",
        "palbociclib_senescence",
        "irradiation_senescence",
        "RAS_OIS",
    ):
        target = grouped[("GSE162175", "IMR90", group)]
        delta = statistics.median(target) - statistics.median(quiescence)
        output.append({
            "fold_id": "LOSO_GSE162175",
            "target_group": group,
            "reference_group": "quiescence",
            "target_n": len(target),
            "reference_n": len(quiescence),
            "target_median_probability": statistics.median(target),
            "reference_median_probability": statistics.median(quiescence),
            "probability_delta": delta,
            "passes": delta > 0,
        })
    return output


def build_decision(
    transport: list[dict[str, object]],
    adversarial: list[dict[str, object]],
    imr90: list[dict[str, object]],
) -> dict[str, object]:
    hcc_axes = {
        ("GSE261099", "senescent"): {
            "LOSO_GSE261099", "LOPO_TGFB"
        },
        ("GSE288534", "palbociclib"): {
            "LOSO_GSE288534", "LOPO_CDK4_6"
        },
        ("GSE153123", "RB7LP"): {
            "LOSO_GSE153123", "LOPO_RB_AXIS"
        },
    }
    hcc_rows = [
        row for row in transport
        if (str(row["dataset"]), str(row["target_group"])) in hcc_axes
        and str(row["fold_id"]) in hcc_axes[
            (str(row["dataset"]), str(row["target_group"]))
        ]
    ]
    require(len(hcc_rows) == 6, "Expected six required HCC held-out rows.")
    hcc_pass = all(float(row["probability_delta"]) > 0 for row in hcc_rows)
    imr90_pass_count = sum(bool(row["passes"]) for row in imr90)
    imr90_pass = imr90_pass_count >= 4
    lookup = {
        (str(row["dataset"]), str(row["cell_model"]), str(row["target_group"])):
            row for row in adversarial
    }
    hypoxia_rows = [
        lookup[("GSE279929", cell, "hypoxia")]
        for cell in ("Huh7", "97H", "HepG2")
    ]
    hypoxia_triggers = sum(
        float(row["probability_delta"]) > 0
        and bool(row["target_crosses_0_5"])
        for row in hypoxia_rows
    )
    hypoxia_stop = hypoxia_triggers >= 2
    hnf4_restore = lookup[("GSE260862", "Huh7", "pt3h2")]
    hnf4_loss = lookup[("GSE29084", "HepG2", "hnf4a_knockdown")]
    hnf4_stop = (
        float(hnf4_restore["probability_delta"]) > 0
        and float(hnf4_loss["probability_delta"]) > 0
    )
    damage = lookup[("GSE47739", "HepG2", "senescent")]
    apoptosis = lookup[("GSE61110", "HepG2", "etoposide_100uM")]
    damage_flag = float(damage["probability_delta"]) > 0
    apoptosis_flag = float(apoptosis["probability_delta"]) > 0
    if not hcc_pass or not imr90_pass:
        verdict = "STOP_CANDIDATE_PROMOTION_INTERNAL_TRANSPORT_FAIL"
    elif hypoxia_stop or hnf4_stop:
        verdict = (
            "DEVELOPMENTAL_MODEL_INTERNAL_TRANSPORT_PASS_"
            "SPECIFICITY_PROMOTION_STOP"
        )
    else:
        verdict = (
            "DEVELOPMENTAL_MODEL_INTERNAL_TRANSPORT_AND_"
            "ADVERSARIAL_GATE_PASS"
        )
    flags = []
    if damage_flag:
        flags.append("DAMAGE_SENSITIVITY_FLAG")
    if apoptosis_flag:
        flags.append("APOPTOSIS_SENSITIVITY_FLAG")
    if hypoxia_stop:
        flags.append("HYPOXIA_SPECIFICITY_STOP")
    if hnf4_stop:
        flags.append("BIDIRECTIONAL_HNF4A_SPECIFICITY_STOP")
    return {
        "project_id": "PRJ-2026-008",
        "protocol_id": PROTOCOL_ID,
        "execution_contract_id": EXECUTION_CONTRACT_ID,
        "real_execution": True,
        "hcc_required_held_out_rows": 6,
        "hcc_all_required_probability_deltas_positive": hcc_pass,
        "imr90_senescence_modes_above_quiescence": imr90_pass_count,
        "imr90_rule_pass": imr90_pass,
        "hypoxia_context_triggers": hypoxia_triggers,
        "hypoxia_specificity_stop": hypoxia_stop,
        "both_hnf4a_challenges_increase_probability": hnf4_stop,
        "damage_sensitivity_flag": damage_flag,
        "apoptosis_sensitivity_flag": apoptosis_flag,
        "flags": flags,
        "verdict": verdict,
        "claim_ceiling": (
            "DEVELOPMENTAL_HCC_CALIBRATED_SENESCENCE_MODEL_"
            "NOT_EXTERNALLY_VALIDATED"
        ),
        "externally_validated": False,
        "threshold_tuned": False,
        "features_selected": False,
        "hyperparameters_searched": False,
        "adversarial_data_used_in_training": False,
        "normalized_expression_matrix_written": False,
    }


def self_test(lock_dir: Path) -> None:
    manifest = make_lock_manifest(lock_dir)
    synthetic = [
        {
            "modules": {
                "HUSI_CORE": value,
                "E2F_EXIT": value,
                "P53_DAMAGE": 0.10 * value,
                "APOPTOSIS": -0.05 * value,
                "HYPOXIA": 0.20 * value,
                "EMT": -0.15 * value,
            },
            "label": int(value > 0),
            "weight": 1.0,
        }
        for value in (-2.0, -1.0, -0.5, 0.5, 1.0, 2.0)
    ]
    beta, _, audit = fit_model(synthetic)
    require(audit["success"], "Synthetic optimizer failed.")
    require(beta[1] >= 0 and beta[2] >= 0 and beta[3] <= 0,
            "Synthetic bounds failed.")
    labels = read_tsv(LABEL_MANIFEST)
    metadata = load_sample_metadata()
    coverage = {
        (row["dataset"], row["feature_id"]): row
        for row in read_tsv(PREFLIGHT_COVERAGE)
    }
    totals = {
        row["feature_id"]: int(row["expected_gene_count"])
        for row in read_tsv(MODULE_MANIFEST)
    }
    synthetic_module_rows: list[dict[str, object]] = []
    for sample_position, ((dataset, sample), meta) in enumerate(
        sorted(metadata.items())
    ):
        for module_position, module_id in enumerate(ALL_MODULES):
            coverage_row = coverage[(dataset, module_id)]
            estimated = coverage_row["coverage_gate"] == "PASS"
            synthetic_module_rows.append({
                "dataset": dataset,
                "sample_id": sample,
                "cell_model": meta["cell_model"],
                "group": meta["group"],
                "analysis_unit": meta["analysis_unit"],
                "module_id": module_id,
                "score": (
                    (sample_position + 1) * (module_position + 2) / 10000.0
                    if estimated else ""
                ),
                "genes_present": int(coverage_row["genes_present"]),
                "genes_total": totals[module_id],
                "status": "ESTIMATED" if estimated else "NOT_ESTIMATED_COVERAGE_GATE",
            })
    synthetic_centered = centered_module_rows(synthetic_module_rows, labels)
    synthetic_training = training_samples(synthetic_centered)
    synthetic_fits, synthetic_predictions, _ = run_fits(
        synthetic_training, synthetic_centered, metadata
    )
    synthetic_transport = internal_transport_rows(synthetic_predictions, labels)
    synthetic_adversarial = adversarial_rows(synthetic_predictions, labels)
    synthetic_imr90 = imr90_quiescence_rows(synthetic_predictions)
    synthetic_decision = build_decision(
        synthetic_transport, synthetic_adversarial, synthetic_imr90
    )
    require(len(synthetic_module_rows) == 828, "Synthetic module-row count failed.")
    require(len(synthetic_centered) == 828, "Synthetic centering failed.")
    require(len(synthetic_training) == 50, "Synthetic training count failed.")
    require(len(synthetic_fits) == 10, "Synthetic split execution failed.")
    require(bool(synthetic_decision["verdict"]), "Synthetic decision failed.")
    tests = {
        "frozen_boundary_validation": "PASS",
        "scipy_exact_version": scipy.__version__,
        "synthetic_optimizer": "PASS",
        "coefficient_bounds": "PASS",
        "synthetic_full_pipeline": "PASS",
        "synthetic_sample_module_rows": len(synthetic_module_rows),
        "synthetic_training_samples": len(synthetic_training),
        "synthetic_model_fits": len(synthetic_fits),
        "default_real_execution": "BLOCKED_UNLESS_EXPLICIT_FLAGS",
        "lock_manifest": manifest.relative_to(ROOT).as_posix(),
        "lock_manifest_sha256": sha256_file(manifest),
        "real_expression_read": False,
        "real_module_scores_computed": False,
        "real_model_fit": False,
    }
    (lock_dir / "self_test.json").write_text(
        json.dumps(tests, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(tests, ensure_ascii=False, indent=2))


def execute_real(output_dir: Path, lock_manifest: Path, lock_sha256: str) -> None:
    require(not output_dir.exists(), f"Output directory exists: {output_dir}")
    allowed = OUTPUTS.resolve()
    resolved = output_dir.resolve()
    require(allowed in resolved.parents, "Output directory must be under project outputs.")
    verify_frozen_boundaries()
    verify_lock_manifest(lock_manifest, lock_sha256)
    labels = read_tsv(LABEL_MANIFEST)
    expression, metadata = load_all_expression()
    module_rows = calculate_module_scores(expression, metadata)
    centered = centered_module_rows(module_rows, labels)
    training = training_samples(centered)
    fits, predictions, fit_objects = run_fits(training, centered, metadata)
    transport = internal_transport_rows(predictions, labels)
    adversarial = adversarial_rows(predictions, labels)
    orthogonal = orthogonal_rows(centered)
    final_probabilities = final_probability_rows(
        predictions, centered, fit_objects
    )
    imr90 = imr90_quiescence_rows(predictions)
    decision = build_decision(transport, adversarial, imr90)
    decision.update({
        "expression_datasets_read": len(expression),
        "biological_samples_scored": len(metadata),
        "sample_module_rows": len(module_rows),
        "model_fits": len(fits),
        "internal_transport_rows": len(transport),
        "adversarial_check_rows": len(adversarial),
        "orthogonal_construct_rows": len(orthogonal),
        "lock_manifest_sha256": lock_sha256.upper(),
    })

    output_dir.mkdir(parents=True, exist_ok=False)
    write_tsv(output_dir / "sample_module_scores.tsv", module_rows)
    write_tsv(output_dir / "centered_module_scores.tsv", centered)
    write_tsv(output_dir / "fold_parameters.tsv", fits)
    write_tsv(output_dir / "internal_transport.tsv", transport)
    write_tsv(output_dir / "imr90_vs_quiescence.tsv", imr90)
    write_tsv(output_dir / "adversarial_checks.tsv", adversarial)
    write_tsv(output_dir / "orthogonal_construct_matrix.tsv", orthogonal)
    write_tsv(output_dir / "final_sample_probabilities.tsv", final_probabilities)
    (output_dir / "decision.json").write_text(
        json.dumps(decision, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    environment = {
        "python": sys.version,
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "optimizer": "scipy.optimize.minimize L-BFGS-B",
        "protocol_id": PROTOCOL_ID,
        "execution_contract_id": EXECUTION_CONTRACT_ID,
    }
    (output_dir / "analysis_environment.json").write_text(
        json.dumps(environment, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    generated = sorted(
        [path for path in output_dir.iterdir() if path.is_file()],
        key=lambda item: item.name,
    )
    lock_rows = read_tsv(lock_manifest)
    manifest_rows = [
        {
            "file": row["file"],
            "bytes": row["bytes"],
            "sha256": row["sha256"],
            "role": "PRE_REAL_LOCKED_ASSET",
        }
        for row in lock_rows
    ]
    manifest_rows.extend({
        "file": path.relative_to(ROOT).as_posix(),
        "bytes": path.stat().st_size,
        "sha256": sha256_file(path),
        "role": "GENERATED_REAL_OUTPUT",
    } for path in generated)
    write_tsv(output_dir / "execution_manifest.tsv", manifest_rows)
    print(json.dumps(decision, ensure_ascii=False, indent=2))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--lock-dir", type=Path)
    parser.add_argument("--execute-real-data", action="store_true")
    parser.add_argument("--protocol-id")
    parser.add_argument("--lock-manifest", type=Path)
    parser.add_argument("--lock-sha256")
    parser.add_argument("--output-dir", type=Path)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    if args.self_test:
        require(not args.execute_real_data,
                "--self-test and --execute-real-data are mutually exclusive.")
        require(args.lock_dir is not None, "--lock-dir is required.")
        self_test(args.lock_dir.resolve())
        return
    if not args.execute_real_data:
        raise SystemExit(
            "Real execution is locked. Supply --execute-real-data, the exact "
            "protocol ID, lock manifest/hash and a new output directory."
        )
    require(args.protocol_id == PROTOCOL_ID,
            f"Exact --protocol-id {PROTOCOL_ID} is required.")
    require(args.lock_manifest is not None, "--lock-manifest is required.")
    require(args.lock_sha256 is not None, "--lock-sha256 is required.")
    require(args.output_dir is not None, "--output-dir is required.")
    execute_real(
        args.output_dir.resolve(),
        args.lock_manifest.resolve(),
        args.lock_sha256,
    )


if __name__ == "__main__":
    main()
