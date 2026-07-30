#!/usr/bin/env python3
"""Rebuild frozen PRJ-2026-008 scores from public GEO processed files.

This is a technical-reproduction path, not a new analysis. It downloads and
hash-verifies the exact public files, applies the frozen identifier mapping and
normalization rules, recomputes native hUSI/SenMayo scores and the nine v2
modules, and compares them with the deposited sample-level values. It never
fits, tunes, or selects a model and never changes a frozen decision.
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
import shutil
import statistics
import sys
import tarfile
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from types import ModuleType


ROOT = Path(__file__).resolve().parent
CONFIG = ROOT / "config"
SOURCE = ROOT / "source_data"
RESOURCES = ROOT / "upstream_resources"
DEFAULT_CACHE = ROOT / "geo_cache"
DEFAULT_OUTPUT = ROOT / "reproduced_from_geo"
TOLERANCE = 1e-10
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
GMT_FILES = {
    "E2F_EXIT": "HALLMARK_E2F_TARGETS.v2026.1.Hs.gmt",
    "P53_DAMAGE": "HALLMARK_P53_PATHWAY.v2026.1.Hs.gmt",
    "APOPTOSIS": "HALLMARK_APOPTOSIS.v2026.1.Hs.gmt",
    "HYPOXIA": "HALLMARK_HYPOXIA.v2026.1.Hs.gmt",
    "EMT": "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION.v2026.1.Hs.gmt",
    "HOSHIDA_S3": "HOSHIDA_LIVER_CANCER_SUBCLASS_S3.v2026.1.Hs.gmt",
    "XENOBIOTIC": "HALLMARK_XENOBIOTIC_METABOLISM.v2026.1.Hs.gmt",
}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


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
        )
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def fetch_inputs(cache: Path, allow_download: bool) -> list[dict[str, object]]:
    audit: list[dict[str, object]] = []
    for row in read_tsv(CONFIG / "upstream_geo_files.tsv"):
        target = cache / row["cache_path"]
        expected_bytes = int(row["bytes"])
        expected_hash = row["sha256"].upper()
        valid = (
            target.is_file()
            and target.stat().st_size == expected_bytes
            and sha256(target) == expected_hash
        )
        if not valid:
            if target.exists():
                target.unlink()
            if not allow_download:
                raise FileNotFoundError(
                    f"Missing or invalid cached GEO file: {target}"
                )
            target.parent.mkdir(parents=True, exist_ok=True)
            partial = target.with_suffix(target.suffix + ".partial")
            request = urllib.request.Request(
                row["url"], headers={"User-Agent": "PRJ-2026-008-reproduction/1.1"}
            )
            with urllib.request.urlopen(request, timeout=180) as response:
                with partial.open("wb") as handle:
                    shutil.copyfileobj(response, handle)
            require(
                partial.stat().st_size == expected_bytes,
                f"Downloaded byte count changed: {row['dataset']} {row['role']}",
            )
            require(
                sha256(partial) == expected_hash,
                f"Downloaded SHA-256 changed: {row['dataset']} {row['role']}",
            )
            partial.replace(target)
        audit.append(
            {
                "dataset": row["dataset"],
                "role": row["role"],
                "cache_path": target.relative_to(cache).as_posix(),
                "bytes": target.stat().st_size,
                "sha256": sha256(target),
                "source_url": row["url"],
                "status": "PASS",
            }
        )
    return audit


def load_module(path: Path, name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    require(spec is not None and spec.loader is not None, f"Cannot import {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def hgnc_maps() -> tuple[set[str], dict[str, str], dict[str, str]]:
    approved: set[str] = set()
    aliases: dict[str, str] = {}
    ensembl: dict[str, str] = {}
    path = RESOURCES / "hgnc" / "hgnc_complete_set_2026-07-28.txt"
    require(
        sha256(path)
        == "84DDFFCBDB7761B065C8C45E4FC7F626C3BF055B3AB054DBF039AC738A935170",
        "Frozen HGNC snapshot hash mismatch.",
    )
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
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
    return token if token in approved else aliases.get(token)


def symbols_from_annotation(
    value: str, approved: set[str], aliases: dict[str, str]
) -> set[str]:
    import re

    output: set[str] = set()
    for token in re.split(r"\s*///\s*|\s*//\s*|[;,|]", value):
        symbol = canonicalize(token, approved, aliases)
        if symbol:
            output.add(symbol)
    return output


def median_collapse(
    rows: dict[str, list[list[float]]], samples: list[str]
) -> tuple[list[str], dict[str, list[float]]]:
    genes = sorted(rows)
    values = {sample: [] for sample in samples}
    for gene in genes:
        vectors = rows[gene]
        for index, sample in enumerate(samples):
            values[sample].append(
                statistics.median(vector[index] for vector in vectors)
            )
    return genes, values


def drop_all_zero(
    genes: list[str], values: dict[str, list[float]]
) -> tuple[list[str], dict[str, list[float]]]:
    keep = [
        index
        for index in range(len(genes))
        if any(values[sample][index] != 0 for sample in values)
    ]
    return (
        [genes[index] for index in keep],
        {
            sample: [sample_values[index] for index in keep]
            for sample, sample_values in values.items()
        },
    )


def log1p_values(values: dict[str, list[float]]) -> dict[str, list[float]]:
    return {
        sample: [math.log1p(value) for value in sample_values]
        for sample, sample_values in values.items()
    }


def log1p_cpm(values: dict[str, list[float]]) -> dict[str, list[float]]:
    output: dict[str, list[float]] = {}
    for sample, sample_values in values.items():
        total = math.fsum(sample_values)
        require(total > 0, f"Non-positive library size: {sample}")
        output[sample] = [
            math.log1p(value * 1_000_000.0 / total) for value in sample_values
        ]
    return output


def read_series_matrix(
    path: Path,
) -> tuple[list[str], list[str], dict[str, list[float]]]:
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
        iterator = iter(handle)
        for raw in iterator:
            if raw.rstrip("\r\n").lower() != "!series_matrix_table_begin":
                continue
            header = next(csv.reader([next(iterator)], delimiter="\t"))
            samples = [item.strip().strip('"') for item in header[1:]]
            features: list[str] = []
            values = {sample: [] for sample in samples}
            for line in iterator:
                line = line.rstrip("\r\n")
                if line.lower() == "!series_matrix_table_end":
                    break
                row = next(csv.reader([line], delimiter="\t"))
                require(len(row) == len(header), f"Column mismatch: {path}")
                features.append(row[0].strip().strip('"'))
                for sample, raw_value in zip(samples, row[1:]):
                    value = float(raw_value.strip().strip('"'))
                    require(math.isfinite(value), f"Non-finite value: {path}")
                    values[sample].append(value)
            return features, samples, values
    raise ValueError(f"No series matrix table: {path}")


def read_geo_annotation(path: Path) -> dict[str, set[str]]:
    import re

    mapping: dict[str, set[str]] = defaultdict(set)
    header: list[str] | None = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith(("^", "!", "#")) or not line:
                continue
            row = line.split("\t")
            if header is None:
                header = row
                continue
            probe = row[header.index("ID")].strip()
            raw_symbol = row[header.index("Gene symbol")].strip()
            for symbol in re.split(r"\s*///\s*|\s*//\s*|[;,]\s*", raw_symbol):
                if symbol and symbol != "---":
                    mapping[probe].add(symbol.upper())
    return mapping


def expand_features(
    features: list[str],
    values: dict[str, list[float]],
    mapping: dict[str, set[str]],
) -> tuple[list[str], dict[str, list[float]]]:
    rows: dict[str, list[list[float]]] = defaultdict(list)
    for index, feature in enumerate(features):
        vector = [values[sample][index] for sample in values]
        for gene in sorted(mapping.get(feature, set())):
            rows[gene].append(vector)
    require(bool(rows), "No features mapped to genes.")
    return median_collapse(rows, list(values))


def load_xls(cache: Path):
    try:
        import xlrd  # type: ignore
    except ImportError as exc:
        raise RuntimeError(
            "The GEO-to-score route requires xlrd==2.0.2; "
            "run: python -m pip install -r requirements-upstream.txt"
        ) from exc
    gz_path = cache / "GSE260862" / "GSE260862_gene_expression.xls.gz"
    raw = gzip.decompress(gz_path.read_bytes())
    return xlrd.open_workbook(file_contents=raw, on_demand=True)


def load_gse261099(cache: Path) -> tuple[list[str], dict[str, list[float]]]:
    workbook = load_xls(cache)
    sheet = workbook.sheet_by_name("gene_expression")
    crosswalk: dict[str, str] = {}
    for row_index in range(1, sheet.nrows):
        ensg = str(sheet.cell_value(row_index, 0)).strip().split(".")[0]
        symbol = str(sheet.cell_value(row_index, 1)).strip().upper()
        if ensg and symbol:
            crosswalk.setdefault(ensg, symbol)
    workbook.release_resources()
    path = cache / "GSE261099" / "GSE261099_HCC_TGF_RNASeq_FPKM.csv.gz"
    rows: dict[str, list[list[float]]] = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        samples = header[2:]
        for row in reader:
            gene = crosswalk.get(row[1].strip().split(".")[0])
            if gene:
                rows[gene].append([float(value) for value in row[2:]])
    genes, values = median_collapse(rows, samples)
    genes, values = drop_all_zero(genes, values)
    return genes, values


def load_gse288534(cache: Path) -> tuple[list[str], dict[str, list[float]]]:
    path = cache / "GSE288534" / "GSE288534_Palbo_Genecount.txt.gz"
    rows: dict[str, list[list[float]]] = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        samples = header[1:]
        for row in reader:
            gene = row[0].strip().upper()
            if len(row) == len(header) and gene and all(x.strip() for x in row[1:]):
                rows[gene].append([float(value) for value in row[1:]])
    genes, values = median_collapse(rows, samples)
    genes, values = drop_all_zero(genes, values)
    return genes, values


def load_gse260862(cache: Path) -> tuple[list[str], dict[str, list[float]]]:
    workbook = load_xls(cache)
    sheet = workbook.sheet_by_name("gene_expression")
    samples = [
        str(sheet.cell_value(0, col)).replace("_FPKM", "") for col in range(4, 10)
    ]
    rows: dict[str, list[list[float]]] = defaultdict(list)
    for row_index in range(1, sheet.nrows):
        gene = str(sheet.cell_value(row_index, 1)).strip().upper()
        if gene:
            rows[gene].append(
                [float(sheet.cell_value(row_index, col)) for col in range(4, 10)]
            )
    workbook.release_resources()
    genes, values = median_collapse(rows, samples)
    genes, values = drop_all_zero(genes, values)
    return genes, values


def load_microarray(
    matrix_path: Path, annotation_path: Path
) -> tuple[list[str], dict[str, list[float]]]:
    features, _, values = read_series_matrix(matrix_path)
    raw_mapping = read_geo_annotation(annotation_path)
    mapping = {
        probe: symbols
        for probe, symbols in raw_mapping.items()
        if len(symbols) == 1
    }
    return expand_features(features, values, mapping)


def read_soft_sample_matrix(
    path: Path,
) -> tuple[list[str], list[str], dict[str, list[float]]]:
    order: list[str] = []
    by_sample: dict[str, dict[str, float]] = {}
    current: str | None = None
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
        iterator = iter(handle)
        for raw in iterator:
            line = raw.rstrip("\r\n")
            if line.startswith("^SAMPLE = "):
                current = line.split(" = ", 1)[1].strip()
                order.append(current)
                by_sample[current] = {}
            elif current and line.lower() == "!sample_table_begin":
                header = next(iterator).rstrip("\r\n").split("\t")
                id_index, value_index = header.index("ID_REF"), header.index("VALUE")
                for table_line in iterator:
                    fields = table_line.rstrip("\r\n").split("\t")
                    if fields[0].lower() == "!sample_table_end":
                        break
                    by_sample[current][fields[id_index].strip().strip('"')] = float(
                        fields[value_index]
                    )
    require(bool(order), f"No sample tables: {path}")
    features = list(by_sample[order[0]])
    require(
        all(set(by_sample[sample]) == set(features) for sample in order),
        "SOFT sample feature sets differ.",
    )
    return (
        features,
        order,
        {
            sample: [by_sample[sample][feature] for feature in features]
            for sample in order
        },
    )


def read_soft_platform_map(
    path: Path, approved: set[str], aliases: dict[str, str]
) -> dict[str, set[str]]:
    with gzip.open(path, "rt", encoding="utf-8-sig", errors="replace") as handle:
        iterator = iter(handle)
        for raw in iterator:
            if raw.rstrip("\r\n").lower() != "!platform_table_begin":
                continue
            header = next(iterator).rstrip("\r\n").split("\t")
            id_index = header.index("ID")
            symbol_name = next(
                name for name in ("GENE_SYMBOL", "Gene Symbol") if name in header
            )
            symbol_index = header.index(symbol_name)
            mapping: dict[str, set[str]] = {}
            for line in iterator:
                line = line.rstrip("\r\n")
                if line.lower() == "!platform_table_end":
                    break
                fields = line.split("\t")
                mapping[fields[id_index].strip().strip('"')] = symbols_from_annotation(
                    fields[symbol_index], approved, aliases
                )
            return mapping
    raise ValueError(f"No platform table: {path}")


def read_count_matrix(
    path: Path,
) -> tuple[list[str], list[str], dict[str, list[float]]]:
    with gzip.open(path, "rt", encoding="utf-8-sig") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        require(header[0] == "ID", "Count matrix first column changed.")
        samples = header[1:]
        features: list[str] = []
        values = {sample: [] for sample in samples}
        for row in reader:
            require(len(row) == len(header), "Count matrix column mismatch.")
            features.append(row[0].split(".", 1)[0])
            for sample, raw in zip(samples, row[1:]):
                values[sample].append(float(raw))
    return features, samples, values


def load_v13(
    cache: Path,
    approved: set[str],
    aliases: dict[str, str],
    ensembl: dict[str, str],
) -> dict[str, tuple[list[str], dict[str, list[float]]]]:
    output: dict[str, tuple[list[str], dict[str, list[float]]]] = {}
    soft = cache / "GSE153123" / "GSE153123_family.soft.gz"
    features, _, values = read_soft_sample_matrix(soft)
    output["GSE153123"] = expand_features(
        features, values, read_soft_platform_map(soft, approved, aliases)
    )
    for dataset in ("GSE17546", "GSE61110"):
        matrix = cache / dataset / f"{dataset}_series_matrix.txt.gz"
        family = cache / dataset / f"{dataset}_family.soft.gz"
        features, _, values = read_series_matrix(matrix)
        output[dataset] = expand_features(
            features, values, read_soft_platform_map(family, approved, aliases)
        )
    counts = cache / "GSE162175" / "GSE162175_Rawcounts.txt.gz"
    features, _, raw = read_count_matrix(counts)
    mapping = {
        feature: {ensembl[feature]} if feature in ensembl else set()
        for feature in features
    }
    output["GSE162175"] = expand_features(
        features, log1p_cpm(raw), mapping
    )
    return output


def load_gse279929(
    cache: Path, approved: set[str], aliases: dict[str, str]
) -> tuple[list[str], dict[str, list[float]]]:
    mapping_rows = read_tsv(CONFIG / "model_development_v2_sample_mapping.tsv")
    mapping = {row["archive_member"]: row["gsm"] for row in mapping_rows}
    path = cache / "GSE279929" / "GSE279929_RAW.tar"
    by_member: dict[str, dict[str, tuple[float, str | None]]] = {}
    union_ids: set[str] = set()
    id_symbols: dict[str, set[str]] = defaultdict(set)
    with tarfile.open(path, "r") as archive:
        members = sorted(archive.getmembers(), key=lambda item: item.name)
        require(len(members) == 6, "GSE279929 archive member count changed.")
        for member in members:
            require(member.name in mapping, f"Unmapped GSE279929 member: {member.name}")
            extracted = archive.extractfile(member)
            require(extracted is not None, f"Cannot read {member.name}")
            rows: dict[str, tuple[float, str | None]] = {}
            with gzip.open(
                io.BytesIO(extracted.read()), "rt", encoding="utf-8-sig"
            ) as handle:
                for row in csv.DictReader(handle, delimiter="\t"):
                    gene_id = row["gene_id"].strip()
                    if not gene_id.isdigit():
                        continue
                    value = float(row["FPKM"])
                    require(value > 0 and math.isfinite(value), "Invalid GSE279929 FPKM.")
                    symbol = canonicalize(row["Symbol"], approved, aliases)
                    rows[gene_id] = (value, symbol)
                    union_ids.add(gene_id)
                    if symbol:
                        id_symbols[gene_id].add(symbol)
            by_member[member.name] = rows
    require(len(union_ids) == 16588, "GSE279929 numeric-ID union changed.")
    require(
        not {gene: value for gene, value in id_symbols.items() if len(value) > 1},
        "GSE279929 symbol conflicts changed.",
    )
    symbol_ids: dict[str, list[str]] = defaultdict(list)
    for gene_id in sorted(union_ids, key=int):
        if id_symbols.get(gene_id):
            symbol_ids[next(iter(id_symbols[gene_id]))].append(gene_id)
    genes = sorted(symbol_ids)
    values: dict[str, list[float]] = {}
    for member, rows in by_member.items():
        values[mapping[member]] = [
            statistics.fmean(
                [
                    math.log1p(rows[gene_id][0]) if gene_id in rows else 0.0
                    for gene_id in symbol_ids[symbol]
                ]
            )
            for symbol in genes
        ]
    require(len(genes) == 15593, "GSE279929 canonical gene count changed.")
    return genes, values


def load_expression(
    cache: Path,
) -> dict[str, tuple[list[str], dict[str, list[float]]]]:
    approved, aliases, ensembl = hgnc_maps()
    output = {
        "GSE261099": load_gse261099(cache),
        "GSE288534": load_gse288534(cache),
        "GSE47739": load_microarray(
            cache / "GSE47739" / "GSE47739_series_matrix.txt.gz",
            cache / "platform" / "GPL6244.annot.gz",
        ),
        "GSE260862": load_gse260862(cache),
        "GSE29084": load_microarray(
            cache / "GSE29084" / "GSE29084_series_matrix.txt.gz",
            cache / "platform" / "GPL570.annot.gz",
        ),
    }
    output.update(load_v13(cache, approved, aliases, ensembl))
    output["GSE279929"] = load_gse279929(cache, approved, aliases)
    require(len(output) == 10, "Expected ten expression data sets.")
    return output


def signature_genes() -> dict[str, list[str]]:
    manifest = read_tsv(
        RESOURCES / "gene_sets" / "construct_v2_gene_manifest.tsv"
    )
    senmayo = [
        row["gene"].strip().upper()
        for row in manifest
        if row["signature"] == "SenMayo" and row["gene"].strip()
    ]
    require(len(set(senmayo)) == 125, "SenMayo gene count changed.")
    output = {"SENMAYO_SASP": senmayo}
    for module, filename in GMT_FILES.items():
        fields = (
            RESOURCES / "gene_sets" / filename
        ).read_text(encoding="utf-8-sig").splitlines()[0].split("\t")
        output[module] = [gene.strip().upper() for gene in fields[2:] if gene.strip()]
    expected = {
        "E2F_EXIT": 200,
        "P53_DAMAGE": 200,
        "APOPTOSIS": 161,
        "HYPOXIA": 200,
        "EMT": 200,
        "HOSHIDA_S3": 266,
        "XENOBIOTIC": 200,
    }
    for module, count in expected.items():
        require(len(set(output[module])) == count, f"{module} gene count changed.")
    return output


def canonicalize_expression(
    genes: list[str],
    values: dict[str, list[float]],
    approved: set[str],
    aliases: dict[str, str],
) -> tuple[list[str], dict[str, list[float]]]:
    rows: dict[str, list[list[float]]] = defaultdict(list)
    for index, raw_gene in enumerate(genes):
        gene = canonicalize(raw_gene, approved, aliases)
        if gene:
            rows[gene].append([values[sample][index] for sample in values])
    return median_collapse(rows, list(values))


def rank_module(
    genes: list[str],
    values: dict[str, list[float]],
    signature: list[str],
    negative: bool,
    senmayo: ModuleType,
) -> tuple[dict[str, float], int]:
    collapsed_genes, collapsed_values, _ = senmayo.collapse_duplicate_genes(
        genes, values
    )
    index = {gene: position for position, gene in enumerate(collapsed_genes)}
    available = [gene for gene in signature if gene in index]
    require(
        len(available) >= math.ceil(0.8 * len(signature)),
        "Frozen module coverage fell below 80%.",
    )
    scores: dict[str, float] = {}
    for sample, sample_values in collapsed_values.items():
        ranks = senmayo.average_ranks(sample_values)
        percentiles = [(rank - 0.5) / len(collapsed_genes) for rank in ranks]
        score = statistics.fmean(percentiles[index[gene]] for gene in available)
        scores[sample] = 1.0 - score if negative else score
    return scores, len(available)


def score_all(
    expression: dict[str, tuple[list[str], dict[str, list[float]]]]
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    husi = load_module(ROOT / "code" / "03_score_husi_rawrho_v1.py", "geo_husi")
    senmayo = load_module(ROOT / "code" / "02_score_senmayo_rank_v1.py", "geo_senmayo")
    weights_path = RESOURCES / "husi" / "SenOCLR_features.csv"
    require(
        sha256(weights_path)
        == "ED5E7E6796F902B40E57ABEE8C5396142E1CFFDB60E26F22375D9DC306116AD1",
        "hUSI weights hash mismatch.",
    )
    weights = husi.load_weights(weights_path)
    signatures = signature_genes()
    senmayo_genes = signatures["SENMAYO_SASP"]
    v1_2_expected = read_tsv(SOURCE / "v1_2_sample_scores.tsv")
    v1_3_expected = read_tsv(SOURCE / "v1_3_sample_scores.tsv")
    v2_expected = read_tsv(SOURCE / "v2_sample_module_scores.tsv")
    expected_v1_2_models = {
        dataset: sorted(
            {
                row["model_id"]
                for row in v1_2_expected
                if row["dataset"] == dataset
            }
        )
        for dataset in {row["dataset"] for row in v1_2_expected}
    }
    expected_v1_3_models = {
        dataset: sorted(
            {
                row["model_id"]
                for row in v1_3_expected
                if row["dataset"] == dataset
            }
        )
        for dataset in {row["dataset"] for row in v1_3_expected}
    }

    def native_rows(
        expected_models: dict[str, list[str]],
        expression_input: dict[str, tuple[list[str], dict[str, list[float]]]],
    ) -> list[dict[str, object]]:
        rows: list[dict[str, object]] = []
        for dataset, models in expected_models.items():
            genes, values = expression_input[dataset]
            for model in models:
                if model == "hUSI_rawrho_v1":
                    scored, _ = husi.score_matrix(genes, values, weights)
                else:
                    scored, _ = senmayo.score_matrix(
                        genes, values, senmayo_genes
                    )
                for row in scored:
                    rows.append(
                        {
                            "dataset": dataset,
                            "sample_id": row["sample_id"],
                            "model_id": model,
                            "score": row["score"],
                        }
                    )
        return rows

    v1_2_expression = dict(expression)
    for dataset in ("GSE261099", "GSE260862"):
        genes, values = expression[dataset]
        v1_2_expression[dataset] = (genes, log1p_values(values))
    genes, values = expression["GSE288534"]
    v1_2_expression["GSE288534"] = (genes, log1p_cpm(values))
    v1_2 = native_rows(expected_v1_2_models, v1_2_expression)
    v1_3 = native_rows(expected_v1_3_models, expression)
    approved, aliases, _ = hgnc_maps()
    v2_expression = dict(expression)
    for dataset in (
        "GSE261099",
        "GSE288534",
        "GSE47739",
        "GSE260862",
        "GSE29084",
    ):
        genes, values = expression[dataset]
        v2_expression[dataset] = canonicalize_expression(
            genes, values, approved, aliases
        )
    expected_metadata = {
        (row["dataset"], row["sample_id"]): row for row in v2_expected
    }
    v2: list[dict[str, object]] = []
    for dataset, (genes, values) in v2_expression.items():
        husi_scored, husi_audit = husi.score_matrix(genes, values, weights)
        module_scores: dict[str, tuple[dict[str, float], int, str]] = {
            "HUSI_CORE": (
                {str(row["sample_id"]): float(row["score"]) for row in husi_scored},
                int(husi_audit["weight_genes_present"]),
                "ESTIMATED",
            )
        }
        for module in ALL_MODULES[1:]:
            expected_rows = [
                row
                for row in v2_expected
                if row["dataset"] == dataset and row["module_id"] == module
            ]
            expected_status = {row["status"] for row in expected_rows}
            require(len(expected_status) == 1, f"Mixed expected status: {dataset} {module}")
            expected_present = {int(row["genes_present"]) for row in expected_rows}
            require(len(expected_present) == 1, f"Mixed expected coverage: {dataset} {module}")
            if expected_status == {"NOT_ESTIMATED_COVERAGE_GATE"}:
                module_scores[module] = ({}, next(iter(expected_present)), next(iter(expected_status)))
            else:
                scores, present = rank_module(
                    genes,
                    values,
                    signatures[module],
                    module == "E2F_EXIT",
                    senmayo,
                )
                require(
                    present == next(iter(expected_present)),
                    f"Coverage changed: {dataset} {module}",
                )
                module_scores[module] = (scores, present, "ESTIMATED")
        for sample in values:
            meta = expected_metadata[(dataset, sample)]
            for module in ALL_MODULES:
                scores, present, status = module_scores[module]
                v2.append(
                    {
                        "dataset": dataset,
                        "sample_id": sample,
                        "cell_model": meta["cell_model"],
                        "group": meta["group"],
                        "analysis_unit": meta["analysis_unit"],
                        "module_id": module,
                        "score": "" if status != "ESTIMATED" else scores[sample],
                        "genes_present": present,
                        "genes_total": meta["genes_total"],
                        "status": status,
                    }
                )
    require(len(v2) == 828, "Expected 92 x 9 v2 module rows.")
    return v1_2, v1_3, v2


def verify_rows(
    observed: list[dict[str, object]],
    expected_path: Path,
    keys: tuple[str, ...],
) -> dict[str, object]:
    expected = read_tsv(expected_path)
    observed_map = {
        tuple(str(row[key]) for key in keys): row for row in observed
    }
    expected_map = {
        tuple(str(row[key]) for key in keys): row for row in expected
    }
    require(set(observed_map) == set(expected_map), f"Row identities changed: {expected_path}")
    maximum = 0.0
    compared = 0
    for key, expected_row in expected_map.items():
        expected_score = expected_row["score"]
        observed_score = str(observed_map[key]["score"])
        if expected_score == "" and observed_score == "":
            continue
        difference = abs(float(expected_score) - float(observed_score))
        maximum = max(maximum, difference)
        compared += 1
        require(
            difference <= TOLERANCE,
            f"Score mismatch {expected_path.name} {key}: {difference}",
        )
        if "genes_present" in observed_map[key]:
            require(
                int(observed_map[key]["genes_present"])
                == int(expected_row["genes_present"]),
                f"Coverage mismatch {expected_path.name} {key}",
            )
            require(
                str(observed_map[key]["status"]) == expected_row["status"],
                f"Status mismatch {expected_path.name} {key}",
            )
    return {
        "expected_file": expected_path.relative_to(ROOT).as_posix(),
        "rows": len(expected),
        "score_comparisons": compared,
        "maximum_absolute_difference": maximum,
        "tolerance": TOLERANCE,
        "status": "PASS",
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path, default=DEFAULT_CACHE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--no-download",
        action="store_true",
        help="Require a complete, hash-valid cache; never access the network.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    started = datetime.now(timezone.utc)
    cache = args.cache.resolve()
    output = args.output.resolve()
    file_audit = fetch_inputs(cache, allow_download=not args.no_download)
    expression = load_expression(cache)
    v1_2, v1_3, v2 = score_all(expression)
    checks = {
        "v1_2": verify_rows(
            v1_2,
            SOURCE / "v1_2_sample_scores.tsv",
            ("dataset", "sample_id", "model_id"),
        ),
        "v1_3": verify_rows(
            v1_3,
            SOURCE / "v1_3_sample_scores.tsv",
            ("dataset", "sample_id", "model_id"),
        ),
        "v2": verify_rows(
            v2,
            SOURCE / "v2_sample_module_scores.tsv",
            ("dataset", "sample_id", "module_id"),
        ),
    }
    output.mkdir(parents=True, exist_ok=True)
    write_tsv(output / "download_and_hash_audit.tsv", file_audit)
    write_tsv(output / "v1_2_sample_scores.tsv", v1_2)
    write_tsv(output / "v1_3_sample_scores.tsv", v1_3)
    write_tsv(output / "v2_sample_module_scores.tsv", v2)
    finished = datetime.now(timezone.utc)
    summary = {
        "project_id": "PRJ-2026-008",
        "scope": "GEO-accession-to-processed-expression-to-frozen-score",
        "datasets": len(expression),
        "unique_biological_samples": 92,
        "downloaded_or_verified_files": len(file_audit),
        "model_refitting": False,
        "model_tuning": False,
        "new_inference": False,
        "checks": checks,
        "started_utc": started.isoformat(),
        "finished_utc": finished.isoformat(),
        "elapsed_seconds": (finished - started).total_seconds(),
        "status": "PASS",
    }
    (output / "accession_to_score_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
