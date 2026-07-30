# Frozen upstream scoring resources

These files are the exact resources used by the frozen PRJ-2026-008 scoring
pipeline. They are included so the public GEO processed files can be converted
to the deposited scores without querying mutable gene-symbol services.

- `husi/SenOCLR_features.csv`: hUSI signed weights from
  WJPina/HUSI commit `84482843a6c73859138b29fede86c1fcdc5f9ba2`;
  SHA-256
  `ED5E7E6796F902B40E57ABEE8C5396142E1CFFDB60E26F22375D9DC306116AD1`.
  The upstream Apache-2.0 license is included at `husi/LICENSE`.
- `hgnc/hgnc_complete_set_2026-07-28.txt`: dated HGNC complete-set snapshot;
  SHA-256
  `84DDFFCBDB7761B065C8C45E4FC7F626C3BF055B3AB054DBF039AC738A935170`.
- `gene_sets/construct_v2_gene_manifest.tsv`: project-frozen signature manifest,
  including the 125-gene SenMayo list derived from the author supplement to
  Saul et al., *Nature Communications* (2022),
  DOI `10.1038/s41467-022-32552-1`.
- `gene_sets/*.gmt`: exact project-used MSigDB Hallmark and Hoshida S3 gene-set
  definitions. Their inclusion does not change the original source terms;
  downstream reuse remains subject to the original resource licenses and
  attribution requirements.

The archive-level `FILE_MANIFEST.tsv` records byte counts and SHA-256 values for
all included resources.
