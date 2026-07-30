# Fixed output-hash scope

Two independent clean-directory executions of
`python run_reproduction.py --from-geo --no-download` used the same
hash-verified public-file cache only as a download substitute.

- Fixed substantive numerical outputs: 6.
- Byte counts identical across the two runs: 6/6.
- SHA-256 values identical across the two runs: 6/6.
- `reproduction_summary.json` complete-file SHA-256 identical: no, as expected.

The fixed outputs are the v1.2 and v1.3 effect tables, the three v2 contrast
tables, and the final-sample probability table. The complete comparison is in
`fixed_output_hash_scope_two_run_comparison.tsv`.

`reproduction_summary.json` and `clean_run_log.json` contain timestamps and
elapsed time. They remain auditable run records but are excluded from the fixed
cross-run hash registry.
