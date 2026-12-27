# Reports of the identity-explicit scorer

| Folder | What it holds |
| --- | --- |
| `pilot/report.json` | Pilot of the fixture validation: the smooth allocation at three tail masses. A full run requires a successful pilot on the same source files. |
| `full/report.json` | Full fixture validation against an independent 80-digit decimal oracle: 19 unit tests (none skipped), the tail-mass ladder and its controls (126 rows), the ideal scaling identity and the precision probes. Status `PASS_FIXTURES`. |
| `remeasure/` | Remeasurement of the 24 stored objects with the identity-explicit scorer: 216 scale settings, 180 correspondence perturbations and 48 controls (444 batteries) and both 999-draw native row-order streams, compared with the values saved by the archived scorer. Status `PASS_AGREES_WITH_ARCHIVED_V2`, no mismatch under the fixed tolerances. |

Each report records the SHA-256 of the files that produced it, which are the files in this repository.

## Running it again

The two drivers start only when given a JSON receipt that names the files they use by SHA-256 and sets the time and memory limits; they never overwrite an existing output folder. `scripts/make_replay_receipt.py` writes the receipt. The tolerances of the remeasurement are 1e-12 for geometry and 1e-10 (absolute and relative) for coherence.

```bash
python3 scripts/make_replay_receipt.py validate-pilot /tmp/pilot-receipt.json
python3 scripts/validate_raag_v3.py --pilot --receipt /tmp/pilot-receipt.json --output-dir evidence/raag-v3/replay-pilot

python3 scripts/make_replay_receipt.py validate-full /tmp/full-receipt.json --pilot-report evidence/raag-v3/replay-pilot/report.json
python3 scripts/validate_raag_v3.py --receipt /tmp/full-receipt.json --output-dir evidence/raag-v3/replay-full

python3 scripts/make_replay_receipt.py remeasure /tmp/remeasure-receipt.json
python3 scripts/remeasure_v3.py --receipt /tmp/remeasure-receipt.json --output-dir evidence/raag-v3/replay-remeasure
```

The fixture validation takes under a minute on one thread; the remeasurement uses at most two threads.
