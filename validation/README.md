# Validation of the identity-explicit scorer

| File | Role |
| --- | --- |
| `PROTOCOL_RAAG_V3.md` | Fixtures, expected statuses, tolerances and precision probes, fixed before the validation runs |
| `raag_v3_oracle.py` | Independent oracle: ordinary Python distance enumeration, identity sorting, breadth-first hops and precision-80 decimal logarithms. It does not import the scorer. |
| `test_raag_v3.py` | The 19 numerical tests: self and tie semantics, duplicate groups larger than `k+1`, identity alignment, native semantics, support guards, joint row reorder and a tie-free geometric oracle |

The scorer under test is `scripts/local_raag_v3.py`; the drivers are `scripts/validate_raag_v3.py` and `scripts/remeasure_v3.py`, and their reports are in `evidence/raag-v3/`.

Run the tests from the repository root with `python3 -m unittest validation.test_raag_v3` (a few seconds; `pytest` also works).
