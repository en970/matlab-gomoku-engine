# Test data

| File | Content |
|---|---|
| `tactical_cases.json` | 420 generated positions: 180 wins to find, 120 blocks to make, 120 legality-only checks. Labels come from an exhaustive five-cell-window oracle. |
| `generate_cases.py` | the generator; `python3 tests/generate_cases.py --seed 91 --output tests/holdout.json` makes a fresh held-out set |
| `run_tactical_suite.m` | `report = run_tactical_suite(@GomokuAI)` runs every case and lists failures |
| `deep_cases.mat` | 159 deep tactical positions (variable `cases`): own and opponent forced wins, defending threes, forks, edge decoys. Run with `gk_deepSuite(@GomokuAI)`. |
| `regression_positions.mat` | positions from lost games kept as permanent regression tests (variable `blunders`) |
