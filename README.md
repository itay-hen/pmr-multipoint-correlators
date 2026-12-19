# Multipoint Matsubara correlators in PMR-QMC

Code and data for the paper *Multipoint Matsubara correlators in permutation-matrix
representation quantum Monte Carlo* by Itay Hen (manuscript in preparation).

The paper derives estimators for frequency-resolved correlators of three or more operators in
permutation-matrix representation (PMR) quantum Monte Carlo, for diagonal insertions, for
off-diagonal insertions that appear in the Hamiltonian (tagged hops), and for arbitrary
insertions (an independent direct sampler). This repository holds the programs that check the
formulas on small matrices and the Monte Carlo runs on spin rings, together with the raw data
behind every number in the paper's tables.

## Files

| File | Purpose | In the paper |
|---|---|---|
| `worked_example.py` | Single spin, closed walks summed order by order; checks the two- and three-operator formulas | Sec. IV E, Table II |
| `identities.py` | Small-matrix checks of the cut rule, layered exponential, bounds and tagged-hop formula | Sec. VII A |
| `moments.py` | Walk-by-walk check of the count-moment bound on a complex three-state Hamiltonian | Sec. VII A, Theorem 4 |
| `multipoint_checks.py` | Direct-sampler check on a two-level Hamiltonian with three noncommuting operators | Sec. VII A |
| `manyspin.c` | Spin-ring Monte Carlo: `t` walk and event-time estimators, `p` event-time estimator only, `d` direct sampler | Secs. VII B, VII D |
| `run_production.sh` | Exact production commands and seeds for `manyspin` | Tables III, IV, VI |
| `exact.py` | Dense references for rings of 4, 6 and 8 spins | Tables III, VI |
| `analyze.py` | Builds `results/summary.json` from the raw batches | Tables III, IV, VI |
| `fill_tables.py` | Prints the LaTeX rows of Tables III, IV and VI | |
| `tagged.c`, `run_tagged.sh` | Event-time Monte Carlo for tagged and mixed insertions, with commands and seeds | Sec. VII C, Table V |
| `analyze_tagged.py` | Dense references, errors, second moments and bounds for those runs; prints Table V rows | Table V |
| `results/` | Raw Monte Carlo batches (`raw_*.txt`) and the JSON outputs of every script | all |

Raw-file prefixes: `t` thermal walks (walk and event-time estimators), `u` a second independent
64-spin walk run, `p` event-time-only reference runs, `d` direct sampler, `g` tagged insertions.
The column layout of each is given at the top of `run_production.sh` and `tagged.c`.

## Build

```
cc -O3 -march=native -ffast-math -o manyspin manyspin.c -lm
cc -O3 -march=native -ffast-math -o tagged tagged.c -lm
pip install -r requirements.txt
```

## Reproduce

Run everything from the repository root. The Python checks take a few seconds each and
rewrite the JSON files in `results/`; with the recorded raw data they reproduce them exactly.

```
python3 worked_example.py
python3 identities.py
python3 moments.py
python3 multipoint_checks.py     # writes to a new folder under rerun_outputs/
python3 exact.py
python3 analyze.py
python3 analyze_tagged.py
python3 fill_tables.py
```

The Monte Carlo production runs regenerate the raw batches (16 independent chains per system
size, run in parallel):

```
sh run_production.sh ./manyspin
sh run_tagged.sh ./tagged
```

## License

MIT; see `LICENSE`.
