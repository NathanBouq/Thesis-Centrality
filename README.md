# Comparing and clustering centrality measures

Code for an MSc thesis at TU/e on comparing centrality measures on real-world networks with the centrality comparison curve (CCC) of Exarchakos, van der Hofstad, Nagy and Pandey, [*Bringing order to network centrality measures*](https://arxiv.org/abs/2601.16236) (2026), and on clustering the measures.

## What is here

| File | Purpose |
|---|---|
| `ccc.py` | CCC and CCCo(p) computation, ten centrality measures, and the pilot run on one SNAP network |
| `plot_pilot.py` | Heat map and average-linkage dendrogram of a CCCo(p) matrix |
| `download_snap.py` | Downloads SNAP edge lists into `data/` |
| `results/` | Output of the pilot on `ca-GrQc` |

## Run the pilot

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python download_snap.py ca-GrQc
python ccc.py data/ca-GrQc.txt.gz --p 0.05 --out results/
python plot_pilot.py results/ca-GrQc_ccco_0.05.csv figures/fig_pilot_grqc
```

`ccc.py` restricts the network to its largest connected component (n = 4,158, m = 13,422 for `ca-GrQc`), computes the measures with NetworkX, and writes the CCCo(p) matrix averaged over 10 tie-breaking seeds. The run takes about 80 seconds, mostly betweenness and load.

## How the CCC is computed

Each vertex gets a random tie-breaker u_v. The ordering (R, S) sorts by R, breaks ties by S and then by u; the ordering (S, R) does the same with R and S swapped. A vertex is in both top-k sets exactly when its later position in the two orderings is below k, so one cumulative count gives the whole curve in O(n log n) time (`ccc_curve`).

## Known issues

- For graphs with 3,000 or more vertices, `centralities` does not compute the largest eigenvalue and uses Katz with alpha = 0.01. For `ca-GrQc` this is close to 0.5/lambda_1 (about 0.011), but for other graphs the parameter must be set explicitly.
- NetworkX is slow for path-based measures on large graphs; the full study will use a faster library.
