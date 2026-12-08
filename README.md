# Thesis-Centrality

Compares centrality measures on SNAP networks with the centrality comparison curve (CCC) of [Exarchakos et al. (2026)](https://arxiv.org/abs/2601.16236), and clusters the measures.

## Files

- `ccc.py`: CCC and CCCo(p), ten centrality measures, pilot run on one network.
- `plot_pilot.py`: heat map and dendrogram of a CCCo(p) matrix.
- `download_snap.py`: downloads SNAP edge lists into `data/`.
- `results/`: pilot output for `ca-GrQc`.

## Run

    pip install -r requirements.txt
    python download_snap.py ca-GrQc
    python ccc.py data/ca-GrQc.txt.gz --p 0.05 --out results/
    python plot_pilot.py results/ca-GrQc_ccco_0.05.csv figures/fig_pilot_grqc

`ccc.py` uses the largest connected component and averages CCCo(p) over 10 tie-breaking seeds. On `ca-GrQc` it takes about 80 s.

## Known issues

- For graphs with 3,000 or more vertices, Katz uses a fixed alpha = 0.01 instead of 0.5/lambda_1.
- NetworkX is slow for betweenness, closeness and load on large graphs.
