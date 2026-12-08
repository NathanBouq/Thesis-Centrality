"""Centrality Comparison Curve (CCC) of Exarchakos, van der Hofstad, Nagy, Pandey (arXiv:2601.16236)
plus a pilot experiment: compute centralities on one SNAP edge list, build the CCCo(p)
similarity matrix, and cluster the measures hierarchically.

Usage:
    python ccc.py data/ca-GrQc.txt.gz --p 0.05 --out results/
Requirements: numpy, scipy, networkx, matplotlib
"""
import argparse
import gzip
import os

import numpy as np


def _order(primary, secondary, u):
    """Vertex order: highest primary first, ties by highest secondary, then by highest u."""
    return np.lexsort((-u, -secondary, -primary))


def ccc_curve(r, s, rng=None, u=None):
    """Full CCC. Returns c with c[k-1] = |Top_(R,S)(k) ∩ Top_(S,R)(k)| / n for k = 1..n.

    A vertex is in both top-k sets iff max(pos_RS, pos_SR) < k, so the whole curve
    is a cumulative count of that maximum: O(n log n).
    """
    r = np.asarray(r, dtype=float)
    s = np.asarray(s, dtype=float)
    n = r.size
    if u is None:
        u = (rng or np.random.default_rng()).random(n)
    pos_rs = np.empty(n, dtype=np.int64)
    pos_sr = np.empty(n, dtype=np.int64)
    pos_rs[_order(r, s, u)] = np.arange(n)
    pos_sr[_order(s, r, u)] = np.arange(n)
    first_k_in_both = np.maximum(pos_rs, pos_sr)  # vertex enters overlap at k = this + 1
    counts = np.bincount(first_k_in_both, minlength=n)
    return np.cumsum(counts) / n


def ccco(r, s, p, seeds=10, rng=None):
    """CCCo(p) = CCC(p)/p, averaged over tie-breaking seeds."""
    rng = rng or np.random.default_rng(0)
    n = len(r)
    k = max(1, int(np.ceil(p * n)))
    vals = [ccc_curve(r, s, rng=rng)[k - 1] * n / k for _ in range(seeds)]
    return float(np.mean(vals))


def normalized_similarity(ccco_p, p):
    """s_p = (CCCo(p) - p) / (1 - p): 1 = identical, ~0 = independent."""
    return (ccco_p - p) / (1 - p)


def read_snap(path):
    import networkx as nx

    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        g = nx.parse_edgelist((ln for ln in f if not ln.startswith("#")), nodetype=int, create_using=nx.Graph)
    g.remove_edges_from(nx.selfloop_edges(g))
    lcc = max(nx.connected_components(g), key=len)
    return nx.convert_node_labels_to_integers(g.subgraph(lcc).copy())


def centralities(g):
    import networkx as nx

    nodes = list(g.nodes())
    lam = max(abs(np.linalg.eigvalsh(nx.to_numpy_array(g)))) if g.number_of_nodes() < 3000 else None
    katz_alpha = 0.5 / lam if lam else 0.01
    measures = {
        "degree": dict(g.degree()),
        "coreness": nx.core_number(g),
        "pagerank": nx.pagerank(g, alpha=0.85),
        "pagerank_0.5": nx.pagerank(g, alpha=0.5),
        "katz": nx.katz_centrality_numpy(g, alpha=katz_alpha) if lam else nx.katz_centrality(g, alpha=katz_alpha, max_iter=5000),
        "eigenvector": nx.eigenvector_centrality_numpy(g),
        "closeness": nx.closeness_centrality(g),
        "harmonic": nx.harmonic_centrality(g),
        "betweenness": nx.betweenness_centrality(g),
        "load": nx.load_centrality(g),
    }
    return {name: np.array([vals[v] for v in nodes], dtype=float) for name, vals in measures.items()}


def similarity_matrix(cents, p, seeds=10):
    names = list(cents)
    m = len(names)
    mat = np.eye(m)
    for i in range(m):
        for j in range(i + 1, m):
            mat[i, j] = mat[j, i] = ccco(cents[names[i]], cents[names[j]], p, seeds=seeds)
    return names, mat


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("edgelist")
    ap.add_argument("--p", type=float, default=0.05)
    ap.add_argument("--seeds", type=int, default=10)
    ap.add_argument("--out", default="results")
    args = ap.parse_args()

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from scipy.cluster.hierarchy import dendrogram, linkage
    from scipy.spatial.distance import squareform

    os.makedirs(args.out, exist_ok=True)
    g = read_snap(args.edgelist)
    print(f"LCC: n={g.number_of_nodes()} m={g.number_of_edges()}")
    names, mat = similarity_matrix(centralities(g), args.p, args.seeds)
    tag = os.path.basename(args.edgelist).split(".")[0]
    np.savetxt(os.path.join(args.out, f"{tag}_ccco_{args.p}.csv"), mat, delimiter=",", header=",".join(names), fmt="%.4f")

    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    im = ax[0].imshow(mat, vmin=0, vmax=1, cmap="viridis")
    ax[0].set_xticks(range(len(names)), names, rotation=90)
    ax[0].set_yticks(range(len(names)), names)
    ax[0].set_title(f"{tag}: CCCo({args.p})")
    fig.colorbar(im, ax=ax[0])
    dist = squareform(1 - mat, checks=False)
    dendrogram(linkage(dist, method="average"), labels=names, ax=ax[1], leaf_rotation=90)
    ax[1].set_title("Average linkage on 1 - CCCo")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, f"{tag}_ccco_{args.p}.pdf"))
    for i, a in enumerate(names):
        print(a.ljust(14), " ".join(f"{x:.2f}" for x in mat[i]))


if __name__ == "__main__":
    main()
