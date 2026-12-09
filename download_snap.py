"""Download SNAP edge lists into data/.

Usage:
    python download_snap.py ca-GrQc email-Enron
fetches https://snap.stanford.edu/data/<name>.txt.gz for each name.
"""
import argparse
import os
import urllib.request

BASE = "https://snap.stanford.edu/data/"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="+", help="SNAP dataset names, e.g. ca-GrQc")
    ap.add_argument("--out", default="data")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    for name in args.names:
        path = os.path.join(args.out, f"{name}.txt.gz")
        if os.path.exists(path):
            print(f"{path} exists, skipped")
            continue
        # Download to a temporary name so an interrupted download is not skipped next time.
        urllib.request.urlretrieve(f"{BASE}{name}.txt.gz", path + ".part")
        os.replace(path + ".part", path)
        print(f"downloaded {path}")


if __name__ == "__main__":
    main()
