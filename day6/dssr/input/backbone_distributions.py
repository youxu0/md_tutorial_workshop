#!/usr/bin/env python3
import argparse
import json
import math
import os
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Set

import matplotlib
# Use non-interactive backend for headless environments
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


TORSION_KEYS = ["alpha", "beta", "gamma", "delta", "epsilon", "zeta", "chi"]


def _format_hist_value(value: Any) -> str:
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return f"{float(value):.6f}"
    return str(value)


def _write_histogram_rows(path: Path, rows: Iterable[Sequence[Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        fh.write("# value fraction\n")
        for row in rows:
            fh.write(" ".join(_format_hist_value(val) for val in row) + "\n")


def _write_histogram(path: Path, centers: Sequence[float], fractions: Sequence[float]) -> None:
    _write_histogram_rows(path, zip(centers, fractions))


def _slugify(label: str) -> str:
    slug = "".join(ch.lower() if ch.isalnum() else "_" for ch in label)
    while "__" in slug:
        slug = slug.replace("__", "_")
    return slug.strip("_") or "hist"


def find_json_files(paths: List[str]) -> List[Path]:
    files: List[Path] = []
    for p in paths:
        path = Path(p)
        if path.is_dir():
            for root, _, filenames in os.walk(path):
                for fn in filenames:
                    if fn.endswith(".json"):
                        files.append(Path(root) / fn)
        elif path.is_file() and path.suffix == ".json":
            files.append(path)
    # de-duplicate and sort for stability
    uniq = sorted(set(files))
    return uniq


def _nt_identifier(nt: Dict[str, object]) -> str:
    nt_id = nt.get("nt_id")
    if isinstance(nt_id, str) and nt_id:
        return nt_id
    chain = nt.get("chain_name") or ""
    name = nt.get("nt_name") or ""
    res = nt.get("nt_resnum")
    res_s = ""
    if res is not None:
        try:
            res_s = str(int(res))
        except Exception:
            res_s = str(res)
    fallback = f"{chain}.{name}{res_s}".strip('.')
    return fallback or "UNKNOWN"


def _excluded_nt(nt: Dict[str, object], exclude_nts: Set[str]) -> bool:
    if not exclude_nts:
        return False
    candidates: Set[str] = set()
    ntid = nt.get("nt_id")
    if isinstance(ntid, str) and ntid:
        candidates.add(ntid)
    chain = str(nt.get("chain_name") or "")
    res = nt.get("nt_resnum")
    res_s = ""
    if res is not None:
        try:
            res_s = str(int(res))
        except Exception:
            res_s = str(res)
    if chain and res_s:
        candidates.add(f"{chain}.{res_s}")
        candidates.add(f"{chain}:{res_s}")
    idx = nt.get("index")
    idx_s = ""
    if idx is not None:
        try:
            idx_s = str(int(idx))
        except Exception:
            idx_s = str(idx)
    if idx_s:
        candidates.add(idx_s)
        candidates.add(f"#{idx_s}")
    identifier = _nt_identifier(nt)
    if identifier:
        candidates.add(identifier)
    return any(c in exclude_nts for c in candidates if c)


def _auto_excluded_nts(data: Any) -> Set[str]:
    auto: Set[str] = set()
    helices = data.get("helices") if isinstance(data, dict) else None
    if not isinstance(helices, list):
        return auto

    for helix in helices:
        if not isinstance(helix, dict):
            continue
        pairs = helix.get("pairs")
        if not isinstance(pairs, list) or not pairs:
            continue
        first = pairs[0] if len(pairs) >= 1 else None
        last = pairs[-1] if len(pairs) >= 2 else None
        edge_pairs = []
        if isinstance(first, dict):
            edge_pairs.append(first)
        if isinstance(last, dict) and last is not first:
            edge_pairs.append(last)
        for pair in edge_pairs:
            for key in ("nt1", "nt2"):
                nt_id = pair.get(key)
                if isinstance(nt_id, str) and nt_id:
                    auto.add(nt_id)
    return auto


def extract_torsions_from_file(fp: Path, exclude_nts: Set[str]) -> Tuple[Dict[str, List[float]], List[str]]:
    torsions: Dict[str, List[float]] = {k: [] for k in TORSION_KEYS}
    bb_types: List[str] = []
    try:
        with open(fp, "r") as f:
            data = json.load(f)
    except Exception as e:
        print(f"[warn] Failed to read {fp}: {e}")
        return torsions, bb_types

    combined_exclude: Set[str] = set(exclude_nts)
    combined_exclude.update(_auto_excluded_nts(data))

    nts = data.get("nts")
    if not isinstance(nts, list):
        # Some files may store residues under a different key; try a shallow search.
        # Fallback: scan all dict values to find lists of dicts with torsion keys.
        candidates: List[List[dict]] = []
        def collect_lists(obj):
            if isinstance(obj, list) and obj and isinstance(obj[0], dict):
                candidates.append(obj)
            elif isinstance(obj, dict):
                for v in obj.values():
                    collect_lists(v)
        collect_lists(data)
        for lst in candidates:
            if any(any(k in d for k in TORSION_KEYS + ["bb_type"]) for d in lst):
                nts = lst
                break

    if not isinstance(nts, list):
        return torsions, bb_types

    for nt in nts:
        if not isinstance(nt, dict):
            continue
        if _excluded_nt(nt, combined_exclude):
            continue
        # collect torsions
        for k in TORSION_KEYS:
            v = nt.get(k)
            if isinstance(v, (int, float)) and not (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
                torsions[k].append(float(v))
        # collect bb_type
        bbt = nt.get("bb_type")
        if isinstance(bbt, str) and bbt:
            bb_types.append(bbt)

    return torsions, bb_types


def aggregate(paths: List[str], exclude_nts: Set[str]) -> Tuple[Dict[str, List[float]], Dict[str, int]]:
    files = find_json_files(paths)
    agg_torsions: Dict[str, List[float]] = {k: [] for k in TORSION_KEYS}
    bb_counts: Dict[str, int] = {"BI": 0, "BII": 0}

    for fp in files:
        t, bbs = extract_torsions_from_file(fp, exclude_nts)
        for k in TORSION_KEYS:
            if t[k]:
                agg_torsions[k].extend(t[k])
        for b in bbs:
            if b in bb_counts:
                bb_counts[b] += 1

    return agg_torsions, bb_counts


def _circular_histogram(data: List[float], bins: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    arr = ((np.asarray(data) + 180.0) % 360.0) - 180.0
    counts, edges = np.histogram(arr, bins=bins, range=(-180, 180), density=False)
    centers = (edges[:-1] + edges[1:]) / 2.0
    total = counts.sum()
    if total == 0:
        fractions = np.zeros_like(centers)
    else:
        fractions = counts / total
    if len(edges) > 1:
        bin_width = edges[1] - edges[0]
    else:
        bin_width = 1.0
    density = fractions / bin_width if bin_width else fractions
    return arr, centers, fractions, density


def circular_line(
    ax, data: List[float], title: str, bins: int = 180
) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    if not data:
        ax.set_title(f"{title} (n=0)")
        ax.set_xticks([])
        ax.set_yticks([])
        return None

    arr, centers, fractions, density = _circular_histogram(data, bins)
    ax.plot(centers, density, color="#4C78A8", linewidth=1.5)
    ax.set_xlim(-180, 180)
    ax.set_title(f"{title} (n={len(arr)})")
    ax.set_xlabel("degrees")
    ax.set_ylabel("density")
    ax.set_xticks([-180, -120, -60, 0, 60, 120, 180])

    return centers, fractions


def plot_distributions(
    agg: Dict[str, List[float]],
    bb_counts: Dict[str, int],
    out_pdf: Path,
    bins: int = 36,
    hist_dir: Optional[Path] = None,
):
    fig, axes = plt.subplots(4, 2, figsize=(10, 12))
    axes = axes.flatten()

    hist_payload: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}

    # 7 torsion line distributions
    for i, k in enumerate(TORSION_KEYS):
        result = circular_line(axes[i], agg[k], k, bins=bins)
        if result is not None:
            hist_payload[k] = result

    # 8th: BI/BII percentage bar
    total_b = sum(bb_counts.values())
    ax = axes[7]
    labels = ["BI", "BII"]
    vals = [bb_counts.get("BI", 0), bb_counts.get("BII", 0)]
    if total_b > 0:
        fractions = [v / total_b for v in vals]
        perc = [f * 100.0 for f in fractions]
    else:
        fractions = [0.0, 0.0]
        perc = [0.0, 0.0]
    bars = ax.bar(labels, perc, color=["#59A14F", "#E15759"], edgecolor="white")
    ax.set_ylim(0, 100)
    ax.set_ylabel("percentage (%)")
    ax.set_title(f"bb_type (n={total_b})")
    for rect, p in zip(bars, perc):
        ax.text(rect.get_x() + rect.get_width()/2, rect.get_height() + 1, f"{p:.1f}%", ha='center', va='bottom', fontsize=9)

    fig.tight_layout()
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_pdf)
    plt.close(fig)

    if hist_dir is not None:
        hist_dir.mkdir(parents=True, exist_ok=True)
        base_name = out_pdf.stem or "backbone_distributions"
        for label, (centers, fracs) in hist_payload.items():
            path = hist_dir / f"{base_name}_{_slugify(label)}.his"
            _write_histogram(path, centers, fracs)
        cat_rows = list(zip(labels, fractions))
        _write_histogram_rows(hist_dir / f"{base_name}_bb_type.his", cat_rows)


def main():
    parser = argparse.ArgumentParser(description="Aggregate backbone torsion distributions and bb_type from DSSR JSON files and plot into a single PDF.")
    # New style args
    parser.add_argument("--root", action="append", help="Root directory or JSON file to scan (can be repeated)")
    parser.add_argument("--output", "--out", dest="out", default="backbone_distributions.pdf", help="Output PDF path")
    parser.add_argument(
        "--hist-dir",
        dest="hist_dir",
        default=None,
        help="Directory to write histogram data files (.his). Defaults to the directory containing --output.",
    )
    # Backward-compatible positional inputs
    parser.add_argument("inputs", nargs="*", help="Input JSON files or directories to scan recursively")
    parser.add_argument("--bins", type=int, default=36, help="Number of bins for histograms (default: 36 ~ 10°)")
    parser.add_argument(
        "--exclude-nt",
        nargs="*",
        default=[],
        help=(
            "Identifiers of nucleotides to exclude (supports nt_id, chain.resnum, chain:resnum,"
            " DSSR index, or #index)."
        ),
    )
    args = parser.parse_args()

    # Resolve input paths from --root and/or positional inputs
    input_paths: List[str] = []
    if args.root:
        input_paths.extend(args.root)
    if args.inputs:
        input_paths.extend(args.inputs)
    if not input_paths:
        parser.error("No inputs provided. Use --root <path> (can repeat) or provide positional paths.")

    exclude_nts: Set[str] = set()
    for item in args.exclude_nt:
        for token in str(item).split(','):
            tok = token.strip()
            if tok:
                exclude_nts.add(tok)

    agg_torsions, bb_counts = aggregate(input_paths, exclude_nts)
    total_res = sum(len(agg_torsions[k]) for k in TORSION_KEYS)
    print(f"Collected angles: " + ", ".join(f"{k}={len(agg_torsions[k])}" for k in TORSION_KEYS))
    print(f"bb_type counts: BI={bb_counts['BI']}, BII={bb_counts['BII']}")
    print(f"Total angles collected (sum over keys): {total_res}")

    out_pdf = Path(args.out)
    if args.hist_dir:
        hist_dir = Path(args.hist_dir)
    else:
        hist_dir = out_pdf.parent

    plot_distributions(agg_torsions, bb_counts, out_pdf, bins=args.bins, hist_dir=hist_dir)
    print(f"Saved figure to {out_pdf}")
    print(f"Saved histogram data to {hist_dir}")


if __name__ == "__main__":
    main()
