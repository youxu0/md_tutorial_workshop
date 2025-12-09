#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import argparse
import json
import math
import os
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Set

import matplotlib
# non-interactive backend
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# Canonical labels for parameters
BP1_LABELS = [
    "shear",
    "stretch",
    "stagger",
    "buckle",
    "propeller",
    "opening",
]

STEP_LABELS = [
    "shift",
    "slide",
    "rise",
    "tilt",
    "roll",
    "twist",
]

HELI_LABELS = [
    "x-displacement",
    "y-displacement",
    "helical rise",
    "inclination",
    "tip",
    "helical twist",
]

GROOVE_LABELS = [
    "refined minor groove width",
    "refined major groove width",
]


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


def _is_finite_number(x: Any) -> bool:
    return isinstance(x, (int, float)) and not (isinstance(x, float) and (math.isnan(x) or math.isinf(x)))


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
    return sorted(set(files))


def _auto_skip_pair_ids(data: Any, skip_end_pairs: int) -> Set[int]:
    """Return the ids of base pairs to skip from helix ends."""
    skip: Set[int] = set()
    if not isinstance(data, dict) or skip_end_pairs <= 0:
        return skip

    helices = data.get("helices")
    if not isinstance(helices, list):
        return skip

    for helix in helices:
        if not isinstance(helix, dict):
            continue
        pairs = helix.get("pairs")
        if not isinstance(pairs, list) or not pairs:
            continue
        limit = min(skip_end_pairs, len(pairs))
        for idx in range(limit):
            pair = pairs[idx]
            if isinstance(pair, dict):
                skip.add(id(pair))
        for idx in range(limit):
            pair = pairs[-(idx + 1)]
            if isinstance(pair, dict):
                skip.add(id(pair))
    return skip


def _collect_from_obj(obj: Any,
                      bp1: List[List[float]],
                      step: List[List[float]],
                      heli: List[List[float]],
                      grooves: List[List[float]],
                      *,
                      inside_helices: bool = False,
                      skip_pair_ids: Set[int]
                      ) -> None:
    """Recursively collect values from JSON-like object within ``helices`` section."""
    if isinstance(obj, dict):
        if inside_helices and id(obj) in skip_pair_ids:
            return
        for k, v in obj.items():
            lk = k.lower() if isinstance(k, str) else k
            new_inside = inside_helices or (lk == "helices")
            if inside_helices and lk == "bp1_params" and isinstance(v, list) and len(v) >= 6:
                for i in range(6):
                    x = v[i]
                    if _is_finite_number(x):
                        bp1[i].append(float(x))
            elif inside_helices and lk == "step_params" and isinstance(v, list) and len(v) >= 6:
                for i in range(6):
                    x = v[i]
                    if _is_finite_number(x):
                        step[i].append(float(x))
            elif inside_helices and lk == "heli_params" and isinstance(v, list) and len(v) >= 6:
                for i in range(6):
                    x = v[i]
                    if _is_finite_number(x):
                        heli[i].append(float(x))
            elif inside_helices and lk == "groove_widths" and isinstance(v, list) and len(v) >= 4:
                # Take 2nd and 4th elements (1-based) → indices 1 and 3
                for j, idx in enumerate((1, 3)):
                    x = v[idx]
                    if _is_finite_number(x):
                        grooves[j].append(float(x))
            # Recurse into nested structures
            _collect_from_obj(v, bp1, step, heli, grooves, inside_helices=new_inside, skip_pair_ids=skip_pair_ids)
    elif isinstance(obj, list):
        for it in obj:
            _collect_from_obj(it, bp1, step, heli, grooves, inside_helices=inside_helices, skip_pair_ids=skip_pair_ids)
    # Ignore scalars


def extract_from_file(fp: Path, skip_end_pairs: int) -> Tuple[List[List[float]], List[List[float]], List[List[float]], List[List[float]]]:
    bp1 = [[] for _ in range(6)]
    step = [[] for _ in range(6)]
    heli = [[] for _ in range(6)]
    grooves = [[] for _ in range(2)]  # refined minor, refined major
    try:
        with open(fp, "r", encoding="utf-8") as f:
            data = json.load(f)
    except Exception:
        return bp1, step, heli, grooves
    skip_pair_ids = _auto_skip_pair_ids(data, skip_end_pairs)
    _collect_from_obj(data, bp1, step, heli, grooves, skip_pair_ids=skip_pair_ids)
    return bp1, step, heli, grooves


def aggregate(paths: List[str], skip_end_pairs: int) -> Tuple[Dict[str, List[float]], Dict[str, List[float]], Dict[str, List[float]], Dict[str, List[float]]]:
    files = find_json_files(paths)
    agg_bp1: Dict[str, List[float]] = {lab: [] for lab in BP1_LABELS}
    agg_step: Dict[str, List[float]] = {lab: [] for lab in STEP_LABELS}
    agg_heli: Dict[str, List[float]] = {lab: [] for lab in HELI_LABELS}
    agg_groove: Dict[str, List[float]] = {lab: [] for lab in GROOVE_LABELS}

    for fp in files:
        b, s, h, g = extract_from_file(fp, skip_end_pairs)
        for i, lab in enumerate(BP1_LABELS):
            if b[i]:
                agg_bp1[lab].extend(b[i])
        for i, lab in enumerate(STEP_LABELS):
            if s[i]:
                agg_step[lab].extend(s[i])
        for i, lab in enumerate(HELI_LABELS):
            if h[i]:
                agg_heli[lab].extend(h[i])
        for i, lab in enumerate(GROOVE_LABELS):
            if g[i]:
                agg_groove[lab].extend(g[i])

    return agg_bp1, agg_step, agg_heli, agg_groove


def _line_density(
    ax,
    data: List[float],
    title: str,
    xlabel: str,
    bins: int = 50,
) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    if not data:
        ax.set_title(f"{title} (n=0)")
        ax.set_xticks([])
        ax.set_yticks([])
        return None

    arr = np.asarray(data, dtype=float)
    counts, edges = np.histogram(arr, bins=bins, density=False)
    total = counts.sum()
    if total == 0:
        ax.set_title(f"{title} (n=0)")
        ax.set_xticks([])
        ax.set_yticks([])
        return None

    centers = 0.5 * (edges[:-1] + edges[1:])
    fractions = counts / total
    if len(edges) > 1:
        bin_width = edges[1] - edges[0]
    else:
        bin_width = 1.0
    density = fractions / bin_width if bin_width else fractions

    ax.plot(centers, density, color="#4C78A8", linewidth=1.8)
    ax.set_title(f"{title} (n={len(arr)})")
    ax.set_ylabel("density")
    if xlabel:
        ax.set_xlabel(xlabel)

    return centers, fractions


def _plot_grid(
    agg: Dict[str, List[float]],
    labels: List[str],
    out_pdf: Path,
    units: Dict[str, str],
    bins: int = 50,
    ncols: int = 3,
    hist_dir: Optional[Path] = None,
):
    n = len(labels)
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3 * nrows))
    # Flatten axes to a list
    if isinstance(axes, np.ndarray):
        axes_list = axes.flatten().tolist()
    else:
        axes_list = [axes]
    hist_payload: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    for i, lab in enumerate(labels):
        unit = units.get(lab, "")
        result = _line_density(axes_list[i], agg.get(lab, []), lab, unit, bins=bins)
        if result is not None:
            hist_payload[lab] = result
    # Hide any unused subplots
    for j in range(n, len(axes_list)):
        axes_list[j].axis('off')
    fig.tight_layout()
    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_pdf)
    plt.close(fig)

    if hist_dir is not None and hist_payload:
        hist_dir.mkdir(parents=True, exist_ok=True)
        base_name = out_pdf.stem or "hist"
        for label, (centers, fractions) in hist_payload.items():
            path = hist_dir / f"{base_name}_{_slugify(label)}.his"
            _write_histogram(path, centers, fractions)


def main():
    parser = argparse.ArgumentParser(description="Aggregate basepair geometry and groove width distributions from DSSR JSON files and generate PDFs.")
    parser.add_argument("--root", action="append", help="Root directory or JSON file to scan (can be repeated)")
    parser.add_argument("inputs", nargs="*", help="Input JSON files or directories to scan recursively")
    parser.add_argument("--output", default="figure", help="Output directory for generated PDFs")
    parser.add_argument(
        "--hist-dir",
        dest="hist_dir",
        default=None,
        help="Directory to write histogram data files (.his). Defaults to --output.",
    )
    parser.add_argument("--bins", type=int, default=50, help="Number of bins for histograms (default: 50)")
    parser.add_argument(
        "--skip-end-pairs",
        type=int,
        choices=(0, 1, 2),
        default=1,
        help=(
            "How many base pairs to exclude from each helix end when aggregating "
            "geometry statistics (default: 1)."
        ),
    )
    args = parser.parse_args()

    input_paths: List[str] = []
    if args.root:
        input_paths.extend(args.root)
    if args.inputs:
        input_paths.extend(args.inputs)
    if not input_paths:
        parser.error("No inputs provided. Use --root <path> (can repeat) or provide positional paths.")

    agg_bp1, agg_step, agg_heli, agg_groove = aggregate(input_paths, args.skip_end_pairs)

    # Print quick stats
    print("Collected counts:")
    print("bp1_params: " + ", ".join(f"{k}={len(v)}" for k, v in agg_bp1.items()))
    print("step_params: " + ", ".join(f"{k}={len(v)}" for k, v in agg_step.items()))
    print("heli_params: " + ", ".join(f"{k}={len(v)}" for k, v in agg_heli.items()))
    print("groove_widths(refined): " + ", ".join(f"{k}={len(v)}" for k, v in agg_groove.items()))

    output = Path(args.output)
    if args.hist_dir:
        hist_dir = Path(args.hist_dir)
    else:
        hist_dir = output
    # Units: Å for distances, ° for angles
    BP1_UNITS = {
        "shear": "Distance (Å)",
        "stretch": "Distance (Å)",
        "stagger": "Distance (Å)",
        "buckle": "Angle (°)",
        "propeller": "Angle (°)",
        "opening": "Angle (°)",
    }
    STEP_UNITS = {
        "shift": "Distance (Å)",
        "slide": "Distance (Å)",
        "rise": "Distance (Å)",
        "tilt": "Angle (°)",
        "roll": "Angle (°)",
        "twist": "Angle (°)",
    }
    HELI_UNITS = {
        "x-displacement": "Distance (Å)",
        "y-displacement": "Distance (Å)",
        "helical rise": "Distance (Å)",
        "inclination": "Angle (°)",
        "tip": "Angle (°)",
        "helical twist": "Angle (°)",
    }
    GROOVE_UNITS = {
        "refined minor groove width": "Distance (Å)",
        "refined major groove width": "Distance (Å)",
    }

    _plot_grid(agg_bp1, BP1_LABELS, output / "bp1_params.pdf", BP1_UNITS, bins=args.bins, ncols=3, hist_dir=hist_dir)
    _plot_grid(agg_step, STEP_LABELS, output / "step_params.pdf", STEP_UNITS, bins=args.bins, ncols=3, hist_dir=hist_dir)
    _plot_grid(agg_heli, HELI_LABELS, output / "heli_params.pdf", HELI_UNITS, bins=args.bins, ncols=3, hist_dir=hist_dir)
    _plot_grid(agg_groove, GROOVE_LABELS, output / "groove_widths.pdf", GROOVE_UNITS, bins=args.bins, ncols=2, hist_dir=hist_dir)

    print(f"Saved PDFs to {output}")
    print(f"Saved histogram data to {hist_dir}")


if __name__ == "__main__":
    main()
