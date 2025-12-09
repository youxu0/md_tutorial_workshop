#!/usr/bin/env python3
import argparse
import json
import math
import os
from pathlib import Path
from typing import Iterator, List, Sequence, Tuple, Any, Optional, Set

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _write_histogram(path: Path, centers: Sequence[float], fractions: Sequence[float]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        fh.write("# value fraction\n")
        for value, frac in zip(centers, fractions):
            fh.write(f"{value:.6f} {frac:.6f}\n")


def find_json_files(paths: Sequence[str]) -> List[Path]:
    files: List[Path] = []
    for entry in paths:
        path = Path(entry)
        if path.is_dir():
            for root, _, filenames in os.walk(path):
                for fn in filenames:
                    if fn.endswith(".json"):
                        files.append(Path(root) / fn)
        elif path.is_file() and path.suffix == ".json":
            files.append(path)
    return sorted(set(files))


def load_json_objects(fp: Path) -> Iterator[Any]:
    try:
        text = fp.read_text(encoding="utf-8")
    except Exception as exc:
        print(f"[warn] Failed to read {fp}: {exc}")
        return iter(())

    stripped = text.strip()
    if not stripped:
        return iter(())

    try:
        obj = json.loads(stripped)
    except json.JSONDecodeError:
        obj = None
    else:
        return iter((obj,))

    lines = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        try:
            lines.append(json.loads(line))
        except json.JSONDecodeError:
            continue
    return iter(lines)


def _as_float(value: Any) -> Optional[float]:
    if isinstance(value, (int, float)):
        f = float(value)
    elif isinstance(value, str):
        try:
            f = float(value)
        except ValueError:
            return None
    else:
        return None
    if math.isnan(f) or math.isinf(f):
        return None
    return f


def _nt_identifier(nt: dict) -> str:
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


def _excluded_nt(nt: dict, exclude_nts: Set[str]) -> bool:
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
    if not isinstance(data, dict):
        return auto

    helices = data.get("helices")
    if not isinstance(helices, list):
        return auto

    for helix in helices:
        if not isinstance(helix, dict):
            continue
        pairs = helix.get("pairs")
        if not isinstance(pairs, list) or not pairs:
            continue
        edge_pairs = []
        first = pairs[0] if len(pairs) >= 1 else None
        last = pairs[-1] if len(pairs) >= 2 else None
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


def _collect_from_nts(data: dict, exclude_nts: Set[str]) -> List[float]:
    values: List[float] = []
    nts = data.get("nts")
    if not isinstance(nts, list):
        return values
    for nt in nts:
        if not isinstance(nt, dict):
            continue
        if _excluded_nt(nt, exclude_nts):
            continue
        val = _as_float(nt.get("phase_angle"))
        if val is not None:
            values.append(val)
    return values


def _collect_phase_angle_any(obj: Any) -> Iterator[float]:
    if isinstance(obj, dict):
        for key, value in obj.items():
            if key == "phase_angle":
                val = _as_float(value)
                if val is not None:
                    yield val
            else:
                yield from _collect_phase_angle_any(value)
    elif isinstance(obj, list):
        for item in obj:
            yield from _collect_phase_angle_any(item)


def extract_phase_angles(data: Any, exclude_nts: Set[str]) -> List[float]:
    if not isinstance(data, dict):
        return []
    combined_exclude = set(exclude_nts)
    combined_exclude.update(_auto_excluded_nts(data))

    values = _collect_from_nts(data, combined_exclude)
    if values:
        return values
    return list(_collect_phase_angle_any(data))


def aggregate_phase_angles(paths: Sequence[str], exclude_nts: Set[str]) -> Tuple[List[float], int]:
    files = find_json_files(paths)
    angles: List[float] = []
    for fp in files:
        for obj in load_json_objects(fp):
            angles.extend(extract_phase_angles(obj, exclude_nts))
    return angles, len(files)


def plot_phase_angle_distribution(
    angles: Sequence[float], out_path: Path, title: str, bins: int, hist_path: Optional[Path] = None
) -> bool:
    if not angles:
        print("[warn] No phase_angle values collected; skip plotting.")
        return False

    arr = np.asarray(angles, dtype=float)
    arr = np.mod(arr, 360.0)
    counts, edges = np.histogram(arr, bins=bins, range=(0.0, 360.0), density=False)
    total = counts.sum()
    if total == 0:
        print("[warn] Histogram counts sum to zero; skip plotting.")
        return False
    fractions = counts / total
    centers = (edges[:-1] + edges[1:]) / 2.0

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(centers, fractions, color="#4C78A8", linewidth=1.5)
    ax.set_xlim(0, 360)
    ax.set_xlabel("phase_angle (degrees)")
    ax.set_ylabel("fraction per bin")
    ax.set_title(title)
    ax.set_xticks(np.arange(0, 361, 60))
    ax.grid(True, axis="y", linestyle="--", alpha=0.3)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)

    if hist_path is not None:
        _write_histogram(hist_path, centers, fractions)

    return True


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Aggregate phase_angle values from DSSR JSON files and plot their distribution as a line chart."
    )
    parser.add_argument("--root", action="append", dest="roots", default=[], help="Directory or JSON file to scan (can repeat)")
    parser.add_argument("inputs", nargs="*", help="Additional JSON files or directories to scan")
    parser.add_argument("--output", "--out", dest="output", default="figure/phase_angle_distribution.pdf", help="Output figure path")
    parser.add_argument(
        "--hist-output",
        dest="hist_output",
        default=None,
        help="Histogram data output path (.his). Defaults to the --output path with a .his extension.",
    )
    parser.add_argument("--title", dest="title", default="phase_angle distribution", help="Plot title")
    parser.add_argument("--bins", type=int, default=72, help="Number of bins for the circular histogram (default: 72 ~5°)")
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

    input_paths: List[str] = []
    if args.roots:
        input_paths.extend(args.roots)
    if args.inputs:
        input_paths.extend(args.inputs)
    if not input_paths:
        parser.error("No inputs provided. Use --root <path> or pass paths positionally.")

    exclude_nts: Set[str] = set()
    for item in args.exclude_nt:
        for token in str(item).split(','):
            tok = token.strip()
            if tok:
                exclude_nts.add(tok)

    angles, file_count = aggregate_phase_angles(input_paths, exclude_nts)
    print(f"Scanned JSON files: {file_count}")
    print(f"Collected phase_angle values: {len(angles)}")

    out_path = Path(args.output)
    if args.hist_output:
        hist_path = Path(args.hist_output)
    elif out_path.suffix:
        hist_path = out_path.with_suffix(".his")
    else:
        hist_path = out_path.parent / f"{out_path.name}.his"

    if plot_phase_angle_distribution(angles, out_path, title=args.title, bins=args.bins, hist_path=hist_path):
        print(f"Saved distribution plot to {out_path}")
        if hist_path:
            print(f"Saved histogram data to {hist_path}")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
