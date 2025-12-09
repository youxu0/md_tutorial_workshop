#!/usr/bin/env python3
import os
import sys
import argparse
import mdtraj as md


def parse_args():
    p = argparse.ArgumentParser(
        description="Export each frame in a trajectory to individual PDB files (streaming, low memory)."
    )
    p.add_argument("topology", help="Topology file, e.g. .pdb/.psf (required)")
    p.add_argument("trajectory", help="Trajectory file, e.g. .dcd/.xtc/.trr/.nc")
    p.add_argument("--out-dir", "-o", default="pdb_frames", help="Output directory (default: pdb_frames)")
    p.add_argument(
        "--prefix",
        default=None,
        help="Filename prefix (default: topology basename + '_')",
    )
    p.add_argument("--digits", type=int, default=5, help="Zero-padding digits (default: 5)")
    p.add_argument("--chunk", type=int, default=100, help="Frames to load per chunk (default: 100)")
    p.add_argument("--stride", type=int, default=1, help="Stride for reading frames (default: 1)")
    p.add_argument(
        "--offset", type=int, default=0, help="Starting index for output filenames (default: 0)"
    )
    p.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Maximum number of frames to export (default: all)",
    )
    p.add_argument("--quiet", action="store_true", help="Reduce progress output")
    return p.parse_args()


def main():
    args = parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    prefix = args.prefix
    if prefix is None:
        traj_base = os.path.splitext(os.path.basename(args.trajectory))[0]
        prefix = f"{traj_base}_"

    idx = args.offset
    written = 0
    try:
        for chunk in md.iterload(
            args.trajectory, top=args.topology, chunk=args.chunk, stride=args.stride
        ):
            for i in range(chunk.n_frames):
                if args.limit is not None and written >= args.limit:
                    if not args.quiet:
                        print(f"Reached limit {args.limit} frames, stopping.", file=sys.stderr)
                    return 0
                out_path = os.path.join(
                    args.out_dir, f"{prefix}{idx:0{args.digits}d}.pdb"
                )
                chunk[i].save(out_path)
                idx += 1
                written += 1
                if not args.quiet and written % 1000 == 0:
                    print(f"Wrote {written} frames...", file=sys.stderr)
        if not args.quiet:
            print(f"Done. Wrote {written} frames to '{args.out_dir}'.", file=sys.stderr)
        return 0
    except Exception as e:
        print(f"Error: {e}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
