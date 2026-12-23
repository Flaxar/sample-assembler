#!/usr/bin/env python3
"""Unified CLI and library tools for working with .xyz / .extxyz trajectories.

Combines:
- ``trim``:  Trim the X bounding box of an .extxyz file to the tightest atomic bounds.
- ``split``: Export all or a selected range of frames into individual ``<name>_XXX.xyz`` files.
- ``count``: Quickly count total frames in an .xyz / .extxyz file (streaming, low RAM).

Examples:
    python xyz_tools.py trim
    python xyz_tools.py trim Examples/pFET_TEM_animation.extxyz -o out.extxyz --padding 0.5
    python xyz_tools.py split -in Examples/pFET_TEM_animation.extxyz -out frames_dir
    python xyz_tools.py split -in Examples/pFET_TEM_animation.extxyz -out frames_dir -range 0 4
    python xyz_tools.py count Examples/pFET_TEM_animation.extxyz

Legacy ``xyzParser.py`` flag invocations also work directly:
    python xyz_tools.py -num Examples/pFET_TEM_animation.extxyz
    python xyz_tools.py -in Examples/pFET_TEM_animation.extxyz -out frames_dir -range 0 4
"""

from __future__ import annotations

import argparse
import re
import sys
import time
from pathlib import Path
from typing import Iterator

DEFAULT_TRIM_INPUT = Path("Examples") / "pFET_TEM_animation.extxyz"
LATTICE_RE = re.compile(r'Lattice="([^"]+)"')
ORIGIN_RE = re.compile(r'Origin="([^"]+)"')
PROPERTIES_RE = re.compile(r"Properties=([^\s]+)")

IO_BUFFER_BYTES = 8 * 1024 * 1024  # 8 MB buffered I/O
WRITE_BATCH_LINES = 50_000


# ---------------------------------------------------------------------------
# Frame iteration, counting & splitting (ported & optimized from xyzParser.py)
# ---------------------------------------------------------------------------


def iter_xyz_frames(filepath: Path) -> Iterator[tuple[int, str, str, list[str]]]:
    """Stream frames from an .xyz / .extxyz file as (frame_idx, header, comment, atom_lines)."""
    with filepath.open("r", encoding="utf-8", buffering=IO_BUFFER_BYTES) as f:
        frame_idx = 0
        while True:
            header = f.readline()
            if not header:
                break

            stripped = header.strip()
            if not stripped:
                continue

            try:
                n_atoms = int(stripped)
            except ValueError as e:
                raise ValueError(
                    f"Format error at frame {frame_idx}: expected atom count, got {header!r}"
                ) from e

            comment = f.readline()
            if not comment:
                raise ValueError(f"Incomplete frame {frame_idx}: missing comment line.")

            atom_lines = [f.readline() for _ in range(n_atoms)]
            if any(line == "" for line in atom_lines):
                raise ValueError(f"Incomplete frame {frame_idx}: EOF inside atom block.")

            yield frame_idx, header, comment, atom_lines
            frame_idx += 1


def count_frames(filepath: Path, verbose: bool = False) -> int:
    """Fast streaming frame counter without loading coordinates into memory."""
    count = 0
    with filepath.open("r", encoding="utf-8", buffering=IO_BUFFER_BYTES) as f:
        while True:
            header = f.readline()
            if not header:
                break
            stripped = header.strip()
            if not stripped:
                continue
            try:
                n_atoms = int(stripped)
            except ValueError as e:
                raise ValueError(
                    f"Format error at frame {count}: expected atom count, got {header!r}"
                ) from e

            comment = f.readline()
            if not comment:
                raise ValueError(f"Incomplete frame {count}: missing comment line.")

            for _ in range(n_atoms):
                if not f.readline():
                    raise ValueError(f"Incomplete frame {count}: unexpected EOF.")

            if verbose:
                print(f"  Frame {count:3d}: atoms={n_atoms:,}")
            count += 1
    return count


def export_frames(
    input_path: Path,
    output_dir: Path,
    frame_range: tuple[int, int] | list[int] | None = None,
    extension: str = ".xyz",
) -> int:
    """Export selected (or all) frames into output_dir as ``<ORIG_NAME>_XXX<ext>``.

    Streams frames directly to disk in chunks so large (~1M+ atom) frames use
    minimal memory and skipped frames are never buffered.
    """
    start_idx, end_idx = (0, None) if frame_range is None else (frame_range[0], frame_range[1])

    if start_idx < 0:
        raise ValueError("Start index in -range must not be negative.")
    if end_idx is not None and end_idx < start_idx:
        raise ValueError(f"Invalid -range {start_idx} {end_idx} (end < start).")

    ext = extension if extension.startswith(".") else f".{extension}"

    if not output_dir.exists():
        output_dir.mkdir(parents=True, exist_ok=True)
        print(f"Created directory: {output_dir.resolve()}")
    elif not output_dir.is_dir():
        raise NotADirectoryError(f"Path '{output_dir}' already exists and is not a directory.")

    orig_name = input_path.stem
    exported = 0

    with input_path.open("r", encoding="utf-8", buffering=IO_BUFFER_BYTES) as fin:
        frame_idx = 0
        while True:
            header = fin.readline()
            if not header:
                break
            stripped = header.strip()
            if not stripped:
                continue

            try:
                n_atoms = int(stripped)
            except ValueError as e:
                raise ValueError(
                    f"Format error at frame {frame_idx}: expected atom count, got {header!r}"
                ) from e

            comment = fin.readline()
            if not comment:
                raise ValueError(f"Incomplete frame {frame_idx}: missing comment line.")

            if end_idx is not None and frame_idx > end_idx:
                break

            if frame_idx < start_idx:
                for _ in range(n_atoms):
                    if not fin.readline():
                        raise ValueError(f"Incomplete frame {frame_idx}: EOF inside atom block.")
                frame_idx += 1
                continue

            out_file = output_dir / f"{orig_name}_{frame_idx:03d}{ext}"
            with out_file.open(
                "w", encoding="utf-8", newline="\n", buffering=IO_BUFFER_BYTES
            ) as fout:
                fout.write(header)
                fout.write(comment)
                buf: list[str] = []
                for _ in range(n_atoms):
                    line = fin.readline()
                    if not line:
                        raise ValueError(f"Incomplete frame {frame_idx}: EOF inside atom block.")
                    buf.append(line)
                    if len(buf) >= WRITE_BATCH_LINES:
                        fout.writelines(buf)
                        buf.clear()
                if buf:
                    fout.writelines(buf)

            exported += 1
            frame_idx += 1

    return exported


# ---------------------------------------------------------------------------
# X bounding box trimming for .extxyz trajectories
# ---------------------------------------------------------------------------


def parse_pos_x_column(header: str) -> int:
    """Return the 0-based column index of the X coordinate from the Properties field."""
    match = PROPERTIES_RE.search(header)
    if not match:
        return 1  # Standard XYZ: species x y z

    tokens = match.group(1).split(":")
    col = 0
    for i in range(0, len(tokens) - 2, 3):
        name = tokens[i]
        count = int(tokens[i + 2])
        if name == "pos":
            return col
        col += count
    return 1


def parse_lattice_lx(header: str) -> tuple[float, list[str]]:
    """Extract Lx and the 9 raw Lattice vector string components from a frame header."""
    match = LATTICE_RE.search(header)
    if not match:
        raise ValueError('Frame header does not contain a Lattice="..." attribute.')

    parts = match.group(1).split()
    if len(parts) != 9:
        raise ValueError(f"Expected 9 values in Lattice, got {len(parts)}: {match.group(1)!r}")

    vals = [float(p) for p in parts]
    if (
        abs(vals[1]) > 1e-9
        or abs(vals[2]) > 1e-9
        or abs(vals[3]) > 1e-9
        or abs(vals[6]) > 1e-9
    ):
        raise ValueError(
            "Non-orthogonal X lattice vector detected; simple X-axis trimming "
            f'requires an orthogonal X axis (got Lattice="{match.group(1)}").'
        )
    return vals[0], parts


def update_header(
    header: str,
    new_lx: float,
    x_origin: float | None = None,
    reset_origin_x: bool = False,
) -> str:
    """Return header with Lattice[0] set to new_lx and optional Origin update."""
    _, parts = parse_lattice_lx(header)
    lx_formatted = f"{new_lx:.12f}".rstrip("0").rstrip(".") if "." in f"{new_lx:.12f}" else str(new_lx)
    new_parts = [lx_formatted] + parts[1:]
    new_lattice = f'Lattice="{" ".join(new_parts)}"'
    updated = LATTICE_RE.sub(new_lattice, header, count=1)

    if x_origin is not None:
        origin_match = ORIGIN_RE.search(updated)
        if origin_match:
            orig_parts = origin_match.group(1).split()
            orig_parts[0] = f"{x_origin:.8f}"
            updated = ORIGIN_RE.sub(f'Origin="{" ".join(orig_parts)}"', updated, count=1)
        else:
            updated = updated.rstrip("\r\n") + f' Origin="{x_origin:.8f} 0.0 0.0"\n'
    elif reset_origin_x:
        origin_match = ORIGIN_RE.search(updated)
        if origin_match:
            orig_parts = origin_match.group(1).split()
            orig_parts[0] = "0.0"
            updated = ORIGIN_RE.sub(f'Origin="{" ".join(orig_parts)}"', updated, count=1)

    return updated


def scan_x_bounds(input_path: Path) -> tuple[list[tuple[int, float, float, float]], float, float]:
    """Pass 1: stream through all frames and find per-frame and global X bounds.

    Returns:
        frame_stats: list of (n_atoms, old_lx, frame_xmin, frame_xmax)
        global_xmin: minimum X across all atoms in all frames
        global_xmax: maximum X across all atoms in all frames
    """
    frame_stats: list[tuple[int, float, float, float]] = []
    global_xmin = float("inf")
    global_xmax = float("-inf")

    with input_path.open("r", encoding="utf-8", buffering=IO_BUFFER_BYTES) as fin:
        frame_idx = 0
        while True:
            count_line = fin.readline()
            if not count_line:
                break
            count_str = count_line.strip()
            if not count_str:
                continue

            n_atoms = int(count_str)
            header = fin.readline()
            if not header:
                raise ValueError(f"Unexpected EOF reading header for frame {frame_idx}.")

            old_lx, _ = parse_lattice_lx(header)
            pos_x_col = parse_pos_x_column(header)

            frame_xmin = float("inf")
            frame_xmax = float("-inf")

            if pos_x_col == 1:
                for _ in range(n_atoms):
                    line = fin.readline()
                    x = float(line.split(None, 2)[1])
                    if x < frame_xmin:
                        frame_xmin = x
                    if x > frame_xmax:
                        frame_xmax = x
            else:
                maxsplit = pos_x_col + 1
                for _ in range(n_atoms):
                    line = fin.readline()
                    x = float(line.split(None, maxsplit)[pos_x_col])
                    if x < frame_xmin:
                        frame_xmin = x
                    if x > frame_xmax:
                        frame_xmax = x

            frame_stats.append((n_atoms, old_lx, frame_xmin, frame_xmax))
            if frame_xmin < global_xmin:
                global_xmin = frame_xmin
            if frame_xmax > global_xmax:
                global_xmax = frame_xmax

            print(
                f"  [Scan] Frame {frame_idx:3d}: atoms={n_atoms:,}  "
                f"Lx={old_lx:.4f} A  X=[{frame_xmin:.6f}, {frame_xmax:.6f}]  "
                f"span={frame_xmax - frame_xmin:.6f} A"
            )
            frame_idx += 1

    if not frame_stats:
        raise ValueError(f"No frames found in {input_path}")

    return frame_stats, global_xmin, global_xmax


def rewrite_trimmed_extxyz(
    input_path: Path,
    output_path: Path,
    frame_stats: list[tuple[int, float, float, float]],
    global_xmin: float,
    global_xmax: float,
    padding: float = 0.0,
    per_frame: bool = False,
    keep_coords: bool = False,
) -> tuple[float, float]:
    """Pass 2: write trimmed .extxyz with updated Lattice (and shifted X unless keep_coords)."""
    out_xmin = float("inf")
    out_xmax = float("-inf")

    output_path.parent.mkdir(parents=True, exist_ok=True)

    with input_path.open("r", encoding="utf-8", buffering=IO_BUFFER_BYTES) as fin, output_path.open(
        "w", encoding="utf-8", newline="\n", buffering=IO_BUFFER_BYTES
    ) as fout:
        for frame_idx, (expected_n, _old_lx, f_xmin, f_xmax) in enumerate(frame_stats):
            count_line = fin.readline()
            while count_line and not count_line.strip():
                count_line = fin.readline()

            n_atoms = int(count_line.strip())
            if n_atoms != expected_n:
                raise RuntimeError(
                    f"Frame {frame_idx} atom count changed between passes ({expected_n} vs {n_atoms})."
                )

            header = fin.readline()
            pos_x_col = parse_pos_x_column(header)

            xmin = f_xmin if per_frame else global_xmin
            xmax = f_xmax if per_frame else global_xmax
            shift = xmin - padding
            new_lx = (xmax - xmin) + 2.0 * padding

            if keep_coords:
                new_header = update_header(header, new_lx=new_lx, x_origin=shift)
            else:
                new_header = update_header(header, new_lx=new_lx, reset_origin_x=True)

            fout.write(count_line)
            fout.write(new_header)

            if keep_coords:
                buf: list[str] = []
                for _ in range(n_atoms):
                    buf.append(fin.readline())
                    if len(buf) >= WRITE_BATCH_LINES:
                        fout.writelines(buf)
                        buf.clear()
                if buf:
                    fout.writelines(buf)
                out_xmin = min(out_xmin, f_xmin)
                out_xmax = max(out_xmax, f_xmax)
            elif pos_x_col == 1:
                buf = []
                for _ in range(n_atoms):
                    line = fin.readline()
                    species, x_str, rest = line.split(None, 2)
                    new_x = float(x_str) - shift
                    if abs(new_x) < 1e-12:
                        new_x = 0.0
                    if new_x < out_xmin:
                        out_xmin = new_x
                    if new_x > out_xmax:
                        out_xmax = new_x
                    buf.append(f"{species:<2s} {new_x:16.8f} {rest}")
                    if len(buf) >= WRITE_BATCH_LINES:
                        fout.writelines(buf)
                        buf.clear()
                if buf:
                    fout.writelines(buf)
            else:
                maxsplit = pos_x_col + 1
                buf = []
                for _ in range(n_atoms):
                    line = fin.readline()
                    parts = line.split(None, maxsplit)
                    new_x = float(parts[pos_x_col]) - shift
                    if abs(new_x) < 1e-12:
                        new_x = 0.0
                    if new_x < out_xmin:
                        out_xmin = new_x
                    if new_x > out_xmax:
                        out_xmax = new_x
                    parts[pos_x_col] = f"{new_x:16.8f}"
                    buf.append(" ".join(parts[:-1]) + " " + parts[-1])
                    if len(buf) >= WRITE_BATCH_LINES:
                        fout.writelines(buf)
                        buf.clear()
                if buf:
                    fout.writelines(buf)

            print(f"  [Write] Frame {frame_idx:3d}/{len(frame_stats) - 1} done (Lx -> {new_lx:.6f} A)")

    return out_xmin, out_xmax


def trim_x_bbox(
    input_path: Path,
    output_path: Path | None = None,
    padding: float = 0.0,
    per_frame: bool = False,
    keep_coords: bool = False,
) -> Path:
    """High-level helper to scan and trim an .extxyz file along the X axis."""
    if not input_path.is_file():
        raise FileNotFoundError(f"Input file not found: {input_path}")
    if padding < 0:
        raise ValueError("--padding must be >= 0.")

    resolved_out = output_path or input_path.with_name(f"{input_path.stem}_trimmed{input_path.suffix}")
    if resolved_out.resolve() == input_path.resolve():
        raise ValueError("Output path must differ from input path to avoid overwriting the source file.")

    t0 = time.perf_counter()
    print(f"Input:  {input_path}")
    print(f"Output: {resolved_out}")
    print("Pass 1/2: Scanning X coordinate bounds across all frames...")
    frame_stats, global_xmin, global_xmax = scan_x_bounds(input_path)

    old_lx = frame_stats[0][1]
    new_global_lx = (global_xmax - global_xmin) + 2.0 * padding
    left_trim = global_xmin - padding
    right_trim = old_lx - global_xmax - padding

    print("\nSummary of global X bounds:")
    print(f"  Frames:         {len(frame_stats)}")
    print(f"  Original Lx:    {old_lx:.6f} A")
    print(f"  Global X min:   {global_xmin:.6f} A (trimmed on left:  {left_trim:.6f} A)")
    print(f"  Global X max:   {global_xmax:.6f} A (trimmed on right: {right_trim:.6f} A)")
    print(f"  New Lx:         {new_global_lx:.6f} A (padding={padding:.4f} A per side)")
    print(
        f"  Mode:           {'per-frame' if per_frame else 'global shared BBox'}, "
        f"{'Origin header (coords unchanged)' if keep_coords else 'shift X to [padding, Lx-padding]'}"
    )

    t1 = time.perf_counter()
    print("\nPass 2/2: Writing trimmed .extxyz...")
    out_xmin, out_xmax = rewrite_trimmed_extxyz(
        input_path=input_path,
        output_path=resolved_out,
        frame_stats=frame_stats,
        global_xmin=global_xmin,
        global_xmax=global_xmax,
        padding=padding,
        per_frame=per_frame,
        keep_coords=keep_coords,
    )

    t2 = time.perf_counter()
    print("\nDone!")
    print(f"  Output X range: [{out_xmin:.6f}, {out_xmax:.6f}] A")
    print(f"  Timing:         scan={t1 - t0:.2f}s, write={t2 - t1:.2f}s, total={t2 - t0:.2f}s")
    return resolved_out


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_arg_parser() -> tuple[argparse.ArgumentParser, dict[str, argparse.ArgumentParser]]:
    parser = argparse.ArgumentParser(
        prog="xyz_tools.py",
        description=(
            "Tools for .xyz / .extxyz trajectories: trim X bounding box, "
            "split/export individual frames, or count frames."
        ),
        epilog=(
            "Commands overview & examples:\n"
            "  python xyz_tools.py help [command]\n"
            "      Show this help overview or detailed help for a specific command.\n\n"
            "  python xyz_tools.py trim [FILE] [-o OUT] [--padding A] [--per-frame] [--keep-coords]\n"
            "      Trim the X bounding box of an .extxyz trajectory to tight atomic bounds.\n\n"
            "  python xyz_tools.py split -in FILE -out DIR [-range START END] [--ext .xyz]\n"
            "      Export frames into individual <name>_XXX.xyz files (alias: export).\n\n"
            "  python xyz_tools.py count FILE [-v]\n"
            "      Count total frames in an .xyz / .extxyz file (alias: num).\n\n"
            "Legacy xyzParser.py syntax is also supported directly:\n"
            "  python xyz_tools.py -num FILE\n"
            "  python xyz_tools.py -in FILE -out DIR [-range START END]"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    # --- trim ---
    p_trim = subparsers.add_parser(
        "trim",
        help="Trim the X bounding box of an .extxyz file to the tightest atomic bounds.",
    )
    p_trim.add_argument(
        "input",
        nargs="?",
        type=Path,
        default=DEFAULT_TRIM_INPUT,
        help=f"Input .extxyz file (default: {DEFAULT_TRIM_INPUT})",
    )
    p_trim.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Output .extxyz file (default: <input_stem>_trimmed.extxyz)",
    )
    p_trim.add_argument(
        "--padding",
        type=float,
        default=0.0,
        help="Optional extra margin [A] to keep on each side of X (default: 0.0).",
    )
    p_trim.add_argument(
        "--per-frame",
        action="store_true",
        help="Trim each frame to its own X bounds instead of a shared global box across all frames.",
    )
    p_trim.add_argument(
        "--keep-coords",
        action="store_true",
        help="Do not shift X coordinates; instead store x_min in the header Origin attribute.",
    )

    # --- split (alias: export) ---
    p_split = subparsers.add_parser(
        "split",
        aliases=["export"],
        help="Export individual frames from an .xyz / .extxyz file as <name>_XXX.xyz.",
    )
    p_split.add_argument(
        "-in",
        "--input",
        dest="input_file",
        type=Path,
        required=True,
        help="Input .xyz / .extxyz file.",
    )
    p_split.add_argument(
        "-out",
        "--output",
        dest="output_dir",
        type=Path,
        required=True,
        help="Output directory for exported frame files.",
    )
    p_split.add_argument(
        "-range",
        "--range",
        dest="frame_range",
        nargs=2,
        type=int,
        metavar=("START", "END"),
        help="Inclusive 0-based frame range [START, END].",
    )
    p_split.add_argument(
        "--ext",
        default=".xyz",
        help="Output file extension (default: .xyz).",
    )

    # --- count (alias: num) ---
    p_count = subparsers.add_parser(
        "count",
        aliases=["num"],
        help="Count the total number of frames in an .xyz / .extxyz file.",
    )
    p_count.add_argument(
        "input",
        type=Path,
        help="Input .xyz / .extxyz file.",
    )
    p_count.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Print per-frame atom counts in addition to the total frame count.",
    )

    # --- help ---
    p_help = subparsers.add_parser(
        "help",
        help="Show general usage or detailed help for a specific command.",
    )
    p_help.add_argument(
        "topic",
        nargs="?",
        choices=["trim", "split", "export", "count", "num"],
        help="Optional command name to show detailed help for.",
    )

    command_parsers = {
        "trim": p_trim,
        "split": p_split,
        "export": p_split,
        "count": p_count,
        "num": p_count,
    }
    return parser, command_parsers


def _normalize_legacy_argv(argv: list[str]) -> list[str]:
    """Allow legacy xyzParser.py CLI flags (-num, -in/-out/-range) without a subcommand."""
    if not argv:
        return ["help"]
    first = argv[0]
    if first in {"trim", "split", "export", "count", "num", "help", "-h", "--help"}:
        return argv
    if "-num" in argv:
        idx = argv.index("-num")
        rest = argv[:idx] + argv[idx + 1 :]
        return ["count", *rest]
    if "-in" in argv or "-out" in argv or "-range" in argv:
        return ["split", *argv]
    return argv


def main(argv: list[str] | None = None) -> None:
    raw_argv = sys.argv[1:] if argv is None else list(argv)
    normalized = _normalize_legacy_argv(raw_argv)

    parser, command_parsers = build_arg_parser()
    args = parser.parse_args(normalized)

    try:
        if args.command == "help":
            if args.topic:
                command_parsers[args.topic].print_help()
            else:
                parser.print_help()
            return
        if args.command == "trim":
            trim_x_bbox(
                input_path=args.input,
                output_path=args.output,
                padding=args.padding,
                per_frame=args.per_frame,
                keep_coords=args.keep_coords,
            )
        elif args.command in ("split", "export"):
            if not args.input_file.is_file():
                parser.error(f"Input file does not exist: {args.input_file}")
            t0 = time.perf_counter()
            exported = export_frames(
                input_path=args.input_file,
                output_dir=args.output_dir,
                frame_range=args.frame_range,
                extension=args.ext,
            )
            dt = time.perf_counter() - t0
            print(f"Done: exported {exported} frame(s) to '{args.output_dir}' in {dt:.2f}s.")
        elif args.command in ("count", "num"):
            if not args.input.is_file():
                parser.error(f"File does not exist: {args.input}")
            total = count_frames(args.input, verbose=args.verbose)
            print(total)
    except (FileNotFoundError, NotADirectoryError, ValueError, RuntimeError) as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
