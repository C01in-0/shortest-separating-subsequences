"""Convert exact shortest-separator profiles to the plotted finite-word means."""

import argparse
from bisect import bisect_left
import csv
from fractions import Fraction
from pathlib import Path
from statistics import mean, stdev


def read_profiles(path, target_size=2**20):
    pairs = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            if int(row["N"]) != target_size:
                raise ValueError(f"unexpected target length in {path}")
            ambient = int(row["Hplus1"])
            saved_ambient, prefix = pairs.setdefault(int(row["rep"]), (ambient, []))
            if ambient != saved_ambient:
                raise ValueError(f"inconsistent target within a replicate in {path}")
            endpoint = -int(row["min_source"])
            if int(row["excess"]) != len(prefix) or (prefix and endpoint < prefix[-1]):
                raise ValueError(f"invalid excess profile in {path}")
            prefix.append(endpoint)
    return pairs


def write_full_grid(destination, paths):
    sizes = (2**16, 2**18, 2**20, 2**20, 2**20, 2**20)
    counts = (96, 20, 4, 4, 4, 4)
    by_size = {}
    for path, size, count in zip(paths, sizes, counts, strict=True):
        group = read_profiles(path, size)
        if set(group) != set(range(count)):
            raise ValueError(f"unexpected replicate numbers in {path}")
        by_size.setdefault(size, []).extend(profile for _, profile in group.values())
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["target_length", "source_target_ratio", "all_pairs", "finite_pairs",
                         "mean_excess_over_N", "mc_standard_error_finite_pairs"])
        for size, group in by_size.items():
            for step in range(1000, 1161):
                prefix = size * step // 2000
                finite = []
                for profile in group:
                    excess = bisect_left(profile, -prefix)
                    if excess < len(profile):
                        finite.append(excess / size)
                if finite:
                    se = stdev(finite) / len(finite)**0.5 if len(finite) > 1 else 0
                    writer.writerow([size, step / 2000, len(group), len(finite), mean(finite), se])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profiles", type=Path, nargs="+")
    parser.add_argument("--instances", type=Path, help="also write individual plotted distances")
    parser.add_argument("--full-grid", type=Path,
                        help="write the full aggregate table from the six seed groups")
    args = parser.parse_args()
    paths = args.profiles
    expected = 6 if args.full_grid is not None else 4
    if len(paths) != expected or len({p.resolve() for p in paths}) != expected:
        parser.error(f"expected {expected} distinct profile files")
    outputs = [p.resolve() for p in (args.instances, args.full_grid) if p is not None]
    if len(outputs) != len(set(outputs)) or set(outputs).intersection(p.resolve() for p in paths):
        parser.error("use separate files for inputs and outputs")
    if args.full_grid is not None:
        write_full_grid(args.full_grid, paths)
        paths = paths[2:]
    profiles = [(group, replicate, ambient, endpoints)
                for group, path in enumerate(paths, start=1)
                for replicate, (ambient, endpoints) in sorted(read_profiles(path).items())]
    size = 2**20
    if len(profiles) != 16:
        raise ValueError("expected 16 pairs")
    records = []
    print("ratio,finite_pairs,mean_extra_per_1000,mc_standard_error")
    for step in range(101, 117):
        ratio = Fraction(step, 200)
        m = size * step // 200
        extra = []
        for group, replicate, ambient, profile in profiles:
            e = bisect_left(profile, -m)
            if e < len(profile):
                extra.append(1000 * e / size)
                records.append((group, replicate, size, f"{float(ratio):.3f}", m, ambient, ambient + e, e))
        if len(extra) != 16:
            raise ValueError(f"unexpected infinite distance at ratio {ratio}")
        print(f"{float(ratio):.3f},{len(extra)},{mean(extra):.7f},{stdev(extra)/4:.7f}")
    if args.instances is not None:
        with args.instances.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["group", "replicate", "target_length", "ratio", "source_length", "h", "d", "excess"])
            writer.writerows(records)


if __name__ == "__main__":
    main()
