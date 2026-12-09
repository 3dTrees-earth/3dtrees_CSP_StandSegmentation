#!/usr/bin/env python3
"""Read one merged LAS/LAZ (COPC or not) once and write bounded instance partition files.

The binary layout matches workflow/tool.R: little-endian float64 rows with
the configured columns in order. Only convex-hull vertices are retained for
the stand area, including points excluded from tree inventories.
"""

from __future__ import annotations

import argparse
from collections import OrderedDict
import json
from pathlib import Path
import resource
import time

import laspy
import numpy as np
from scipy.spatial import ConvexHull, QhullError

# Instance IDs travel as float64: only whole numbers up to 2**53 stay exact.
MAX_EXACT_ID = 2**53


def exact_instance_ids(values: np.ndarray, name: str) -> np.ndarray:
    """Float64 IDs, refusing native values that float64 cannot keep exact."""
    native = np.asarray(values)
    if native.dtype.kind in "iu":
        if native.size and native.max() > MAX_EXACT_ID:
            raise ValueError(f"Instance IDs of {name} exceed 2**53 and cannot be kept exact")
        return native.astype(np.float64)
    ids = native.astype(np.float64)
    finite = ids[np.isfinite(ids)]
    if np.any(finite != np.floor(finite)) or np.any(np.abs(finite) > MAX_EXACT_ID):
        raise ValueError(f"Instance IDs of {name} must be whole numbers up to 2**53")
    return ids


def update_hull(previous: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """The hull of a union equals the hull of its component hulls."""
    coordinates = np.column_stack((x, y))
    if len(previous):
        coordinates = np.concatenate((previous, coordinates))
    if len(coordinates) <= 2:
        return np.unique(coordinates, axis=0)
    try:
        return coordinates[ConvexHull(coordinates).vertices]
    except QhullError:
        # A collinear cloud has zero area; retain its extreme endpoints.
        ordered = np.lexsort((coordinates[:, 1], coordinates[:, 0]))
        return coordinates[ordered[[0, -1]]]


STANDARD_ATTRIBUTES = json.loads(Path(__file__).with_name("inventory_standard_attributes.json").read_text())


def requested_dimensions(header, required):
    """Resolve explicit R/LAS names and reject missing/vector attributes before reading."""
    available = set(header.point_format.dimension_names)
    result = {}
    for name in required:
        native = name if name in available else STANDARD_ATTRIBUTES.get(name, {}).get("python", name)
        if native not in available:
            raise ValueError(f"Missing requested LAS dimension: {name}")
        if header.point_format.dimension_by_name(native).num_elements != 1:
            raise ValueError(f"Requested LAS dimension must be scalar: {name}")
        result[name] = native
    return result


def decompression_groups(header, required: set[str]) -> tuple[object, list[str]]:
    """Select all compressed groups that contain a requested LAS dimension."""
    names = {name.lower() for name in requested_dimensions(header, required).values()}
    groups = {
        "XY_RETURNS_CHANNEL": {"x", "y", "return_number", "number_of_returns", "scanner_channel"},
        "Z": {"z"},
        "CLASSIFICATION": {"classification"},
        # LAZ 1.4 stores the scan direction and edge-of-flight-line bits in the
        # flags layer, next to the classification flags.
        "FLAGS": {"synthetic", "key_point", "withheld", "overlap", "scan_direction_flag", "edge_of_flight_line"},
        "INTENSITY": {"intensity"},
        "SCAN_ANGLE": {"scan_angle"},
        "USER_DATA": {"user_data"},
        "POINT_SOURCE_ID": {"point_source_id"},
        "GPS_TIME": {"gps_time"},
        "RGB": {"red", "green", "blue"},
        "NIR": {"nir"},
        "WAVEPACKET": {"wavepacket_index", "wavepacket_offset", "wavepacket_size",
                       "return_point_wave_location", "x_t", "y_t", "z_t"},
        "ALL_EXTRA_BYTES": {name.lower() for name in header.point_format.extra_dimension_names},
    }
    selected_names = [name for name, dimensions in groups.items() if names & dimensions]
    selection = laspy.DecompressionSelection(0)
    for name in selected_names:
        selection |= getattr(laspy.DecompressionSelection, name)
    return selection, selected_names


class PartitionFiles:
    """Append-only partition files with a bounded number of open handles."""

    def __init__(self, directory: Path, max_open: int = 256):
        self.directory = directory
        self.max_open = max_open
        self.files: OrderedDict[int, object] = OrderedDict()

    def write(self, partition: int, values: np.ndarray) -> None:
        if partition in self.files:
            file = self.files[partition]
            self.files.move_to_end(partition)
        else:
            if len(self.files) >= self.max_open:
                self.files.popitem(last=False)[1].close()
            file = (self.directory / f"{partition:05d}.bin").open("ab")
            self.files[partition] = file
        file.write(values.astype("<f8", copy=False).tobytes(order="C"))

    def close(self) -> None:
        for file in self.files.values():
            file.close()
        self.files.clear()


def process(config: dict) -> dict:
    """One pass: every tree point goes straight to its ID partition file
    (ID modulo the partition count, numbered from 1)."""
    input_path = Path(config["input"])
    output_dir = Path(config["output_dir"])
    if not input_path.is_file() or output_dir.exists():
        raise ValueError("Input must exist and partition output directory must be new")
    partitions = int(config["partitions"])
    chunk_points = int(config.get("chunk_points", 1_000_000))
    if not 1 <= partitions <= 4096 or not 1 <= chunk_points <= 10_000_000:
        raise ValueError("Invalid partition count or point chunk size")
    layouts = config["layouts"]
    if not layouts:
        raise ValueError("At least one segmentation layout is required")
    hull_path = Path(config["hull_path"])
    if hull_path.exists():
        raise ValueError("Hull output already exists")
    output_dir.mkdir(parents=True)
    soft_limit = resource.getrlimit(resource.RLIMIT_NOFILE)[0]
    if soft_limit == resource.RLIM_INFINITY:
        soft_limit = 65536
    handles_per_layout = max(1, min(1024, (soft_limit - min(64, soft_limit // 4)) // len(layouts)))
    handles = {}
    for layout in layouts:
        directory = output_dir / layout["slug"]
        directory.mkdir()
        handles[layout["slug"]] = PartitionFiles(directory, max_open=handles_per_layout)

    total_points = 0
    total_assigned = {layout["slug"]: 0 for layout in layouts}
    read_seconds = write_seconds = hull_seconds = 0.0
    started = time.monotonic()
    hull = np.empty((0, 2), dtype=np.float64)
    required = {"X", "Y", "Z"}
    for layout in layouts:
        required.update(layout["columns"])
    instances = {layout["instance"] for layout in layouts}
    with laspy.open(input_path, laz_backend=laspy.LazBackend.Lazrs) as header_reader:
        header = header_reader.header
        point_format_id = header.point_format.id
        selection, selected_groups = decompression_groups(header, required)
    selective = point_format_id >= 6 and config.get("selective_decompression", True)
    reader_options = {"decompression_selection": selection} if selective else {}
    try:
        with laspy.open(input_path, laz_backend=laspy.LazBackend.Lazrs,
                        **reader_options) as reader:
            header = reader.header
            dimension_names = requested_dimensions(header, required)
            while total_points < header.point_count:
                read_started = time.monotonic()
                points = reader.read_points(min(chunk_points, header.point_count - total_points))
                read_seconds += time.monotonic() - read_started
                if not len(points):
                    break
                write_started = time.monotonic()
                x = np.asarray(points.x, dtype=np.float64)
                y = np.asarray(points.y, dtype=np.float64)
                hull_started = time.monotonic()
                hull = update_hull(hull, x, y)
                hull_seconds += time.monotonic() - hull_started
                fields = {"X": x, "Y": y, "Z": np.asarray(points.z, dtype=np.float64)}
                for name in required - fields.keys():
                    native = points[dimension_names[name]]
                    fields[name] = (exact_instance_ids(native, name) if name in instances
                                    else np.asarray(native, dtype=np.float64))
                for layout in layouts:
                    ids = fields[layout["instance"]]
                    valid = np.isfinite(ids) & (ids >= 0)
                    non_tree = np.asarray(layout.get("non_tree_ids", [0]), dtype=np.float64)
                    if non_tree.size:
                        valid &= ~np.isin(ids, non_tree)
                    if not np.any(valid):
                        continue
                    rows = np.flatnonzero(valid)
                    partition_ids = np.mod(ids[rows], partitions).astype(np.int32) + 1
                    order = np.argsort(partition_ids, kind="stable")
                    rows = rows[order]
                    ordered = partition_ids[order]
                    values = np.column_stack(tuple(fields[name][rows] for name in layout["columns"]))
                    boundaries = np.r_[0, np.flatnonzero(np.diff(ordered)) + 1, len(ordered)]
                    writer = handles[layout["slug"]]
                    for start, end in zip(boundaries[:-1], boundaries[1:]):
                        writer.write(int(ordered[start]), values[start:end])
                    total_assigned[layout["slug"]] += len(rows)
                total_points += len(points)
                write_seconds += time.monotonic() - write_started
                print(f"inventory_scan={total_points}/{header.point_count}", flush=True)
            if total_points != header.point_count:
                raise RuntimeError(f"Read {total_points} of {header.point_count} points")
            loaded = sorted(required)
            dropped = [name for name in header.point_format.dimension_names if name not in dimension_names.values()]
    finally:
        for writer in handles.values():
            writer.close()

    hull.astype("<f8", copy=False).tofile(hull_path)
    return {
        "input": str(input_path), "input_points": total_points,
        "source_point_reads": 1,
        "selector": "python_sequential_selective" if selective else "python_sequential_all",
        "assigned_points": total_assigned,
        "hull_vertex_count": len(hull),
        "loaded_dimensions": loaded, "dropped_dimensions": dropped,
        "decompressed_groups": selected_groups if selective else ["ALL"],
        "input_read_seconds": read_seconds,
        "hull_seconds": hull_seconds,
        "partition_write_seconds": write_seconds,
        "elapsed_seconds": time.monotonic() - started,
        "process_peak_rss_kb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    args = parser.parse_args()
    result = process(json.loads(args.config.read_text()))
    args.metadata.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
