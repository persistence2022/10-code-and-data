import argparse
import csv
import hashlib
from collections import deque
from pathlib import Path
import struct
import zlib
import numpy as np

DEFAULT = Path(__file__).resolve().parent.parent
OUTPUT = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def item(data, pos, expected):

    tag, length = struct.unpack_from("<II", data, pos)
    require((tag & 65535) == expected, f"Unexpected MAT data type at {pos}")
    if tag >> 16:
        require(tag >> 16 <= 4, "Invalid MAT short tag")
        return data[pos+4:pos+4+(tag >> 16)], pos + 8
    require(pos + 8 + length <= len(data), "Truncated MAT element")
    return data[pos+8:pos+8+length], pos + 8 + 8*((length+7)//8)


def field(raw):

    require(raw[126:128] == b"IM", "Expected little-endian MAT v5")
    packed, _ = item(raw, 128, 15)
    outer, _ = item(zlib.decompress(packed), 0, 14)
    flags, p = item(outer, 0, 6)
    shape, p = item(outer, p, 5)
    name, p = item(outer, p, 1)
    require(flags[0] == 2 and struct.unpack("<ii", shape) == (1, 1) and
            name == b"full", "Expected scalar structure full")
    size, p = item(outer, p, 5)
    names, p = item(outer, p, 1)
    step, = struct.unpack("<i", size)
    for i in range(0, len(names), step):
        matrix, p = item(outer, p, 14)
        if names[i:i+step].rstrip(b"\0") == b"J":
            cls, j = item(matrix, 0, 6)
            dims, j = item(matrix, j, 5)
            _, j = item(matrix, j, 1)
            payload, _ = item(matrix, j, 9)
            require(cls[0] == 6 and struct.unpack("<ii", dims) == (5376, 2),
                    "Unexpected J class or shape")
            values = np.frombuffer(payload, dtype="<f8").reshape((5376, 2), order="F")
            require(np.all(np.isfinite(values)) and np.all(values >= 0), "Invalid J")
            return values
    raise ValueError("Missing full.J")


def rainflow(signal, duration):

    x = signal[np.r_[True, np.diff(signal) != 0]]
    if len(x) < 2:
        return np.zeros(2)
    delta = np.diff(x)
    turns = x[np.r_[True, delta[1:]*delta[:-1] < 0, True]]
    stack, ranges, weights = deque(), [], []
    for v in turns:
        stack.append(v)
        while len(stack) >= 3 and abs(stack[-1]-stack[-2]) >= abs(stack[-2]-stack[-3]):
            ranges.append(abs(stack[-2]-stack[-3]))
            if len(stack) == 3:
                stack.popleft()
                weights.append(0.5)
            else:
                end = stack.pop()
                stack.pop()
                stack.pop()
                stack.append(end)
                weights.append(1.0)
    ranges.extend(abs(np.diff(stack)))
    weights.extend([0.5]*(len(stack)-1))
    return np.asarray(weights) @ (np.array(ranges)[:, None]**np.array([3, 5])) / duration


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", nargs="?", type=Path, default=DEFAULT)
    root = parser.parse_args().data.resolve()
    project = root if root.name == "project" else root / "project"
    archive = project / "analysis/mechanics/archive_aggregation"
    rows = table(archive / "aggregation_manifest.csv")
    ids = [r["record_id"] for r in rows]
    blocks = np.array([r["validation_block"] for r in rows])
    require(len(ids) == len(set(ids)) == 342 and sum(blocks == "diagnostic") == 6,
            "Unexpected archive population")
    testblocks = sorted(set(blocks) - {"diagnostic"})
    require(len(testblocks) == 17, "Expected 17 test blocks")
    weights = np.array([float(r["duration_s"])*float(r["manufacturer_count_raw"]) for r in rows])
    require(np.all(weights > 0), "Invalid occurrence weights")
    members = np.array([int(r["Member"]) for r in
                        table(project / "recovery/candidate_observations_1p0m.csv")])
    require(len(members) == 5376 and len(set(members)) == 224, "Invalid member map")
    hashes = {(r["record_id"], r["model"]): r["cache_file_sha256"]
              for r in table(archive / "truth_cache_provenance.csv")}

    def read_model(model):
        values = []
        for record in ids:
            raw = (project / f"analysis/cache/truth/{model}/{record}.mat").read_bytes()
            require(hashlib.sha256(raw).hexdigest() == hashes[record, model],
                    f"Checksum mismatch for {model}/{record}")
            values.append(field(raw))
        return np.stack(values)

    single, multi = read_model("single6"), read_model("multilevel54")
    log = ["Verified all 684 field files against the archive checksums."]
    out = []
    for i, m in enumerate([3, 5]):
        s = single[:, :, i]
        z = multi[:, :, i]
        chosen = s.argmax(axis=1)
        peak = z.max(axis=1)
        diff = np.max(abs(s-z), axis=1)/peak
        deficit = 1 - z[np.arange(len(rows)), chosen]/peak
        changed = members[chosen] != members[z.argmax(axis=1)]
        log.append(f"m={m}. Median field difference {np.median(diff):.4%}. Changed members {changed.sum()}. Deficits above 5% {sum(deficit>.05)}.")
        baseline = np.average(z, weights=weights, axis=0)
        point = baseline.argmax()
        runner = np.where(members != members[point], baseline, -np.inf).argmax()
        log.append(f"First and second members {members[point]}, {members[runner]}. Gap {1-baseline[runner]/baseline[point]:.6%}.")
        sensitivity = []
        for block in ["none", *testblocks]:
            keep = blocks != block
            zbar = np.average(z[keep], weights=weights[keep], axis=0)
            p = zbar.argmax()
            other = np.where(members != members[p], zbar, -np.inf).argmax()
            result = dict(m=m, omitted_block=block, retained_records=int(keep.sum()),
                          controlling_member=int(members[p]), controlling_point=int(p+1),
                          peak_rate=float(zbar[p]), next_member=int(members[other]),
                          next_member_point=int(other+1), next_member_rate=float(zbar[other]),
                          next_member_gap_pct=float(100*(1-zbar[other]/zbar[p])),
                          baseline_point=int(point+1),
                          baseline_point_deficit_pct=float(100*(1-zbar[point]/zbar[p])),
                          changed_member=int(members[p] != members[point]))
            out.append(result)
            if block != "none":
                sensitivity.append(result)
        log.append(f"Controller changes {sum(r['changed_member'] for r in sensitivity)}/17. Maximum deficit {max(r['baseline_point_deficit_pct'] for r in sensitivity):.4f}%.")
    H = np.loadtxt(project / "recovery/candidate_nominal_H_1p0m.csv", delimiter=",") / 1e6
    require(H.shape == (5376, 6), "Unexpected recovery matrix shape")
    for record in ["DLC24Ad0v14s1", "DLC12d0v12s1", "DLC64d0v22s1"]:
        pos = ids.index(record)
        row = rows[pos]
        raw, = (project / "inputs/raw_loads/lts").rglob(row["source_case"] + ".$101")
        samples = np.loadtxt(raw, skiprows=4)
        require(hashlib.sha256(samples.astype("<f8").tobytes("F")).hexdigest() == row["matrix_sha256"],
                f"Source hash mismatch for {record}")
        duration = samples[-1, 0]-samples[0, 0]
        require(duration == float(row["duration_s"]) and np.all(np.diff(samples[:, 0]) > 0),
                f"Unexpected time vector for {record}")
        q = samples[:, [52, 53, 54, 49, 50, 51]]
        q -= q.mean(axis=0)
        ref = single[pos]

        select = (np.arange(len(H)) if record == "DLC24Ad0v14s1" else
                  np.unique(np.r_[ref.argmax(axis=0), 1002, np.arange(0, len(H), 240)]))
        calculated = np.stack([rainflow(x, duration) for x in H[select] @ q.T])
        err = np.max(abs(calculated-ref[select]), axis=0)/ref.max(axis=0)
        require(np.all(err <= 1e-10), f"Rainflow mismatch at {record}: {err}")
        log.append(f"{record} verified at {len(select)} positions. Maximum errors {err[0]:.4e} and {err[1]:.4e}.")
    with (OUTPUT / "aggregate_blocks.csv").open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
    summary = "\n".join(log) + "\n"
    (OUTPUT / "field_checks.txt").write_text(summary, encoding="utf-8-sig")
    print(summary)


if __name__ == "__main__":
    main()
