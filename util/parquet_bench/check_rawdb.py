#!/usr/bin/env python3
"""Compares the createtsv parquet output of a profile or MSA database with the raw database.

These two database types have no usable TSV form (binary records / multi line entries), so the
parquet rows are checked against the database files directly.

  check_rawdb.py profile|msa <queryDB> <resultDB> <parquet dir>

Needs duckdb and numpy. Exit code 0 if identical.
"""
import os
import sys

import duckdb
import numpy as np


def read_index(path):
    idx = np.loadtxt(path, dtype=np.int64, ndmin=2)
    return idx[np.argsort(idx[:, 0], kind="stable")]


def names(query_db):
    """key -> name as printed by createtsv (Util::parseFastaHeader)"""
    idx = read_index(query_db + "_h.index")
    data = np.memmap(query_db + "_h", dtype=np.uint8, mode="r")
    out = {}
    for key, off, length in idx:
        header = bytes(data[off:off + length - 2]).decode("utf-8", "replace")
        word = header.split(" ", 1)[0]
        parts = word.split("|")
        out[int(key)] = parts[1] if len(parts) >= 3 and parts[0] in ("sp", "tr") else word
    return out


def main():
    if len(sys.argv) != 5 or sys.argv[1] not in ("profile", "msa"):
        raise SystemExit(__doc__)
    kind, query_db, result_db, pq = sys.argv[1:]
    idx = read_index(result_db + ".index")
    data = np.memmap(result_db, dtype=np.uint8, mode="r")
    name = names(query_db)
    entries = sorted((name[int(k)], int(o), int(l)) for k, o, l in idx)
    con = duckdb.connect()
    src = "read_parquet('%s')" % os.path.join(pq, "*.parquet")
    if kind == "msa":
        rows = con.execute("SELECT query, msa FROM %s ORDER BY query" % src).fetchall()
        if len(rows) != len(entries):
            print("DIFFERENT %d rows, %d entries" % (len(rows), len(entries)))
            return 1
        for (q, msa), (n, off, length) in zip(rows, entries):
            if q != n or msa.encode() != bytes(data[off:off + length - 1]):
                print("DIFFERENT entry " + n)
                return 1
        print("IDENTICAL %d rows x 2 columns (raw database)" % len(rows))
        return 0
    cols = [r[0] for r in con.execute("DESCRIBE SELECT * FROM %s" % src).fetchall()]
    got = con.execute("SELECT * FROM %s ORDER BY query, position" % src).fetchnumpy()
    lengths = np.array([(l - 1) // 25 for _, _, l in entries], dtype=np.int64)
    total = int(lengths.sum())
    if len(got["query"]) != total:
        print("DIFFERENT %d rows, expected %d" % (len(got["query"]), total))
        return 1
    raw = np.empty((total, 25), dtype=np.uint8)
    pos = 0
    for (_, off, _), n in zip(entries, lengths):
        raw[pos:pos + n] = np.asarray(data[off:off + n * 25]).reshape(n, 25)
        pos += n
    starts = np.repeat(np.cumsum(lengths) - lengths, lengths)
    if not np.array_equal(np.asarray(got["position"], dtype=np.int64), np.arange(total) - starts):
        print("DIFFERENT column position")
        return 1
    expected_names = np.repeat(np.array([n for n, _, _ in entries], dtype=object), lengths)
    if not np.array_equal(np.asarray(got["query"], dtype=object), expected_names):
        print("DIFFERENT column query")
        return 1
    for c in range(25):
        want = raw[:, c].view(np.int8) if c < 20 else raw[:, c]
        if not np.array_equal(np.asarray(got[cols[2 + c]], dtype=np.int64), want.astype(np.int64)):
            print("DIFFERENT column " + cols[2 + c])
            return 1
    print("IDENTICAL %d rows x %d columns (raw database)" % (total, len(cols)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
