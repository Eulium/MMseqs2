#!/usr/bin/env python3
"""Order independent comparison of createtsv / convertalis outputs (needs the duckdb python package).

  compare.py parquet    <dirA> <dirB>      two parquet directories: same schema, same rows
  compare.py tsv-typed  <tsv>  <dir>       TSV parsed with the column types of the parquet schema
                                           (createtsv: the parquet values are the parsed TSV fields)
  compare.py tsv-format <tsv>  <dir>       parquet rows printed like convertalis prints its TSV
                                           (float: %.3f, double: %.3E) and compared as text lines

Rows are compared as multisets: the row count and the sum of a 64 bit hash per row must match.
Exit code 0 if identical, 1 otherwise.
"""
import glob
import os
import sys

import duckdb


def parquet_glob(path):
    return os.path.join(path, "*.parquet") if os.path.isdir(path) else path


def schema(con, path):
    files = sorted(glob.glob(parquet_glob(path)))
    if not files:
        raise SystemExit("no parquet files in " + path)
    first = None
    for f in files:
        cols = [(r[0], r[1]) for r in con.execute("DESCRIBE SELECT * FROM read_parquet(?)", [f]).fetchall()]
        if first is None:
            first = cols
        elif cols != first:
            raise SystemExit("%s: schema differs between the files of the directory" % path)
    return first


def digest(con, query):
    count, total = con.execute("SELECT count(*), coalesce(sum(h), 0)::VARCHAR FROM (%s)" % query).fetchone()
    return count, total


def quoted(name):
    return '"' + name.replace('"', '""') + '"'


def typed_hash(cols):
    # strings: NULL and '' are the same (an empty TSV field is read as NULL)
    exprs = ["coalesce(%s, '')" % quoted(n) if t == "VARCHAR" else quoted(n) for n, t in cols]
    return "hash(%s)" % ", ".join(exprs)


def main():
    if len(sys.argv) != 4 or sys.argv[1] not in ("parquet", "tsv-typed", "tsv-format"):
        raise SystemExit(__doc__)
    mode, a, b = sys.argv[1:]
    con = duckdb.connect()
    con.execute("SET threads TO %d" % min(16, os.cpu_count() or 4))
    cols = schema(con, b)
    pq = "read_parquet('%s')" % parquet_glob(b)
    if mode == "parquet":
        # an unsigned and a signed 32 bit column count as the same type (convertalis "mismatch" is
        # unsigned in the new writer), the values are compared as 64 bit integers
        def widened(columns):
            return [(n, "BIGINT" if t in ("INTEGER", "UINTEGER") else t) for n, t in columns]

        def widened_hash(columns):
            exprs = ["coalesce(%s, '')" % quoted(n) if t == "VARCHAR" else
                     "%s::BIGINT" % quoted(n) if t in ("INTEGER", "UINTEGER") else quoted(n) for n, t in columns]
            return "hash(%s)" % ", ".join(exprs)

        cols_a = schema(con, a)
        if widened(cols_a) != widened(cols):
            print("DIFFERENT schema:\n  %s\n  %s" % (cols_a, cols))
            return 1
        left = digest(con, "SELECT %s AS h FROM read_parquet('%s')" % (widened_hash(cols_a), parquet_glob(a)))
        right = digest(con, "SELECT %s AS h FROM %s" % (widened_hash(cols), pq))
    elif mode == "tsv-typed":
        columns = ", ".join("'%s': '%s'" % (n.replace("'", "''"), t) for n, t in cols)
        tsv = ("read_csv('%s', delim='\t', quote='', escape='', header=false, columns={%s}, "
               "max_line_size=1073741824, parallel=true)" % (a, columns))
        left = digest(con, "SELECT %s AS h FROM %s" % (typed_hash(cols), tsv))
        right = digest(con, "SELECT %s AS h FROM %s" % (typed_hash(cols), pq))
    else:
        parts = []
        for n, t in cols:
            if t == "FLOAT":
                parts.append("format('{:.3f}', %s::DOUBLE)" % quoted(n))
            elif t == "DOUBLE":
                parts.append("format('{:.3E}', %s)" % quoted(n))
            elif t == "VARCHAR":
                parts.append(quoted(n))
            else:
                parts.append("%s::VARCHAR" % quoted(n))
        line = " || chr(9) || ".join(parts)
        tsv = ("read_csv('%s', delim='\\x01', quote='', escape='', header=false, columns={'line': 'VARCHAR'}, "
               "max_line_size=1073741824, parallel=true)" % a)
        left = digest(con, "SELECT hash(coalesce(line, '')) AS h FROM %s" % tsv)
        right = digest(con, "SELECT hash(%s) AS h FROM %s" % (line, pq))
    if left == right:
        print("IDENTICAL %d rows x %d columns" % (right[0], len(cols)))
        return 0
    print("DIFFERENT rows %d vs %d, digest %s vs %s" % (left[0], right[0], left[1], right[1]))
    return 1


if __name__ == "__main__":
    sys.exit(main())
