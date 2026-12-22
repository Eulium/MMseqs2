#!/usr/bin/env python3
"""Writes a small alignment DB with inconsistent records: the sequence identity of every second
hit of the first entries of <alignment DB with backtrace> is set to 1.000. convertalis then
computes more identities than aligned columns, and its unsigned mismatch count wraps around.

  make_inconsistent_aln.py <alignment DB> <output DB> [entries (300)]
"""
import shutil
import sys


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    src, dst = sys.argv[1], sys.argv[2]
    entries = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    offset = 0
    with open(src + ".index") as index, open(src, "rb") as data, \
            open(dst, "wb") as out, open(dst + ".index", "w") as out_index:
        for _, line in zip(range(entries), index):
            key, off, length = line.split()
            data.seek(int(off))
            rows = []
            for i, row in enumerate(data.read(int(length) - 1).decode().splitlines()):
                cols = row.split("\t")
                if i % 2 == 0:
                    cols[2] = "1.000"
                rows.append("\t".join(cols) + "\n")
            entry = "".join(rows).encode() + b"\0"
            out.write(entry)
            out_index.write("%s\t%d\t%d\n" % (key, offset, len(entry)))
            offset += len(entry)
    shutil.copyfile(src + ".dbtype", dst + ".dbtype")


if __name__ == "__main__":
    main()
