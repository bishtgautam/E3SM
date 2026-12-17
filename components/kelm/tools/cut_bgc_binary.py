#!/usr/bin/env python3
"""Cut an ELM BGC recording (ElmBgcDiagMod, ELM_DIAG) down to a test reference.

A BGC window is ~190 MB a simulated day: every member of every BGC type at
14 boundaries. A replay test needs a few boundaries and a few members. This
keeps the records whose label is ``<tag>:<member>`` with ``tag`` in TAGS and
``member`` in MEMBERS, plus every ``bgc_init:`` record whose member is in
MEMBERS, at the timesteps in [first_ts, last_ts]. The clock and topology
members (year, ..., itype, patch_column, wtcol, nlevbed, soilp, soilc) are always kept.

Usage:
    cut_bgc_binary.py <in.bin> <out.bin> <first_ts> <last_ts> <tags> <members>

``tags`` and ``members`` are comma-separated; a member ending in ``*`` keeps
every member with that prefix (``veg_cf%*``).
"""
import struct
import sys

MAGIC = b"ELMDIAG1"
ALWAYS = {"year", "mon", "day", "tod", "dt", "dayspyr", "nstep",
          "itype", "patch_column", "wtcol", "nlevbed", "soilp", "soilc"}


def wanted(member, members):
    if member in members or member in ALWAYS:
        return True
    return any(m.endswith("*") and member.startswith(m[:-1]) for m in members)


def main():
    if len(sys.argv) != 7:
        sys.exit(__doc__)
    src, dst = sys.argv[1], sys.argv[2]
    first, last = int(sys.argv[3]), int(sys.argv[4])
    tags = set(sys.argv[5].split(","))
    members = set(sys.argv[6].split(","))
    kept = 0
    with open(src, "rb") as f, open(dst, "wb") as g:
        if f.read(8) != MAGIC:
            sys.exit(f"{src}: not an ELMDIAG1 file")
        lab = f.read(4)
        (label_len,) = struct.unpack("<i", lab)
        g.write(MAGIC + lab)
        while True:
            head = f.read(4)
            if len(head) < 4:
                break
            (ts,) = struct.unpack("<i", head)
            lb = f.read(label_len)
            nd_b = f.read(4)
            (nd,) = struct.unpack("<i", nd_b)
            rec = head + lb + nd_b
            if nd == 0:
                rec += f.read(8)
            elif nd == 1:
                nb = f.read(4)
                rec += nb + f.read(8 * struct.unpack("<i", nb)[0])
            elif nd == 2:
                nb = f.read(8)
                n1, n2 = struct.unpack("<ii", nb)
                rec += nb + f.read(8 * n1 * n2)
            elif nd == -1:
                nb = f.read(4)
                rec += nb + f.read(4 * struct.unpack("<i", nb)[0])
            else:
                sys.exit(f"{src}: bad ndims {nd}")
            label = lb.decode().strip()
            tag, _, member = label.partition(":")
            if tag == "bgc_init":
                keep = wanted(member, members)
            else:
                keep = first <= ts <= last and tag in tags and wanted(member, members)
            if keep:
                g.write(rec)
                kept += 1
    print(f"{dst}: {kept} records")


if __name__ == "__main__":
    main()
