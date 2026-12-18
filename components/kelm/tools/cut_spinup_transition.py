#!/usr/bin/env python3
"""Cut the AD-exit reference for kELM's SpinupTransition test (B8).

ELM takes a model out of AD spinup when it READS a restart written in AD mode
into a normal-mode run (col_*s_restart, veg_*s_restart). No recorder label
sits inside the read, so the reference is two halves:

  spinup_before:<member>  the pools as the AD restart file holds them
                          (read with ncdump), at the BGC columns/patches
  spinup_after:<member>   ELM's pools at the normal-mode startup's first
                          record, bgc_s0 of timestep 0 -- nothing between
                          the restart read and bgc_s0 touches these members
  bgc_init:<member>       the parameters the transform reads

plus spinup_after's cnstate inputs (scalaravg, isoilorder, the surface P
pools), which are the file's own (ELM reads them in the same pass).

Usage:
    cut_spinup_transition.py <ad_restart.nc> <normal_startup.bin> <out.bin>

The startup recording must be a spinup_state = 0 run whose finidat is the
restart. The output is small (one column, three patches on 1x1_brazil).
"""
import re
import struct
import subprocess
import sys

import numpy as np

MAGIC = b"ELMDIAG1"
LABEL_LEN = 64
POOLS = ["litr1", "litr2", "litr3", "cwd", "soil1", "soil2", "soil3", "soil4"]
INIT = {"dcc%spinup_factor", "spinup_state", "spinup_mortality_factor",
        "soc%smax", "soc%ks_sorption", "nlevdecomp", "nlevdecomp_full"}
AFTER_COL = ["cnstate_vars%scalaravg_col", "cnstate_vars%isoilorder",
             "cnstate_vars%labp_col", "cnstate_vars%secp_col",
             "cnstate_vars%occp_col", "cnstate_vars%prip_col",
             "col_ps%solutionp_vr", "col_ps%labilep_vr", "col_ps%secondp_vr",
             "col_ps%occlp_vr", "col_ps%primp_vr"]
VEG = [("veg_cs%", "c"), ("veg_ns%", "n"), ("veg_ps%", "p")]
AFTER_PATCH = [t + m + e for t, e in VEG for m in ("deadstem", "deadcroot")] + \
              ["veg_ps%ppool", "veg_ps%leafp", "veg_ps%leafp_storage"]


def read_bin(path, ts_want):
    """{label: (ndims, shape, array)} at ts_want (bgc_init at any ts)."""
    out = {}
    with open(path, "rb") as f:
        if f.read(8) != MAGIC:
            sys.exit(f"{path}: not an ELMDIAG1 file")
        (L,) = struct.unpack("<i", f.read(4))
        while True:
            h = f.read(4)
            if len(h) < 4:
                break
            (ts,) = struct.unpack("<i", h)
            lab = f.read(L).decode().strip()
            (nd,) = struct.unpack("<i", f.read(4))
            if nd == 0:
                shape, dt = (), "f8"
            elif nd == -1:
                shape, dt = struct.unpack("<i", f.read(4)), "i4"
            else:
                shape, dt = struct.unpack("<" + "i" * nd, f.read(4 * nd)), "f8"
            n = int(np.prod(shape)) if shape else 1
            raw = f.read(n * (4 if dt == "i4" else 8))
            if ts == ts_want or lab.startswith("bgc_init:"):
                out.setdefault(lab, (nd, shape, np.frombuffer(raw, "<" + dt).copy()))
    return out


def ncvar(path, name):
    """A restart variable, ncdump's '_' (unwritten) as NaN."""
    txt = subprocess.run(["ncdump", "-p", "17,17", "-v", name, path],
                         capture_output=True, text=True, check=True).stdout
    dims = re.search(r"(?:double|int) " + re.escape(name) + r"\(([^)]*)\)", txt)
    sizes = {m.group(1): int(m.group(2))
             for m in re.finditer(r"\t(\w+) = (\d+)", txt.split("variables:")[0])}
    body = txt.split("data:")[1].split(name + " =", 1)[1].split(";")[0]
    vals = [float("nan") if t.strip() == "_" else float(t)
            for t in body.replace("\n", " ").split(",") if t.strip()]
    shape = [sizes[d.strip()] for d in dims.group(1).split(",")] if dims else []
    return np.array(vals).reshape(shape) if shape else np.array(vals)


def record(ts, label, nd, shape, arr):
    b = struct.pack("<i", ts) + label.ljust(LABEL_LEN).encode() + struct.pack("<i", nd)
    if nd == 0:
        return b + np.asarray(arr, "<f8").tobytes()
    b += struct.pack("<" + "i" * len(shape), *shape)
    return b + np.asarray(arr, "<i4" if nd == -1 else "<f8").tobytes()


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    rst, binp, dst = sys.argv[1:]
    d = read_bin(binp, 0)
    if int(d["bgc_init:spinup_state"][2][0]) != 0:
        sys.exit(f"{binp}: not a spinup_state = 0 run")
    if int(ncvar(rst, "spinup_state").ravel()[0]) != 1:
        sys.exit(f"{rst}: not written in AD mode")
    soilc = d["bgc_s0:soilc"][2] - 1
    soilp = d["bgc_s0:soilp"][2] - 1
    nc, npch = len(soilc), len(soilp)
    nlev = d["bgc_s0:col_cs%decomp_cpools_vr#1"][1][1]
    recs = []
    for lab, (nd, shape, arr) in d.items():
        tag, _, m = lab.partition(":")
        keep_after = tag == "bgc_s0" and (m in AFTER_COL or m in AFTER_PATCH or m in ("soilc", "soilp")
                                          or re.match(r"col_[cnp]s%decomp_[cnp]pools_vr#\d+$", m))
        if (tag == "bgc_init" and m in INIT) or keep_after:
            new = lab if tag == "bgc_init" else "spinup_after:" + m
            recs.append(record(0, new, nd, shape, arr))
    # The AD restart's pools, at the same columns and patches.
    recs.append(record(0, "spinup_before:spinup_state", 0, (), [1.0]))
    for q, pool in enumerate(POOLS, start=1):
        for e in "cnp":
            v = ncvar(rst, f"{pool}{e}_vr")[soilc, :nlev]          # (nc, nlev)
            recs.append(record(0, f"spinup_before:col_{e}s%decomp_{e}pools_vr#{q}", 2, (nc, nlev),
                               v.ravel(order="F")))
    # Mineral P: the exit re-initializes levels 1..nlevdecomp only; below,
    # the file's values stand.
    nfull = d["bgc_s0:col_ps%labilep_vr"][1][1]
    for m in ("solutionp_vr", "labilep_vr", "secondp_vr", "occlp_vr", "primp_vr"):
        v = ncvar(rst, m)[soilc, :nfull]
        recs.append(record(0, f"spinup_before:col_ps%{m}", 2, (nc, nfull), v.ravel(order="F")))
    for t, e in VEG:
        for m in ("deadstem", "deadcroot"):
            recs.append(record(0, f"spinup_before:{t}{m}{e}", 1, (npch,), ncvar(rst, f"{m}{e}")[soilp]))
    for m in ("ppool", "leafp", "leafp_storage"):
        recs.append(record(0, f"spinup_before:veg_ps%{m}", 1, (npch,), ncvar(rst, m)[soilp]))
    with open(dst, "wb") as g:
        g.write(MAGIC + struct.pack("<i", LABEL_LEN))
        for r in recs:
            g.write(r)
    print(f"{dst}: {len(recs)} records, {nc} column(s), {npch} patches, {nlev} levels")


if __name__ == "__main__":
    main()
