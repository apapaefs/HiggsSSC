"""Evaluate MG5's native spin-summed reweighting libraries on complete hard-event momenta."""

import argparse
import ctypes as ct
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re

import numpy as np


def particles(lhe):
    reader = gzip.open if lhe.suffix == ".gz" else open
    with reader(lhe, "rt") as f:
        for line in f:
            if line.strip() != "<event>":
                continue
            header = next(f).split()
            rows = [next(f).split() for _ in range(int(header[0]))]
            stable = [r for r in rows if int(r[1]) in (-1, 1)]
            labels = np.array([int(r[0]) for r in stable])
            status = np.array([int(r[1]) for r in stable])
            vectors = np.array([[float(r[j]) for j in (9, 6, 7, 8)] for r in stable])
            yield labels, status, vectors, float(header[2]), float(header[5])


def signature(ids):
    return (tuple(sorted(ids[:2])), tuple(sorted(ids[2:])))


def ordered(labels, status, order):
    chosen = []
    for i, pdg in enumerate(order):
        options = np.where((labels == pdg) & (status == (-1 if i < 2 else 1)))[0]
        chosen.append(next(int(v) for v in options if v not in chosen))
    return chosen


def evaluate(lib_dir, lhe, card, out, colour=False):
    lib_dir, lhe, card, out = (p.resolve() for p in (lib_dir, lhe, card, out))
    # The standalone LHA reader locates the UFO parameter ID map relative
    # to the subprocess directory, including when the card comes from a different run.
    os.chdir(lib_dir)
    wrapper = (lib_dir / "f2py_wrapper.f").read_text()
    prefix = re.search(r"SUBROUTINE (F\d+)_SMATRIXHEL", wrapper, re.I)[1].lower()
    nproc = int(re.search(r"PDG\((\d+),8\)", wrapper, re.I)[1])
    libpath = next(
        p for p in lib_dir.glob("liball*me.*") if p.suffix in (".dylib", ".so")
    )
    lib = ct.CDLL(str(libpath.resolve()), mode=ct.RTLD_LOCAL)

    class ColourFlow(ct.Structure):
        _fields_ = [("strength", ct.c_double * 2), ("legs", ct.c_int * 8)]

    flow = ColourFlow.in_dll(lib, "ssc_ew_flow_") if colour else None
    probabilities = []
    legs = []
    get_order = getattr(lib, prefix + "_f77_get_pdg_order_")
    iptr = ct.POINTER(ct.c_int)
    dptr = ct.POINTER(ct.c_double)
    pdgs = np.zeros((nproc, 8), dtype=np.int32, order="F")
    tags = np.zeros(nproc, dtype=np.int32)
    get_order(pdgs.ctypes.data_as(iptr), tags.ctypes.data_as(iptr))
    if not np.all(tags == 1):
        raise ValueError("Multiple MG process IDs need matching")
    orders = {signature(row): row.copy() for row in pdgs}
    if len(orders) != 60:
        raise ValueError("Expected 60 distinct incoming-flavour/jet classes")
    model = str(card.resolve()).encode()
    if len(model) >= 512:
        raise ValueError("Unexpectedly long parameter-card path")
    lib.setpara_(ct.c_char_p(model.ljust(512, b" ")), ct.c_size_t(512))
    me = getattr(lib, prefix + "_f77_smatrixhel_")
    me.argtypes = [iptr, iptr, iptr, dptr, dptr, dptr, iptr, dptr]
    pid, n, hel, scale = ct.c_int(-1), ct.c_int(8), ct.c_int(-1), ct.c_double(0)
    res = []
    for labels, sts, vectors, weight, aqcd in particles(lhe):
        if not np.array_equal(sts, [-1, -1, 1, 1, 1, 1, 1, 1]):
            raise ValueError("Unexpected external status")
        order = orders[signature(labels)]
        sequence = ordered(labels, sts, order)
        p = vectors[sequence].copy()
        beta = p[:2, 3].sum() / p[:2, 0].sum()
        gamma = 1 / math.sqrt(1 - beta**2)
        e, z = p[:, 0].copy(), p[:, 3].copy()
        p[:, 0] = gamma * (e - beta * z)
        p[:, 3] = gamma * (z - beta * e)
        q = ct.c_double(aqcd)
        ans = ct.c_double(float("nan"))
        ids = np.ascontiguousarray(order, dtype=np.int32)
        p = np.ascontiguousarray(p, dtype=np.float64)
        if flow is not None:
            ct.memset(ct.addressof(flow), 0, ct.sizeof(flow))
        me(
            ids.ctypes.data_as(iptr),
            ct.byref(pid),
            ct.byref(n),
            p.ctypes.data_as(dptr),
            ct.byref(q),
            ct.byref(scale),
            ct.byref(hel),
            ct.byref(ans),
        )
        if not math.isfinite(ans.value) or ans.value <= 0:
            raise ValueError(f"Invalid positive matrix element {ans.value}")
        res.append(ans.value)
        if flow is not None:
            strength = np.array(flow.strength)
            if (
                np.min(strength) < 0
                or not np.isfinite(strength.sum())
                or strength.sum() <= 0
            ):
                raise ValueError("Invalid target leading-colour weights")
            pattern = np.asarray(flow.legs).reshape(2, 4).copy()
            for i in range(2):
                if strength[i] == 0:
                    pattern[i] = 0
                else:
                    if set(pattern[i]) != {1, 2, 7, 8}:
                        raise ValueError("Invalid target colour legs")
                    pattern[i] = np.asarray(sequence)[pattern[i] - 1]
            probabilities.append(strength / strength.sum())
            legs.append(pattern)
    np.savez_compressed(
        out,
        matrix_squared=res,
        source_sha256=hashlib.sha256(lhe.read_bytes()).hexdigest(),
        card_sha256=hashlib.sha256(card.read_bytes()).hexdigest(),
        native_library=str(libpath.name),
        subprocess_classes=len(orders),
        **(
            {"flow_probability": probabilities, "flow_legs": np.array(legs, dtype="i1")}
            if colour
            else {}
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("library_directory", "lhe", "param_card", "output"):
        p.add_argument(k, type=Path)
    p.add_argument("--colour", action="store_true")
    a = p.parse_args()
    evaluate(a.library_directory, a.lhe, a.param_card, a.output, a.colour)
