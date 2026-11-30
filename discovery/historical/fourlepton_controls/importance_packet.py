"""Pack and reproduce source-weighted EW spectra, validation observables and integration nuisances."""

import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix

NAMES = ("ew4ljj_4e", "ew4ljj_4mu", "ew4ljj_mixed")
WINDOWS = ((120, 130), (110, 160))
CASE_DTYPE = [("case", "u2")]


def jsonout(path, obj):
    path.write_text(json.dumps(obj, separators=(",", ":"), allow_nan=False) + "\n")


def tagged(array, index):
    output = np.empty(len(array), dtype=CASE_DTYPE + array.dtype.descr)
    output["case"] = index
    for k in array.dtype.names:
        output[k] = array[k]
    return output


def pack(inputs, results, dest, supplements=()):
    meta = []
    ma = []
    ob = []
    ha = []
    files=sorted((src,root) for directory,root in [(inputs,results),*supplements]
                 for src in directory.glob("*/hard.json"))
    if len({s.parent.name for s,_ in files})!=len(files):
        raise ValueError("Duplicated hard-source campaign identifier")
    for src,results in files:
        d = src.parent
        parsed = json.loads(src.read_text())
        name = d.name
        pred = results / name / "selected.npz"
        rec = results / name / "audit.json"
        if not pred.is_file() or not rec.is_file():
            raise ValueError(f"Awaiting {name}")
        receipt = json.loads(rec.read_text())
        if receipt["generated"] != receipt["showered"]:
            raise ValueError(f"Unrecovered physical hard sources in {name}")
        norm = json.loads((d / "normalization.json").read_text())
        if hashlib.sha256(pred.read_bytes()).hexdigest() != receipt["candidate_sha256"]:
            raise ValueError(f"Source packet mismatch {name}")
        with np.load(pred) as s, np.load(d / "weights.npz") as w:
            if (
                hashlib.sha256((d / "weights.npz").read_bytes()).hexdigest()
                != receipt["hard_packet_sha256"]
            ):
                raise ValueError("Source weight fingerprint changed")
            p = w["hard_final"]
            mask = np.isin(abs(p[:, :, 0]), [11, 13])
            if not np.all(mask.sum(1) == 4):
                raise ValueError("Unexpected external state")
            v = (p[:, :, 1:] * mask[:, :, None]).sum(1)
            m = np.sqrt(np.maximum(0.0, v[:, 0] ** 2 - (v[:, 1:] ** 2).sum(1)))
            leptons = p[mask].reshape(len(p), 4, 5)
            transverse = np.hypot(leptons[:, :, 2], leptons[:, :, 3])
            eta = np.arcsinh(leptons[:, :, 4] / transverse)
            pairs = np.zeros(len(p), bool)
            for i, j, k, l in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
                a = leptons[:, i, 1:] + leptons[:, j, 1:]
                b = leptons[:, k, 1:] + leptons[:, l, 1:]
                m1 = np.sqrt(np.maximum(0.0, a[:, 0] ** 2 - (a[:, 1:] ** 2).sum(1)))
                m2 = np.sqrt(np.maximum(0.0, b[:, 0] ** 2 - (b[:, 1:] ** 2).sum(1)))
                pairs |= (
                    (leptons[:, i, 0] == -leptons[:, j, 0])
                    & (leptons[:, k, 0] == -leptons[:, l, 0])
                    & (np.minimum(m1, m2) > 6)
                    & (np.maximum(m1, m2) > 60)
                    & (np.maximum(m1, m2) < 110)
                )
            hard = np.empty(
                len(w["rate_fb"]),
                dtype=[
                    ("source", "u4"),
                    ("truth_mass", "f8"),
                    ("rate_fb", "f8"),
                    ("loose_fiducial", "?"),
                    ("jet_min_pt", "f8"),
                ],
            )
            hard["source"] = w["original_id"]
            hard["truth_mass"] = m
            hard["rate_fb"] = w["rate_fb"]
            jets = p[~mask].reshape(len(p), 2, 5)
            hard["jet_min_pt"] = np.hypot(jets[:, :, 2], jets[:, :, 3]).min(1)
            if np.min(hard["jet_min_pt"]) < 10 - 1e-6:
                raise ValueError(
                    "An EW hard jet falls below the defined generation boundary"
                )
            hard["loose_fiducial"] = (
                (transverse.min(1) > 6) & (abs(eta).max(1) < 3) & pairs
            )
            ma.append(tagged(s["mass"], len(meta)))
            ob.append(tagged(s["observables"], len(meta)))
            ha.append(tagged(hard, len(meta)))
        meta.append(
            dict(case=name, **parsed, normalization=norm, reconstruction=receipt)
        )
    if not meta:
        raise ValueError("No completed EW samples")
    np.savez_compressed(
        dest,
        metadata=json.dumps(meta, separators=(",", ":")),
        mass=np.concatenate(ma),
        observables=np.concatenate(ob),
        hard=np.concatenate(ha),
    )


def cells(rows, weights, var, edges):
    nb = len(edges) - 1
    bins = np.searchsorted(edges, rows[var], side="right") - 1
    if np.any((bins < 0) | (bins >= nb)):
        raise ValueError("Selected observable overflow")
    source = (np.asarray(rows["case"], dtype=np.int64) << 32) + rows["source"].astype(
        np.int64
    )
    keys, ix = np.unique(source, return_inverse=True)
    col = rows["flavour"].astype(int) * nb + bins
    mat = coo_matrix((weights, (ix, col)), shape=(len(keys), 3 * nb)).tocsr()
    rate = np.asarray(mat.sum(axis=0)).ravel()
    cov = (mat.T @ mat).tocoo()
    return dict(
        rates_fb=[[int(k), float(rate[k])] for k in np.flatnonzero(rate)],
        source_covariance_fb2=sorted(
            [int(i), int(j), v]
            for i, j, v in zip(cov.row, cov.col, cov.data)
            if i <= j and v
        ),
    )


def counts(rows, w):
    if not len(w):
        return dict(
            candidate_sources=0,
            selected_fb=0.0,
            source_mc_se_fb=0.0,
            effective_events=0.0,
            largest_weight_fraction=None,
        )
    key = (rows["case"].astype(np.int64) << 32) + rows["source"].astype(np.int64)
    _, idx = np.unique(key, return_inverse=True)
    values = np.bincount(idx, weights=w)
    sq = values @ values
    total = values.sum()
    return dict(
        candidate_sources=len(values),
        selected_fb=total,
        source_mc_se_fb=float(np.sqrt(sq)),
        effective_events=total**2 / sq if sq else 0.0,
        largest_weight_fraction=float(values.max() / total) if total else None,
    )


def project(packet, five, mass_obs, out, obs_out):
    with np.load(packet) as inp:
        meta = json.loads(str(inp["metadata"]))
        mass = inp["mass"]
        obs = inp["observables"]
        hard = inp["hard"]
    scopes = {tuple(r["truth_window_gev"]) for r in meta}
    must = {(90, 115), (115, 135), (135, 160), (160, 185)}
    if not must <= scopes:
        raise ValueError("Missing one of the four central mass bands")
    if any(a[1] != b[0] for a, b in zip(sorted(scopes), sorted(scopes)[1:])):
        raise ValueError("Disjoint truth coverage failed")
    bands = defaultdict(list)
    sampleids = defaultdict(list)
    for i, r in enumerate(meta):
        f = r["reconstructed_target"]
        bands[(f, *r["truth_window_gev"])].append(i)
        sampleids["ew4ljj_" + f].append(i)
    if set(sampleids) != set(NAMES):
        raise ValueError("Missing a physical flavour")
    factors = np.zeros(len(meta))
    for name, ids in sampleids.items():
        for lo, hi in scopes:
            group = bands[(name.removeprefix("ew4ljj_"), lo, hi)]
            if not group:
                raise ValueError("Different flavour coverage")
            gen = np.array(
                [meta[x]["reconstruction"]["generated"] for x in group], float
            )
            for i, w in zip(group, gen / gen.sum()):
                factors[i] = w
    if np.any(factors <= 0):
        raise ValueError("Unassigned importance proposal")
    mass_weight = mass["rate_fb"] * factors[mass["case"]]
    obs_weight = obs["rate_fb"] * factors[obs["case"]]
    hard_weight = hard["rate_fb"] * factors[hard["case"]]
    fixed = json.loads(five.read_text())
    pre = json.loads(mass_obs.read_text())
    if sorted(fixed["pending_samples"]) != sorted(NAMES):
        from package import aggregate

        fixed = aggregate(
            [r for r in fixed["prompt_samples"] if r["generation"]["name"] not in NAMES]
            + fixed["control_samples"]
        )
    if sorted(fixed["pending_samples"]) != sorted(NAMES):
        raise ValueError("Expected canonical five-prompt base")
    pre["samples"] = [s for s in pre["samples"] if s["name"] not in NAMES]
    new = []
    nuis = {}
    edges = np.arange(100.0, 170.5, 0.5)
    for name, ids in sampleids.items():
        use = np.isin(mass["case"], ids)
        o = np.isin(obs["case"], ids)
        h = np.isin(hard["case"], ids)
        row = cells(mass[use], mass_weight[use], "mass", edges)
        row["windows"] = {}
        row["importance_strata"] = []
        for lo, hi in WINDOWS:
            take = use & (mass["mass"] >= lo) & (mass["mass"] < hi)
            row["windows"][f"{lo}-{hi}"] = counts(mass[take], mass_weight[take])
        for i in ids:
            r = meta[i]
            n = r["normalization"]
            use_i = mass["case"] == i
            hh = hard[hard["case"] == i]
            truth = dict(zip(hh["source"].tolist(), hh["truth_mass"].tolist()))
            true = np.asarray([truth[s] for s in mass[use_i]["source"]])
            d = nuis.setdefault(
                n["id"],
                dict(id=n["id"], relative_mc_se=n["relative_mc_se"], derivatives_fb={}),
            )
            v = cells(mass[use_i], mass_weight[use_i], "mass", edges)["rates_fb"]
            d["derivatives_fb"][name] = [
                [k, value * n["relative_mc_se"]] for k, value in v
            ]
            migration = {}
            for lo, hi in WINDOWS:
                cut = (mass[use_i]["mass"] >= lo) & (mass[use_i]["mass"] < hi)
                outside = cut & ((true < lo) | (true >= hi))
                migration[f"{lo}-{hi}"] = {
                    "all_reconstructed": counts(
                        mass[use_i][cut], mass_weight[use_i][cut]
                    ),
                    "truth_outside_same_interval": counts(
                        mass[use_i][outside], mass_weight[use_i][outside]
                    ),
                    "individual_seed_unaveraged": counts(
                        mass[use_i][cut], mass["rate_fb"][use_i][cut]
                    ),
                }
            row["importance_strata"].append(
                dict(
                    case=r["case"],
                    truth_range=r["truth_window_gev"],
                    proposal_seed_offset=r["independent_seed_offset"],
                    normalization_weight=factors[i],
                    inclusive_hard_rate_fb=float(hard_weight[hard["case"]==i].sum()),
                    inclusive_hard_mc_se_fb=float(np.linalg.norm(hard_weight[hard["case"]==i])),
                    hard_normalization_id=n["id"],
                    truth_to_reconstructed=migration,
                    generated=receipt_count(r),
                    showered=r["reconstruction"]["showered"],
                    hard_input_sha256=r["reconstruction"]["hard_input_sha256"],
                )
            )
        truth = (
            h
            & hard["loose_fiducial"]
            & (hard["truth_mass"] >= 116)
            & (hard["truth_mass"] < 134)
        )
        row["loose_fixed_order_check_116_134"] = counts(hard[truth], hard_weight[truth])
        row.update(
            estimator="full_matrix_element_importance",
            generation=dict(
                name=name,
                generated=int(h.sum()),
                cross_section_pb=hard_weight[h].sum() / 1000,
                source_sha256=hashlib.sha256(
                    "|".join(
                        meta[i]["reconstruction"]["hard_input_sha256"] for i in ids
                    ).encode()
                ).hexdigest(),
                weight_convention="Each source already has a physical fb weight from its MG proposal times the exact spin-summed target/proposal matrix-element ratio and inverse sampling fraction",
            ),
            shared_source_convention="4e/4mu receive disjoint even/odd hard-source IDs within each same-flavour proposal; all detector outcomes from one collision are grouped.",
        )
        new.append(row)
        pre["samples"].append(
            dict(
                name=name,
                category="extra_prompt",
                estimator="full_matrix_element_importance",
                events=int(len({(x["case"], x["source"]) for x in obs[o]})),
                observables={
                    key: cells(
                        obs[o], obs_weight[o], var, np.asarray(pre["edges_gev"][key])
                    )
                    for key, var in (("z2_gev", "z2"), ("softest_pt_gev", "softest_pt"))
                },
            )
        )
    hardkeys = dict(
        zip(
            zip(hard["case"].tolist(), hard["source"].tolist()),
            hard["jet_min_pt"].tolist(),
        )
    )
    jets = np.array([hardkeys[int(v["case"]), int(v["source"])] for v in mass])
    thresholds = {}
    cut_shapes={}
    for name, ids in [("all_ew", list(range(len(meta)))), *sampleids.items()]:
        proc = np.isin(mass["case"], ids)
        cut_shapes[name]={}
        for cut in (10,15,20):
            passed=proc&(jets>=cut-1e-7)
            cut_shapes[name][str(cut)]=cells(mass[passed],mass_weight[passed],"mass",edges)
        vals = {}
        for lo, hi in WINDOWS:
            region = proc & (mass["mass"] >= lo) & (mass["mass"] < hi)
            nominal = counts(mass[region], mass_weight[region])
            rate = nominal["selected_fb"]
            outstats = {}
            for cut in (10, 15, 20):
                mask = region & (jets >= cut - 1e-7)
                result = counts(mass[mask], mass_weight[mask])
                frac = result["selected_fb"] / rate if rate else None
                vp = result["source_mc_se_fb"] ** 2
                vn = nominal["source_mc_se_fb"] ** 2
                result["fraction_of_10gev"] = frac
                result["fraction_mc_se"] = (
                    max(0.0, vp * (1 - 2 * frac) + vn * frac**2) ** 0.5 / rate
                    if rate
                    else None
                )
                outstats[str(cut)] = result
            vals[f"{lo}-{hi}"] = outstats
        thresholds[name] = vals
    fixed["both_hard_jets_pt_thresholds_gev"] = thresholds
    fixed["hard_jet_pt_spectra"]=cut_shapes
    fixed["jet_domain"] = (
        "Both original hard jet partons have pT above 10 GeV and |eta|<5, with deltaR_jj>0.4. Sub-10 GeV phase space, bottom jets and initial photons are outside the generation definition."
    )
    fixed["prompt_samples"].extend(new)
    fixed["pending_samples"] = []
    fixed["scope"] = "full_madgraph_ew_importance"
    fixed["shared_normalizations"] = sorted(nuis.values(), key=lambda d: d["id"])
    fixed["generated_ew_truth_m4l_gev"] = [
        min(b[0] for b in scopes),
        max(b[1] for b in scopes),
    ]
    fixed["weighted_source_packet_sha256"] = hashlib.sha256(
        packet.read_bytes()
    ).hexdigest()
    fixed["ew_detector"] = (
        "All six outgoing hard four-vectors and reversible input weight IDs matched in the Herwig archive. The EW target leading-colour probability is used for shower colour assignment; the exact colour-interfering and helicity-summed hard matrix element normalises each event."
    )
    fixed["ew_far_migration"] = (
        "Migrations from below or above the declared generated mass interval are unmeasured; per-stratum migration to each reported reconstructed window is included separately."
    )
    for key, val in fixed["summary"].items():
        val["five_unweighted_prompt_simultaneous95_upper_fb"] = val.pop(
            "prompt_simultaneous95_upper_fb"
        )
        for row in new:
            val["processes"][row["generation"]["name"]] = dict(
                row["windows"][key], candidate_upper_fb=None
            )
        val["prompt_sum_fb"] += sum(r["windows"][key]["selected_fb"] for r in new)
        val["prompt_source_mc_se_fb"] = (
            val["prompt_source_mc_se_fb"] ** 2
            + sum(r["windows"][key]["source_mc_se_fb"] ** 2 for r in new)
        ) ** 0.5
        val["weighted_EW_upper"] = (
            "Finite importance-weight moments do not supply a distribution-free binomial upper limit."
        )
    pre["scope"] = "full_madgraph_ew_importance"
    jsonout(out, fixed)
    jsonout(obs_out, pre)


def receipt_count(meta):
    return meta["reconstruction"]["generated"]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    c = p.add_subparsers(dest="mode", required=True)
    for action, keys in [
        ("pack", ("inputs", "results", "packet")),
        ("replay", ("packet", "five_prompt", "observables", "output", "obs_output")),
    ]:
        sub = c.add_parser(action)
        for k in keys:
            sub.add_argument(k, type=Path)
        if action=="pack":
            sub.add_argument("--also",nargs=2,type=Path,action="append",default=[],
                             metavar=("INPUTS","RESULTS"))
    a = p.parse_args()
    if a.mode == "pack":
        pack(a.inputs, a.results, a.packet, a.also)
    else:
        project(a.packet, a.five_prompt, a.observables, a.output, a.obs_output)
