"""Rebuild the numerical SSC four-lepton benchmark comparison and figure from compact inputs."""

import argparse
import csv
import json
import math
from scipy.stats import norm, poisson
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

FLAVOURS = ("4e", "4mu", "2e2mu")
GEM_WIDTHS = {140: (1.05, 1.59, 1.36), 150: (1.06, 1.62, 1.46), 160: (1.13, 1.73, 1.56)}
GEM_ACCEPTED = {140: (1.2, 0.81, 1.9), 150: (1.7, 1.1, 2.6), 160: (0.86, 0.56, 1.4)}
GEM_DENSITY = (0.025, 0.016, 0.038)


def integral(sample, cells):
    rate = sum(v for i, v in sample["rates_fb"] if i in cells)
    variance = sum(
        (1 if i == j else 2) * v
        for i, j, v in sample["source_covariance_fb2"]
        if i in cells and j in cells
    )
    return rate, variance


def load(base, name):
    return json.loads((base / name).read_text())


def compare(base):
    signal = {x["mass_gev"]: x for x in load(base, "sdc.json")}
    vbf = {x["mass_gev"]: x for x in load(base, "sdc-vbf.json")}
    prompt = load(base, "sdc-continuum.json")
    gem = {x["mass_gev"]: x for x in load(base, "gem-signal.json")}
    archive = (
        load(base, "archive-spectra.json")
        if (base / "archive-spectra.json").is_file()
        else None
    )
    rows = []

    def record(experiment, mass, quantity, model, reference, ours, error=None):
        rows.append(
            dict(
                experiment=experiment,
                mass_gev=mass,
                quantity=quantity,
                model=model,
                reference=reference,
                calculated=ours,
                ratio=ours / reference if reference and ours is not None else None,
                mc_se=error,
            )
        )

    for m in (120, 160):
        gg = signal[m]
        vb = vbf[m]
        frac = gg["width_corrected_born_ggf_4l_fb"] / (
            gg["width_corrected_born_ggf_4l_fb"] + 1000 * vb["vbf_lo_pb"] * vb["br_4l"]
        )
        eg = gg["efficiencies"]["four_fiducial_leptons"]["value"]
        ev = vb["fiducial_acceptance"]
        eff = frac * eg + (1 - frac) * ev
        record(
            "SDC",
            m,
            "four-lepton fiducial acceptance",
            "ggF+VBF hard events",
            {120: 0.17, 160: 0.42}[m],
            eff,
        )
    for m in (120, 130):
        gg = signal[m]
        vb = vbf[m]
        sg = gg["sdc_ggf_signal_events_10fb"]
        sv = vb["sdc_vbf_signal_events_10fb"]
        # Reused scalar decays induce covariance; sum the marginal errors as a conservative bound.
        record(
            "SDC",
            m,
            "signal events / 10 fb^-1",
            "ggF+VBF, parametrized ID, isolation and Gaussian window",
            gg["sdc_historical_signal_events_10fb"],
            sg + sv,
            gg["sdc_ggf_signal_mc_error"] + vb["sdc_vbf_signal_mc_error"],
        )
        selected = [
            x
            for s in prompt
            for x in s["selected_at_10fb"]
            if x["mass_gev"] == m and x["resolution_scale"] == 1
        ]
        record(
            "SDC",
            m,
            "background events / 10 fb^-1",
            "prompt qq/gg continuum vs historical total",
            gg["sdc_historical_background_events_10fb"],
            sum(x["expected_events"] for x in selected),
            math.sqrt(sum(x["mc_error_events"] ** 2 for x in selected)),
        )
        for extra_file, extra_label in (
            ("sdc-hf.json", "Zbb and dileptonic tt"),
            ("sdc-ttz.json", "ttZ"),
        ):
            if (base / extra_file).is_file():
                addition = [r for r in load(base, extra_file) if r["mass_gev"] == m]
                record(
                    "SDC",
                    m,
                    "reducible-background component / 10 fb^-1",
                    extra_label,
                    None,
                    sum(r["events_10fb"] for r in addition),
                    math.sqrt(sum(r["source_mc_error"] ** 2 for r in addition)),
                )
        if all((base / f).is_file() for f in ("sdc-hf.json", "sdc-ttz.json")):
            all_reducible = [
                r
                for f in ("sdc-hf.json", "sdc-ttz.json")
                for r in load(base, f)
                if r["mass_gev"] == m
            ]
            total = sum(r["expected_events"] for r in selected) + sum(
                r["events_10fb"] for r in all_reducible
            )
            variance = sum(r["mc_error_events"] ** 2 for r in selected) + sum(
                r["source_mc_error"] ** 2 for r in all_reducible
            )
            record(
                "SDC",
                m,
                "total background events / 10 fb^-1",
                "qq and gg neutral-current, Zbb, dileptonic tt and ttZ, SDC isolation factors",
                gg["sdc_historical_background_events_10fb"],
                total,
                math.sqrt(variance),
            )
    for m, sigma in GEM_WIDTHS.items():
        probabilities = []
        for width, density, accepted in zip(sigma, GEM_DENSITY, GEM_ACCEPTED[m]):
            background = 10 * 4 * width * density
            n = background + 10 * 0.955 * accepted
            lower = math.floor(n)
            frac = n - lower
            probabilities.append(
                (1 - frac) * poisson.sf(lower - 1, background)
                + frac * poisson.sf(lower, background)
            )
        combined = norm.isf(math.prod(probabilities))
        record(
            "GEM",
            m,
            "four-lepton significance / 10 fb^-1",
            "Table 22 rounded rates, Poisson tail interpolated by Eq. 10, product over flavours",
            {140: 11.0, 150: 13.0, 160: 8.1}[m],
            combined,
        )
    for m, ref in GEM_WIDTHS.items():
        if m not in gem:
            continue
        for j, f in enumerate(FLAVOURS):
            data = gem[m]["selected"][f]
            record(
                "GEM",
                m,
                f"{f} mass width [GeV]",
                "central 68% of ggF MC vs reported resolution",
                ref[j],
                data["central68_halfwidth_gev"],
                data["central68_mc_se_gev"],
            )
            record(
                "GEM",
                m,
                f"{f} accepted signal [fb]",
                "Born ggF shower vs historical signal",
                GEM_ACCEPTED[m][j],
                data["selected_ggf_fb"],
                data["source_mc_se_fb"],
            )
    for j, f in enumerate(FLAVOURS):
        if archive is None:
            record(
                "GEM",
                140,
                f"{f} continuum density [fb/GeV]",
                "Pending archive projection",
                GEM_DENSITY[j],
                None,
            )
            continue
        cells = {140 * j + k for k in range(70, 90)}  # 135 <= m4l < 145, 10 GeV bin
        comp = [
            integral(s, cells)
            for s in archive["samples"]
            if s["category"] == "irreducible"
        ]
        record(
            "GEM",
            140,
            f"{f} continuum density [fb/GeV]",
            "prompt qq/gg continuum vs historical total",
            GEM_DENSITY[j],
            sum(r for r, _ in comp) / 10,
            math.sqrt(sum(v for _, v in comp)) / 10,
        )
        if f == "4e":
            record(
                "GEM",
                140,
                "4e prompt neutral-current density [fb/GeV]",
                "qq and gg neutral-current vs GEM Table 21 ZZ",
                0.011,
                sum(r for r, _ in comp) / 10,
                math.sqrt(sum(v for _, v in comp)) / 10,
            )
    return rows


def make_plot(rows, base, out):
    g, v = (
        {x["mass_gev"]: x for x in load(base, n)} for n in ("sdc.json", "sdc-vbf.json")
    )
    markers = ["o", "s", "^"]
    colors = ["#166286", "#954021", "#28784c"]
    fig, axs = plt.subplots(1, 2, figsize=(8.1, 3.6), layout="constrained")
    ax = axs[0]
    masses = sorted(v)
    ax.plot(
        masses,
        [
            g[m]["sdc_ggf_signal_events_10fb"] + v[m]["sdc_vbf_signal_events_10fb"]
            for m in masses
        ],
        color=colors[0],
        marker="o",
        label="ggF + VBF, SDC selection",
    )
    ax.scatter(
        [120, 130],
        [3.6, 18],
        marker="s",
        facecolor="white",
        edgecolor="black",
        zorder=3,
        label="SDC, Fig. 3-18 and text",
    )
    ax.set(
        xlabel=r"$m_H$ [GeV]",
        ylabel=r"Expected signal events in $10$ fb$^{-1}$",
        title="SDC four-lepton signal",
    )
    ax.legend(frameon=False, fontsize=8)
    ax.set_ylim(bottom=0)
    ax = axs[1]
    gem = {r["mass_gev"]: r for r in load(base, "gem-signal.json")}
    for j, f in enumerate(FLAVOURS):
        label = ["4e", r"$4\mu$", r"$2e2\mu$"][j]
        masses = sorted(gem)
        ax.plot(
            masses,
            [gem[m]["selected"][f]["central68_halfwidth_gev"] for m in masses],
            color=colors[j],
            label=label,
        )
        historical = sorted(GEM_WIDTHS)
        ax.scatter(
            historical,
            [GEM_WIDTHS[m][j] for m in historical],
            marker=markers[j],
            facecolors="white",
            edgecolors=colors[j],
            zorder=3,
        )
    ax.set(
        xlabel=r"$m_H$ [GeV]",
        ylabel="Four-lepton mass width [GeV]",
        title="GEM response and published widths",
    )
    ax.legend(frameon=False, ncols=3, fontsize=8)
    ax.text(
        0.04,
        0.93,
        "Lines give the simulated central 68%\nSymbols show GEM Table 22",
        va="top",
        transform=ax.transAxes,
        fontsize=8,
    )
    for ax in axs:
        ax.tick_params(direction="in", top=True, right=True)
    fig.savefig(out / "benchmark.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    a = p.parse_args()
    a.output.mkdir(parents=True, exist_ok=True)
    rows = compare(a.inputs)
    with (a.output / "benchmarks.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    make_plot(rows, a.inputs, a.output)
