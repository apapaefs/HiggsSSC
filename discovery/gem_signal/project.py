"""Calculate a 125 GeV diphoton signal update with the 1993 GEM background held fixed."""
import argparse
import csv
import json
import math
from pathlib import Path
import tarfile

import numpy as np
from scipy.special import gammaincinv
from scipy.stats import norm, poisson

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
CORE = ("gg_h", "vbf_h", "bb_h")
ASSOCIATED = ("wp_h", "wm_h", "z_h", "gg_z_h", "tt_h")
PEAK_FRACTION = .955  # GEM Eq. 9
DESIGN_MONTHS_PER_FB = 1.2


def reach(signal, background):
    """GEM Eq. 9 and the first exact one-sided counting-test median."""
    gem = 25 * background / signal**2
    # For each integer threshold k, the first 50% power occurs at this L.
    # At larger L the null tail at the same k increases monotonically.
    counts = np.arange(1, math.ceil(2 * (signal + background) * gem) + 2)
    luminosities = gammaincinv(counts, .5) / (signal + background)
    tail = poisson.sf(counts - 1, background * luminosities)
    idx = np.flatnonzero(tail <= norm.sf(5.))[0]
    exact = float(luminosities[idx])
    return dict(signal_window_fb=signal, background_window_fb=background,
                gem_z_at_10=signal * math.sqrt(10 / background), gem_fb_inv=gem,
                gem_design_months=gem * DESIGN_MONTHS_PER_FB,
                exact_median_fb_inv=exact, exact_design_months=exact * DESIGN_MONTHS_PER_FB,
                exact_critical_count=int(counts[idx]), null_tail=float(tail[idx]))


def project():
    def read(name):
        return json.loads((HERE / "inputs" / name).read_text())
    modes = read("mode_rates.json")["modes"]
    ggf = read("ggf_kinematics.json")
    shapes = read("hard_acceptance.json")
    with tarfile.open(DATA / "spectra.tar.gz") as tar:
        norm_record = json.load(tar.extractfile("records/ihixs_normalization.json"))
    br = norm_record["weight_scale"]
    if br != ggf["br"] or norm_record["cross_section_pb"] != ggf["inclusive_production_pb"]:
        raise ValueError("The generated photon sample and the normalization record differ")
    rates = {mode: row["cross_section_pb"] for mode, row in modes.items()}
    rates["gg_h"] = norm_record["cross_section_pb"]
    rates["bb_h"] = 2.77  # CERN Higgs Cross Section Working Group, 40 TeV, five-flavour NNLO
    with (DATA / "gem-table18.csv").open() as stream:
        anchors = list(csv.DictReader(stream))
    if [float(row["mass_gev"]) for row in anchors] != [120., 140.]:
        raise ValueError("Unexpected GEM anchor masses")

    def interpolate(low, high):
        return .75 * low + .25 * high  # 125 GeV between 120 and 140 GeV
    def table18(column):
        return interpolate(*(float(row[column]) for row in anchors))

    width = .5 * (.84 + .86)  # Table 6 at 120 and 130 GeV
    density = table18("background_fb_per_gev")
    b = 4 * width * density
    inclusive_old = interpolate(291, 255)  # Table 12, already corrected
    before_angle_old = interpolate(96, 88)
    after_angle_old = table18("accepted_signal_fb")
    old_pre = before_angle_old / inclusive_old
    old_post = after_angle_old / inclusive_old
    pre, post = {}, {}
    for mode in rates:
        shape = shapes["gg_h" if mode == "bb_h" else mode]
        pre[mode] = shape["preangular_cracks"]
        post[mode] = shape["acceptance_cracks"]
    # Normalize the geometric acceptances before the angular cut to GEM's
    # aggregate object and isolation efficiency for the reference mixture.
    production = sum(rates[m] for m in CORE)
    detector = old_pre * production / sum(rates[m] * pre[m] for m in CORE)
    gg_angle = ggf["angles"]["collins_soper"]["angular"]["efficiency"]
    angle_correction = gg_angle / (post["gg_h"] / pre["gg_h"])
    acceptance = {m: detector * angle_correction * post[m] for m in rates}
    window = {m: 1000 * br * rates[m] * acceptance[m] * PEAK_FRACTION for m in rates}
    signal = sum(window[m] for m in CORE)
    scenarios = {
        "historical": reach(after_angle_old * PEAK_FRACTION, b),
        "modern_rates_historical_acceptance": reach(1000 * br * production * old_post * PEAK_FRACTION, b),
        "modern_rates_and_kinematics": reach(signal, b),
        "with_associated_production": reach(signal + sum(window[m] for m in ASSOCIATED), b),
        "ggf_only_direct_reconstruction": reach(ggf["angles"]["collins_soper"]["window"]["rate_fb"], b),
    }
    variations = {}
    for axis in ("boosted_plus_beam", "boosted_minus_beam"):
        # Vary the measured ggF angular correction, keeping mode ratios fixed.
        relative = ggf["angles"][axis]["angular"]["efficiency"] / gg_angle
        variations[axis] = reach(signal * relative, b)
    uncertainties = norm_record["ihixs"]["uncertainties"]
    for name, delta in [("ggf_scale_up", uncertainties["scale_up_pb"]),
                        ("ggf_scale_down", -uncertainties["scale_down_pb"])]:
        variations[name] = reach(signal + delta / rates["gg_h"] * window["gg_h"], b)
    variations["omit_direct_bbH_yield"] = reach(signal - window["bb_h"], b)

    checks = {}
    for row in anchors:
        mass = row["mass_gev"]
        reference = reach(float(row["accepted_signal_fb"]) * PEAK_FRACTION,
                          4 * float(row["resolution_gev"]) * float(row["background_fb_per_gev"]))
        checks[mass] = dict(gem_published_z=float(row["diphoton_significance"]),
                            z_from_rounded_yields=reference["gem_z_at_10"])
    return dict(mass_gev=125, energy_tev=40, historical_peak_width_gev=width,
                mass_window_gev=[125 - 2 * width, 125 + 2 * width], background_fb_per_gev=density,
                historical_inclusive_fb=inclusive_old, historical_preangular_fb=before_angle_old,
                historical_postangular_fb=after_angle_old, historical_acceptance_preangle=old_pre,
                historical_acceptance_postangle=old_post, peak_fraction=PEAK_FRACTION, br=br,
                core_modes=list(CORE), associated_modes=list(ASSOCIATED), calibration=detector,
                angular_correction=angle_correction, anchor_checks=checks,
                modes={m: dict(production_pb=rates[m], acceptance_before_window=acceptance[m],
                               signal_window_fb=window[m]) for m in rates},
                scenarios=scenarios, individual_variations=variations)


def plot_reach(result, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7.5, 4.4), layout="constrained")
    luminosity = np.linspace(0., 5., 501)
    scenarios = result["scenarios"]
    for key, label, color, linestyle in (
        ("historical", "1993 GEM inputs at 125 GeV", "#526174", "-"),
        ("modern_rates_historical_acceptance", "Updated signal rates", "#b26300", "--"),
        ("modern_rates_and_kinematics", "Updated signal rates and kinematics", "#007a78", "-"),
    ):
        row = scenarios[key]
        ax.plot(luminosity, row["signal_window_fb"] * np.sqrt(luminosity / row["background_window_fb"]),
                label=label, color=color, ls=linestyle, lw=2.2)
        ax.plot(row["gem_fb_inv"], 5, "o", ms=5, color=color, zorder=4)
    ax.axhline(5, ls=":", color="#5a5a5a", lw=1.2)
    ax.set(xlim=(0, 5), ylim=(0, 13), xlabel=r"Integrated luminosity [fb$^{-1}$]",
           ylabel=r"GEM counting significance, $S/\sqrt{B}$", yticks=[0, 2.5, 5, 7.5, 10, 12.5])
    months = ax.secondary_xaxis("top", functions=(lambda x: x * DESIGN_MONTHS_PER_FB,
                                                   lambda x: x / DESIGN_MONTHS_PER_FB))
    months.set_xlabel(r"Months at 10 fb$^{-1}$ per year")
    ax.legend(loc="upper left", frameon=False, fontsize=9)
    ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--plot", type=Path, help="Write the GEM counting significance figure")
    args = parser.parse_args()
    result = project()
    output = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.plot:
        plot_reach(result, args.plot)
    if args.output:
        args.output.write_text(output)
    else:
        print(output, end="")
