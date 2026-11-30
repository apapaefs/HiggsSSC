"""Compare direct MadEvent integration and matrix-element importance sampling on loose truth cuts."""

import argparse
import json
import math
from pathlib import Path

from ew_fiducial import plan


def direct_rows(work, stage):
    rows = {}
    for i, flavour in enumerate(("mixed", "4e")):
        (native,) = (work / flavour / "SubProcesses").glob("P*")
        strata = plan(native, stage.get("selection_seed", stage["seed"]) + 983 * i, 16)
        channels = []
        for index, group in enumerate(strata):
            n = min(len(group), stage["rank"])
            inclusion = n / len(group)
            for channel, _ in group[:n]:
                path = native / f"G{channel}"
                audit = json.loads((path / "audit.json").read_text())
                results = (path / "results.dat").read_text().splitlines()[0].split()
                channels.append(
                    dict(
                        chart=channel,
                        stratum=index,
                        inclusion_probability=inclusion,
                        rate_fb=audit["cross_section_fb"] / inclusion,
                        integration_se_fb=audit["integration_se_fb"] / inclusion,
                        points_evaluated=int(results[3]),
                        primary_unweighted_events=int(results[4]),
                        unweighted_events=int(results[6]),
                    )
                )
        total = sum(c["rate_fb"] for c in channels)
        if not math.isclose(total, stage[flavour]["cross_section_fb"], rel_tol=1e-11):
            raise ValueError(f"Mismatch in stratum reconstruction for {flavour}")
        largest = max(channels, key=lambda c: c["rate_fb"])
        largest_error = max(channels, key=lambda c: c["integration_se_fb"])
        error = math.hypot(*(c["integration_se_fb"] for c in channels))
        if not math.isclose(error, stage[flavour]["integration_se_fb"], rel_tol=1e-11):
            raise ValueError(f"Mismatch in integration errors for {flavour}")
        rows[flavour] = dict(
            stage[flavour],
            charts=channels,
            positive_charts=sum(c["rate_fb"] > 0 for c in channels),
            zero_charts=sum(c["rate_fb"] == 0 for c in channels),
            negative_charts=sum(c["rate_fb"] < 0 for c in channels),
            rate_effective_charts=total**2 / sum(c["rate_fb"] ** 2 for c in channels),
            largest_chart=largest["chart"],
            largest_rate_fraction=largest["rate_fb"] / total,
            largest_error_chart=largest_error["chart"],
            largest_integration_variance_fraction=(
                largest_error["integration_se_fb"] / error
            )
            ** 2,
        )
    return dict({k: v for k, v in stage.items() if k not in rows}, **rows)


def combine(main, repeat, weighted):
    stages = []
    for label, work in (("main", main), ("higher_points_same_charts", repeat)):
        stages.extend(
            dict(grid=label, **direct_rows(work, json.loads(p.read_text())))
            for p in sorted(
                work.glob("stage-*.json"), key=lambda p: int(p.stem.split("-")[-1])
            )
        )
    if not stages:
        raise ValueError("No completed direct integration stage")
    target = {
        r["generation"]["name"]: r["loose_fixed_order_check_116_134"]
        for r in weighted["prompt_samples"]
        if "importance_strata" in r
    }
    if len(target) != 3:
        raise ValueError("All weighted decay flavours are required")
    return dict(
        hard_fiducial="116–134 GeV, pTl>6 GeV, |eta_l|<3, larger OSSF mass 60–110 GeV, smaller OSSF mass >6 GeV, nominal 10 GeV jet generation",
        direct=stages,
        importance=target,
        importance_sum_fb=sum(r["selected_fb"] for r in target.values()),
        importance_source_mc_se_fb=math.hypot(
            *(r["source_mc_se_fb"] for r in target.values())
        ),
        model="Both calculations use SM, unitary gauge, fixed widths, nn23lo1 and light quarks at 40 TeV. Each native scale uses dynamical_scale_choice=-1. The importance estimate uses the scalar proposal PDF scale. The direct PDF scale follows its continuum clustering.",
        chart_convention="Each native integration chart partitions a sum over external parton flavours. Integral shares and effective chart counts refer to the phase-space maps. A chart identifier does not identify one external partonic subprocess.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("main", "higher_points", "weighted", "output"):
        parser.add_argument(name, type=Path)
    a = parser.parse_args()
    result = combine(a.main, a.higher_points, json.loads(a.weighted.read_text()))
    a.output.write_text(
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    )
