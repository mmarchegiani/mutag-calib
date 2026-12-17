#!/usr/bin/env python
"""Shape comparison of the HH->4b signal and of the MC templates, in all the categories.

Two sets of plots are produced, each in its own subfolder of the output directory:
- signal_vs_proxy/     : signal vs the b+bb MC proxy;
- signal_vs_templates/ : signal vs all the MC templates of the fit (b+bb, c+cc, light).

Input: the output of configs/signal_proxy/fit_templates_HHbbbb_2024_signal_proxy.py.

The plots are produced with the `Shape` class of pocket_coffea.utils.plot_utils (`plot_comparison`):
the shapes are normalised to unit area and the ratio to the signal is shown in the lower panel.
On top of the categories stored in the output, the pass+fail region of each (msd, pt) bin ("<bin>-passfail"),
which does not depend on the WP, is plotted.

Example:
    python plot_signal_proxy_shape_comparison.py fit_templates_signal_proxy/output_all.coffea -o plots_shape_comparison --year 2024
"""
import os
import argparse
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import hist
import mplhep as hep
hep.style.use("CMS")
from omegaconf import OmegaConf
from coffea.util import load

from pocket_coffea.parameters.defaults import get_default_parameters
from pocket_coffea.utils.plot_utils import Shape

from mutag_calib.utils.signal_proxy import classify_samples, effective_entries

COM = 13.6  # TeV, Run 3
MIN_NEFF = 50  # Shapes with less effective MC entries are not used to set the y range
SIGNAL, PROXY = "signal", "proxy"
SIGNAL_LABEL = r"HH$\rightarrow$4b signal"
# For each mode: the shapes compared to the signal, as {name: (flavour group of classify_samples, legend label,
# short label, color)}, and the label of the ratio panel. The colors are taken from the CMS palette.
MODES = {
    "signal_vs_proxy": {
        "shapes": {PROXY: ("b", "Proxy: b+bb MC", "Proxy", "#5790fc")},
        "ratio_label": "Proxy / Signal",
    },
    "signal_vs_templates": {
        "shapes": {
            "b_bb": ("b", "b+bb", "b+bb", "#5790fc"),
            "c_cc": ("c", "c+cc", "c+cc", "#f89c20"),
            "light": ("light", "light", "light", "#964a8b"),
        },
        "ratio_label": "MC / Signal",
    },
}


def get_style(mode):
    """Plotting style of the Shape objects and short labels of the shapes for the given mode."""
    shapes = MODES[mode]["shapes"]
    style = {
        "labels_mc": {SIGNAL: SIGNAL_LABEL, **{k: v[1] for k, v in shapes.items()}},
        "colors_mc": {SIGNAL: "#e42536", **{k: v[3] for k, v in shapes.items()}},
        "order_mc": [SIGNAL, *shapes],
        "compare": {"ref": SIGNAL},
        "opts_mc": {"linewidth": 2},
    }
    short = {SIGNAL: "HH$\\rightarrow$4b", **{k: v[2] for k, v in shapes.items()}}
    return style, short


def with_passfail(h, parents):
    """Copy of the nominal histogram `h` with the additional categories '<bin>-passfail' (pass + fail).
    parents: {bin: parent category, to which '-pass' and '-fail' are appended}"""
    names = [ax.name for ax in h.axes]
    if "variation" in names:
        h = h[{"variation": "nominal"}]
    assert h.axes[0].name == "cat", f"Unexpected axes: {names}"
    cats = list(h.axes["cat"])
    new_cats = cats + [f"{p}-passfail" for p in parents]
    # The MC histograms need a "variation" axis in plot_utils
    hnew = hist.Hist(
        hist.axis.StrCategory(new_cats, name="cat", label="Category"),
        hist.axis.StrCategory(["nominal"], name="variation", label="Variation"),
        *h.axes[1:], storage=hist.storage.Weight(),
    )
    old, new = h.view(flow=True), hnew.view(flow=True)
    for field in ("value", "variance"):
        for i, cat in enumerate(new_cats):
            if cat in cats:
                new[field][i, 0] = old[field][cats.index(cat)]
            else:
                parent = parents[cat[: -len("-passfail")]]
                new[field][i, 0] = old[field][cats.index(f"{parent}-pass")] + old[field][cats.index(f"{parent}-fail")]
    return hnew


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input_file", help="Coffea output of configs/signal_proxy/fit_templates_HHbbbb_2024_signal_proxy.py")
    parser.add_argument("-o", "--output-dir", required=True)
    parser.add_argument("--year", default="2024")
    parser.add_argument("--variables", nargs="+", default=["FatJetGood_ptrel_leadmuon"], help="1D variables to plot")
    parser.add_argument("--proxy-samples", nargs="*", default=None,
                        help="(Sub)samples summed in the proxy of the signal_vs_proxy plots (default: all the b and bb MC subsamples, as in the datacards)")
    parser.add_argument("--modes", nargs="+", default=list(MODES), choices=list(MODES), help="Sets of plots to produce")
    parser.add_argument("--tagger", default="globalParT3_XbbVsQCD")
    parser.add_argument("--category-prefix", default="msd")
    parser.add_argument("-f", "--filter-category", default="", help="Substring that must be contained in the category name")
    parser.add_argument("--ratio-ylim", nargs=2, type=float, default=[0.0, 2.0])
    parser.add_argument("--index-file", default=None, help="index.php to copy in the output folders")
    args = parser.parse_args()

    output = load(args.input_file)
    metadata = output["datasets_metadata"]["by_dataset"]

    for mode, variable in [(m, v) for m in args.modes for v in args.variables]:
        style, short_labels = get_style(mode)
        style_cfg = OmegaConf.merge(get_default_parameters()["plotting_style"], OmegaConf.create(style))
        hvar = output["variables"][variable]
        groups = classify_samples(hvar.keys())
        samples_groups = {SIGNAL: list(groups["signal"])}
        for name, (flavour, *_) in MODES[mode]["shapes"].items():
            samples_groups[name] = list(args.proxy_samples) if (name == PROXY and args.proxy_samples) else list(groups[flavour])
        for name, samples in samples_groups.items():
            print(f"[{mode}][{variable}] {name}: {samples}")
        style_cfg["samples_groups"] = samples_groups
        all_samples = [s for samples in samples_groups.values() for s in samples]

        example = next(iter(hvar[groups["signal"][0]].values()))
        cats = list(example.axes["cat"])
        # The pass+fail region does not depend on the WP: one parent category per (msd, pt) bin
        parents = {}
        for c in sorted(cats):
            if c.startswith(args.category_prefix) and c.endswith("-pass") and c.replace("-pass", "-fail") in cats:
                parents.setdefault(c.split(f"_{args.tagger}")[0], c[: -len("-pass")])

        outdir = os.path.join(args.output_dir, mode, args.year, variable)
        os.makedirs(outdir, exist_ok=True)
        for log_y in (False, True):
            # A new dictionary for each Shape object, since the samples are grouped in place
            h_dict = {
                s: {d: with_passfail(h, parents) for d, h in hvar[s].items() if metadata[d]["year"] == args.year}
                for s in all_samples
            }
            shape = Shape(h_dict, metadata, f"{variable}_{args.year}", outdir, style_cfg,
                          density=True, log_y=log_y, toplabel=f"{args.year} ({COM} TeV)", year=args.year, verbose=0)
            edges = np.array(shape.style.opts_axes["xedges"])
            for cat in shape.categories:
                if args.filter_category not in cat or shape._is_empty(cat):
                    continue
                shape.define_figure(ratio=True)
                shape.plot_comparison(cat, ratio=True)
                # Unit-area shapes (same normalisation as in the ratio panel) for the y range and the summary
                stack = {h.name: h for h in shape._get_stacks(cat)["mc_nominal"]}
                dens, neff = {}, {}
                for name in style["order_mc"]:  # fixed order, independent of the yields
                    val = shape._merge_flow_bins(stack[name].values(flow=shape.style.flow))
                    dens[name] = val / (val.sum() * np.diff(edges))
                    neff[name] = effective_entries(stack[name].values(flow=True), stack[name].variances(flow=True))
                # The spikes of the templates with very low MC statistics do not drive the y range
                in_range = [d for k, d in dens.items() if neff[k] >= MIN_NEFF] or list(dens.values())
                if log_y:
                    positive = np.concatenate([d[d > 0] for d in in_range])
                    shape.ax.set_ylim(positive.min() * 0.5, positive.max() * 50)
                else:
                    shape.ax.set_ylim(0, 1.5 * max(d.max() for d in in_range))
                # Same order of the legend entries in all the plots (by default it depends on the yields)
                handles, labels = shape.ax.get_legend_handles_labels()
                by_name = dict(zip(labels, handles))  # the handles are labelled with the names of the shapes
                shape.ax.legend([by_name[k] for k in dens], [shape.style.labels_mc[k] for k in dens],
                                fontsize=shape.style.fontsize_legend, ncol=2, loc="upper right")
                shape.ax.set_ylabel("Normalized to unit area", fontsize=shape.style.fontsize)
                shape.rax.set_ylabel(MODES[mode]["ratio_label"], fontsize=shape.style.fontsize)
                shape.rax.yaxis.set_label_coords(-0.075, 0.5)
                shape.rax.set_ylim(*args.ratio_ylim)
                for t in list(shape.rax.texts):
                    t.remove()  # "Ref = ..." label, redundant with the y label
                centers = 0.5 * (edges[1:] + edges[:-1])
                means = {k: np.sum(d * np.diff(edges) * centers) for k, d in dens.items()}
                shape.ax.text(0.04, 0.80, cat.replace("_globalParT3", "\nglobalParT3"), fontsize=0.7 * shape.style.fontsize,
                              transform=shape.ax.transAxes, va="top")
                shape.ax.text(0.96, 0.78, "\n".join(f"mean ({short_labels[k]}) = {m:.2f} GeV" for k, m in means.items()),
                              fontsize=0.7 * shape.style.fontsize, transform=shape.ax.transAxes, va="top", ha="right")
                prefix = "logy_" if log_y else ""
                for ext in ("png", "pdf"):
                    shape.fig.savefig(os.path.join(outdir, f"{prefix}{variable}_{cat}.{ext}"), dpi=150, bbox_inches="tight")
                plt.close(shape.fig)
                if not log_y:
                    print(f"[{cat}] yields: " + ", ".join(f"{k} = {shape.nevents[k]:.1f}" for k in dens)
                          + "; neff: " + ", ".join(f"{k} = {n:.1f}" for k, n in neff.items())
                          + "; mean: " + ", ".join(f"{k} = {m:.2f}" for k, m in means.items()))
        print(f"{mode}: {variable} plots saved in {outdir}")

    if args.index_file:
        for root, _, _ in os.walk(args.output_dir):
            os.system(f"cp {args.index_file} {root}")


if __name__ == "__main__":
    main()
