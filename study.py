"""Same-draw blood association from centered cross-products and GPL11532."""
import gzip
import json
import math
from statistics import NormalDist

import numpy as np


# Symbol, Gene ID, frozen transcript cluster. First three form the neutrophil panel.
MARKERS = (
    ("CEACAM3", "1084", "8029107"), ("CXCR2", "3579", "8048227"),
    ("CYP4F3", "4051", "8026456"), ("CD3D", "915", "7952056"),
    ("CD3G", "917", "7944185"), ("CD79A", "973", "8029136"),
    ("MS4A1", "931", "7940287"), ("NCR1", "9437", "8031387"),
    ("SH2D1B", "117157", "7921900"),
)
VARIABLES = ["age", "female", *(m[0] for m in MARKERS),
             "log2_neutrophil_fraction", "log2_lymphocyte_fraction"]


def require(ok, why):
    if not ok:
        raise ValueError(why)


def verify_mapping(lines):
    expected = {(gene, gid): cluster for gene, gid, cluster in MARKERS}
    found = {}
    headers = 0
    for line in lines:
        fields = line.rstrip("\r\n").split("\t", 4)
        if fields[:4] == ["ID", "Gene title", "Gene symbol", "Gene ID"]:
            headers += 1
        elif len(fields) >= 4 and tuple(fields[2:4]) in expected:
            key = tuple(fields[2:4])
            require(key not in found, "Ambiguous gene mapping")
            found[key] = fields[0]
    require(headers == 1 and found == expected, "Check GPL11532 markers")
    return len(found)


def adjusted_correlations(gram):
    """Apply panel weights, then project out age, sex and neutrophil score."""
    g = np.asarray(gram, dtype=float)
    require(g.shape == (13, 13) and np.isfinite(g).all() and np.array_equal(g, g.T),
            "Invalid centered cross-products")
    require(np.linalg.eigvalsh(g)[0] > 0, "Expected full-rank centered inputs")
    weights = np.zeros((13, 7))
    weights[0, 0] = weights[1, 1] = 1.0
    weights[2:5, 2] = 1 / 3
    weights[5:11, 3] = 1 / 6
    weights[11, 4] = weights[12, 5] = 1
    weights[:, 6] = weights[:, 4] - weights[:, 5]
    score = weights.T @ g @ weights
    controls, cross = score[:3, :3], score[:3, 3:]
    residual = score[3:, 3:] - cross.T @ np.linalg.solve(controls, cross)
    require((residual.diagonal() > 0).all(), "Nonpositive residual variances")
    r = residual[0, 1:] / np.sqrt(residual[0, 0] * residual.diagonal()[1:])
    require(np.all(np.abs(r) < 1), "Degenerate residual correlations")
    return tuple(map(float, r))


def estimate(data, enrolled):
    require(data["variables"] == VARIABLES, "Input variables changed or reordered")
    total, excluded = data["enrolled"], data["age_top_coded"]
    require(type(total) is int and type(excluded) is int and total == enrolled
            and 0 <= excluded < total - 6, "Invalid cohort accounting")
    n = total - excluded
    rn, rl, r = adjusted_correlations(data["centered_cross_products"])
    theta = -r
    half = NormalDist().inv_cdf(.975) / math.sqrt(n - 6)
    lo, hi = (math.tanh(math.atanh(theta) + d) for d in (-half, half))
    return dict(enrolled=total, age_top_coded=excluded, n=n, adjusted_r=r,
                r_low=-hi, r_high=-lo, theta=theta, theta_low=lo, theta_high=hi,
                partial_r_squared=r ** 2,
                threshold="cleared" if lo > .10 else "below" if hi < .10 else "uncertain",
                log_neutrophil_r=rn, log_lymphocyte_r=rl)


def decision(a, b):
    if min(a["n"], b["n"]) < 127:
        return "Inconclusive"
    if min(a["theta_low"], b["theta_low"]) > .10:
        return "Supported"
    if min(a["theta_high"], b["theta_high"]) < .10:
        return "Weakened"
    return "Inconclusive"


def run(files, progress):
    progress(0, "Checking gene symbols, Gene IDs and transcript clusters")
    with gzip.open(files["GPL11532.annot.gz"], "rt", encoding="latin-1") as stream:
        results = {"mapped_markers": verify_mapping(stream)}
    for i, (site, enrolled) in enumerate([("austin", 138), ("vancouver", 197)]):
        progress(.4 + .25 * i, f"Estimating adjusted associations in {site.title()}")
        data = json.loads(files[site + ".json"].read_text(encoding="utf8"))
        results[site] = estimate(data, enrolled)
    results["decision"] = decision(results["austin"], results["vancouver"])
    progress(1, "Checked both signed confidence bounds and sample floors")
    return results
