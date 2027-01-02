"""
STEP 3. All tables of the paper.

    python step3_analysis.py

Reads the metrics of step 2 (results/city_metrics.csv) and writes, in the folder results
  analysis_results.xlsx    one sheet per table of the paper
  local_coefficients.csv   the GWR coefficients and t-values of every city
  numbers.json             the same numbers as text

Order of the analysis, as in Section 3.4 of the paper
  1. Description     T1       metrics by HDI tier
  2. Association     T2, T3   Spearman correlation; two-way ANOVA of HDI tier and density group
  3. Level           T4, T5   variation within countries (CV) and between countries (ICC)
  4. Explanation     T6 - T9  OLS and multilevel model; GWR; comparison of the models
  5. Classification  T10      the 30 countries in a 2 x 2 matrix of grain and connectivity
The sheets checks, continents, countries, completeness, built_up, pearson and share_count_models hold additional checks.
They are not part of the paper.

The HDI values are not in this repository. Add the columns hdi and national_hdi to cities_300.csv first (see README.md).

Standard errors are clustered by country (t distribution, 29 df). HDI is split into the country mean ("country") and
the city's difference from it ("within").
"""
import json
import os
import sys
import warnings

import geopandas as gpd
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from esda import Moran
from libpysal.weights import KNN
from mgwr.gwr import GWR
from scipy import stats
from scipy.optimize import minimize_scalar
from scipy.cluster.hierarchy import fcluster, linkage
from statsmodels.stats.diagnostic import het_breuschpagan

from common import CENSUS_UNITS, HERE, METRICS_CSV, OUT

TIERS = ["High", "Medium", "Low"]
Y = ["ID", "NR", "DE", "AEL"]
YB = Y + ["IDB"]
NAME = {"ID": "Intersection density", "NR": "Network redundancy", "DE": "Dead-end ratio (%)",
        "AEL": "Average edge length", "IDB": "Intersection density (built-up)"}
COLUMNS = {"intersection_density": "ID", "network_redundancy": "NR", "dead_end_pct": "DE", "avg_street_length_m": "AEL",
           "intersection_density_built_up": "IDB", "pop_density": "PD", "hdi": "HDI", "hdi_tier": "tier"}
DEC = {"ID": 1, "NR": 2, "DE": 1, "AEL": 1, "IDB": 1, "HDI": 3, "PD": 0}
XZ = ["zHc", "zHw", "zPD"]
XNAME = {"zHc": "HDI (country mean)", "zHw": "HDI (within country)", "zPD": "Population density"}
CONTINENT = {
    "Europe": ["Germany", "Italy", "Spain", "Czech Republic", "Poland"],
    "South America": ["Chile", "Bolivia"], "North America": ["Nicaragua"],
    "Asia": ["Japan", "South Korea", "Saudi Arabia", "United Arab Emirates", "India", "Bangladesh", "Indonesia",
             "Philippines", "Vietnam", "Pakistan"],
}
CONTINENT = {c: k for k, v in CONTINENT.items() for c in v}  # every other country is in Africa

numbers, tables, sheets = {}, {}, {}


# ---------------------------------------------------------------- text of numbers
def f(x, d=2, sign=False):
    """A number as it is printed in the paper (true minus sign, thousands separator)."""
    if x is None or not np.isfinite(x):
        return "–"
    s = f"{x:+,.{d}f}" if sign else f"{x:,.{d}f}"
    if float(s.replace(",", "")) == 0:
        s = s.lstrip("+-")
    return s.replace("-", "−")


def pv(p):
    return "< .001" if p < 0.001 else f"{p:.3f}".lstrip("0") if p < 0.9995 else "1.000"


def pe(p):
    """p-value for running text: "p < .001" or "p = .012"."""
    return (("p " if p < 0.001 else "p = ") + pv(p)).replace(" ", "\u00a0")


# ---------------------------------------------------------------- models
def prepare(d):
    d = d.reset_index(drop=True).copy()
    d["Hc"] = d.groupby("country")["HDI"].transform("mean")
    d["Hw"] = d["HDI"] - d["Hc"]
    for a, b in [("Hc", "zHc"), ("Hw", "zHw"), ("PD", "zPD")]:
        d[b] = (d[a] - d[a].mean()) / d[a].std()
    d["g"] = pd.factorize(d["country"])[0]
    return d


def ols(d, y, xs=("zHc", "zHw", "zPD")):
    return smf.ols(f"{y} ~ {' + '.join(xs)}", d).fit(cov_type="cluster", cov_kwds={"groups": d["g"]}, use_t=True)


class RandomIntercept:
    """Multilevel model with a random intercept for country, fitted by REML.

    y is in standard deviations. p-values use t with 28 degrees of freedom for the country mean of HDI, which has only
    one value per country, and with n - 32 for the terms that vary among the cities of a country.
    """

    def __init__(self, d, y, xs):
        v = ((d[y] - d[y].mean()) / d[y].std()).values
        X = sm.add_constant(d[list(xs)].values.astype(float)) if xs else np.ones((len(d), 1))
        groups = [np.flatnonzero(d.g.values == g) for g in np.unique(d.g)]
        n, k = X.shape

        def fit(ratio):  # ratio = country variance / residual variance
            XX, Xy, yy, logdet = np.zeros((k, k)), np.zeros(k), 0.0, 0.0
            for ix in groups:
                A, b, w = X[ix], v[ix], ratio / (1 + len(ix) * ratio)
                sx, sy = A.sum(0), b.sum()
                XX += A.T @ A - w * np.outer(sx, sx)
                Xy += A.T @ b - w * sx * sy
                yy += b @ b - w * sy**2
                logdet += np.log1p(len(ix) * ratio)
            beta = np.linalg.solve(XX, Xy)
            s2 = (yy - beta @ Xy) / (n - k)
            return beta, s2, XX, (n - k) * np.log(s2) + logdet + np.linalg.slogdet(XX)[1]

        best = minimize_scalar(lambda q: fit(np.exp(q))[3], bounds=(-14, 7), method="bounded", options={"xatol": 1e-8})
        self.ratio = np.exp(best.x)
        beta, self.s2, XX, _ = fit(self.ratio)
        t = beta / np.sqrt(self.s2 * np.diag(np.linalg.inv(XX)))
        df = [len(groups) - 2 if x == "zHc" else n - len(groups) - 2 for x in ("c", *xs)]
        self.params = dict(zip(("c", *xs), beta))
        self.pvalues = dict(zip(("c", *xs), 2 * stats.t.sf(np.abs(t), df)))
        self.icc = self.ratio / (1 + self.ratio)


def mixed(d, y, xs=("zHc", "zHw", "zPD")):
    return RandomIntercept(d, y, xs)


def aicc(rss, n, tr):
    return n * np.log(rss / n) + n * np.log(2 * np.pi) + n * (n + tr) / (n - 2 - tr)


def mixed_fit(d, y):
    """R2 and AICc of the multilevel model, with the same AICc formula as the GWR (trace of the hat matrix)."""
    m = mixed(d, y)
    X = sm.add_constant(d[XZ].values)
    Z = pd.get_dummies(d["country"]).values.astype(float)
    V = np.eye(len(d)) + m.ratio * Z @ Z.T
    Vi = np.linalg.inv(V)
    P = X @ np.linalg.solve(X.T @ Vi @ X, X.T @ Vi)
    H = P + (np.eye(len(d)) - np.linalg.inv(V)) @ (np.eye(len(d)) - P)
    v = d[y].values
    e = v - H @ v
    return 1 - (e**2).sum() / ((v - v.mean()) ** 2).sum(), aicc((e**2).sum(), len(d), np.trace(H)), m


def great_circle(d):
    la, lo = np.radians(d["latitude"].values), np.radians(d["longitude"].values)
    h = np.sin((la[:, None] - la) / 2) ** 2 + np.cos(la[:, None]) * np.cos(la) * np.sin((lo[:, None] - lo) / 2) ** 2
    return 2 * 6371.009 * np.arcsin(np.sqrt(h.clip(0, 1)))


def sphere_weights(d, k=10):
    la, lo = np.radians(d["latitude"]), np.radians(d["longitude"])
    w = KNN.from_array(np.c_[np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], k=k)
    w.transform = "r"
    return w


def moran(x, w):
    np.random.seed(1)
    m = Moran(np.asarray(x).ravel(), w, permutations=999)
    return m.I, m.p_sim


# ---------------------------------------------------------------- tables
def table_1_to_5(d):
    rows = [["Components of Road Network Morphology"]]
    ms = lambda v, k, dd: f"{f(v.mean(), dd)} (±{f(v.std(), dd)})"
    for v in ["ID", "NR", "DE", "AEL", None, "HDI", "PD"]:
        if v is None:
            rows.append(["Explanatory Variable"])
            continue
        label = {"HDI": "HDI", "PD": "Pop. density (per km²)", "ID": "Intersection density (per km²)", "DE": "Dead-end ratio (% of nodes)", "AEL": "Average edge length (m)"}.get(v, NAME.get(v))
        rows.append([label] + [ms(d[d.tier == t][v], v, DEC[v]) for t in TIERS] + [ms(d[v], v, DEC[v])])
        for t in TIERS + ["All"]:
            s = d[v] if t == "All" else d[d.tier == t][v]
            numbers[f"m_{v}_{t[0]}"], numbers[f"sd_{v}_{t[0]}"], numbers[f"md_{v}_{t[0]}"] = f(s.mean(), DEC[v]), f(s.std(), DEC[v]), f(s.median(), DEC[v])
    tables["T1"] = rows

    v = ["HDI", "PD", "ID", "NR", "DE", "AEL"]
    label = ["HDI", "Pop density", "Intersection density", "Network redundancy", "Dead-end ratio", "Avg edge length"]
    rows = []
    for k, s in [("Overall", d)] + [(f"{t} HDI", d[d.tier == t]) for t in TIERS]:
        r = s[v].corr("spearman").values
        rows.append([k])
        for i in range(6):
            rows.append([label[i]] + [""] * i + [f(r[i, j]) for j in range(i, 6)])
        for i in range(6):
            for j in range(i + 1, 6):
                numbers[f"rho_{k[0]}_{v[i]}_{v[j]}"] = f(r[i, j])
    tables["T2"] = rows

    q = d["PD"].quantile([1 / 3, 2 / 3]).values
    d["dens"] = np.where(d.PD <= q[0], "L", np.where(d.PD <= q[1], "M", "H"))
    numbers["cut1"], numbers["cut2"] = f(q[0], 0), f(q[1], 0)
    numbers["PD_min"], numbers["PD_max"] = f(d.PD.min(), 0), f(d.PD.max(), 0)
    rows = []
    for y in Y:
        full = smf.ols(f"{y} ~ C(tier) * C(dens)", d)
        a = sm.stats.anova_lm(full.fit(), typ=2)
        sst = ((d[y] - d[y].mean()) ** 2).sum()
        kw = dict(cov_type="cluster", cov_kwds={"groups": d["g"]}, use_t=True)
        add, ful = smf.ols(f"{y} ~ C(tier) + C(dens)", d).fit(**kw), full.fit(**kw)
        for key, lab, term in [("H", "HDI", "C(tier)"), ("P", "PD", "C(dens)"), ("I", "HDI × PD", "C(tier):C(dens)")]:
            m = ful if key == "I" else add
            nm = m.model.exog_names
            ix = [i for i, x in enumerate(nm) if (":" in x) == (key == "I") and x.startswith(term.split(":")[0]) and x != "Intercept"]
            w = m.wald_test(np.eye(len(nm))[ix], scalar=True, use_f=True)
            eta = a.loc[term, "sum_sq"] / sst
            rows.append([NAME[y] if key == "H" else "", lab, str(int(a.loc[term, "df"])), f(a.loc[term, "F"]), pv(a.loc[term, "PR(>F)"]), f(eta), f(float(w.statistic)), pv(float(w.pvalue))])
            numbers.update({f"F_{y}_{key}": f(a.loc[term, "F"]), f"eta_{y}_{key}": f(eta), f"pa_{y}_{key}": pe(a.loc[term, "PR(>F)"]), f"pc_{y}_{key}": pe(float(w.pvalue))})
    tables["T3"] = rows

    rows = []
    order = {"High": ["Germany", "Italy", "Japan", "Spain", "South Korea", "Czech Republic", "Poland", "Chile", "Saudi Arabia", "United Arab Emirates"],
             "Medium": ["Egypt", "Indonesia", "Philippines", "South Africa", "Vietnam", "Bolivia", "Morocco", "India", "Nicaragua", "Bangladesh"],
             "Low": ["Pakistan", "Niger", "Tanzania", "Uganda", "Ethiopia", "Mozambique", "Madagascar", "Mali", "Nigeria", "Chad"]}
    for t in TIERS:
        rows.append([f"{t} HDI"])
        for c in order[t]:
            s = d[d.country == c]
            r = [c]
            for y in Y:
                m, sd = s[y].mean(), s[y].std()
                r += [f(m, 2), f(sd, 2), f(100 * sd / m, 1)]
                numbers[f"c_{y}_{c.replace(' ', '')}"] = f(m, DEC[y])
            rows.append(r)
    tables["T4"] = rows
    cv = d.groupby("country")[Y].agg(lambda s: 100 * s.std() / s.mean())
    tier_of = d.groupby("country")["tier"].first()
    for y in Y:
        s = cv[y].sort_values()
        numbers[f"cv_low_{y}"], numbers[f"cv_high_{y}"] = ", ".join(s.index[:3]), ", ".join(s.index[::-1][:3])
        numbers[f"cv_min_{y}"], numbers[f"cv_max_{y}"] = f(s.iloc[0], 0), f(s.iloc[-1], 0)
        for t in TIERS:
            numbers[f"cv_{y}_{t[0]}"] = f(cv[y][tier_of == t].mean(), 0)
    cvs = cv.assign(tier=tier_of)

    rng, rows, icc = np.random.default_rng(42), [], {}
    members = [np.flatnonzero(d.g == c) for c in range(d.g.nunique())]
    picks = [rng.integers(len(members), size=len(members)) for _ in range(1000)]
    for y in Y + ["IDB"] * int(d["IDB"].notna().all()):
        v = d[y].values
        g = pd.Series(v).groupby(d.g.values)
        W = g.var().mean()
        B = max(g.mean().var() - W / 10, 0)  # equal to REML in this balanced design
        means, var = g.mean().values, g.var().values
        bt = [(lambda b, w: b / (b + w))(max(means[p].var(ddof=1) - var[p].mean() / 10, 0), var[p].mean()) for p in picks]
        icc[y] = B / (B + W)
        dd = 2 if y in ("ID", "AEL", "IDB", "DE") else 3
        rows.append([NAME[y], f(v.mean(), 2), f(v.var(ddof=1), dd), f(B, dd), f(W, dd), f(100 * icc[y], 1), f(100 - 100 * icc[y], 1), f(icc[y], 2), f"[{f(np.percentile(bt, 2.5))}, {f(np.percentile(bt, 97.5))}]"])
        numbers.update({f"icc_{y}": f(icc[y]), f"iccp_{y}": f(100 * icc[y], 0), f"wp_{y}": f(100 - 100 * icc[y], 0), f"vb_{y}": f(B, dd), f"vw_{y}": f(W, dd), f"vt_{y}": f(v.var(ddof=1), dd)})
    tables["T5"] = rows[:4]
    v4 = [icc[y] for y in Y]
    numbers["icc_min"], numbers["icc_max"] = f(100 * min(v4), 0), f(100 * max(v4), 0)
    return cvs, icc


def table_6(d, metrics):
    rows, models = [], {}
    for y in metrics:
        m = models[y] = ols(d, y)
        raw = smf.ols(f"{y} ~ Hc + Hw + PD", d).fit(cov_type="cluster", cov_kwds={"groups": d["g"]}, use_t=True)
        F = smf.ols(f"{y} ~ Hc + Hw + PD", d).fit().fvalue
        dd = {"ID": (1, 4), "NR": (3, 7), "DE": (2, 6), "AEL": (1, 5), "IDB": (1, 4)}[y]
        sdy = d[y].std()
        rows.append([NAME[y], f(m.rsquared, 3), f(m.rsquared_adj, 3), f(F, 1)] + sum([[f(raw.params[x], k, True), f(m.params[z] / sdy, 2, True), pv(m.pvalues[z])] for x, z, k in [("Hc", "zHc", dd[0]), ("Hw", "zHw", dd[0]), ("PD", "zPD", dd[1])]], []))
        numbers.update({f"R2_{y}": f(m.rsquared), f"R2p_{y}": f(100 * m.rsquared, 0), f"R2a_{y}": f(m.rsquared_adj), f"Fo_{y}": f(F, 1)})
        for x, z in [("Hc", "zHc"), ("Hw", "zHw"), ("PD", "zPD")]:
            numbers[f"be_{y}_{x}"], numbers[f"po_{y}_{x}"] = f(m.params[z] / sdy, 2, True), pe(m.pvalues[z])
        fv = m.fittedvalues
        numbers.update({f"fit_lo_{y}": f(fv.min(), DEC[y]), f"fit_hi_{y}": f(fv.max(), DEC[y]), f"neg_{y}": str(int((fv < 0).sum())),
                        f"lo_{y}": f(d[y].min(), DEC[y]), f"hi_{y}": f(d[y].max(), DEC[y]), f"skew_{y}": f(d[y].skew(), 1)})
    tables["T6"] = rows
    numbers["R2_min"], numbers["R2_max"] = (f(100 * k(models[y].rsquared for y in Y), 0) for k in (min, max))
    return models


def tiers_regression(d):
    """The regressions of Table 6 inside each HDI tier (10 countries, 100 cities), and how firm they are in the low tier."""
    for t in TIERS:
        e, k = prepare(d[d.tier == t]), t[0]
        all_rows, all_numbers = tables["T6"], dict(numbers)
        models = table_6(e, Y)
        rows, numbers_t = tables["T6"], dict(numbers)
        numbers.clear()
        numbers.update(all_numbers)
        tables["T6"] = all_rows + [[f"{t} HDI (n = {len(e)}; {e.country.nunique()} countries)"]] + rows
        for y in Y:
            numbers[f"R2p{k}_{y}"] = numbers_t[f"R2p_{y}"]
            m = mixed(e, y)
            for x, z in [("Hc", "zHc"), ("Hw", "zHw"), ("PD", "zPD")]:
                numbers[f"be{k}_{y}_{x}"], numbers[f"po{k}_{y}_{x}"] = numbers_t[f"be_{y}_{x}"], numbers_t[f"po_{y}_{x}"]
                numbers[f"bm{k}_{y}_{x}"], numbers[f"pm{k}_{y}_{x}"] = f(m.params[z], 2, True), pe(m.pvalues[z])
        if t != "Low":
            continue
        c = e.groupby("country")[["HDI"] + Y].mean()
        # does the association remain when the completeness of OpenStreetMap is taken into account? (country means)
        q = c.assign(comp=pd.read_csv(os.path.join(HERE, "osm_completeness.csv"), encoding="utf-8-sig").set_index("country").iloc[:, 0])
        q = (q - q.mean()) / q.std()
        for y in ["NR", "DE"]:
            o = smf.ols(f"{y} ~ HDI + comp", q).fit(cov_type="HC3", use_t=True)
            numbers[f"mapL_be_{y}"], numbers[f"mapL_p_{y}"] = f(o.params["HDI"], 2, True), pe(o.pvalues["HDI"])
        rng = np.random.default_rng(1)
        for y in ["NR", "DE"]:
            numbers[f"rhoc_{y}"] = f(stats.spearmanr(c.HDI, c[y])[0], 2)
            r = abs(np.corrcoef(c.HDI, c[y])[0, 1])
            draws = [abs(np.corrcoef(rng.permutation(c.HDI.values), c[y])[0, 1]) for _ in range(100000)]
            numbers[f"perm_{y}"] = pe(np.mean(np.array(draws) >= r - 1e-12))
            b = [(o.params["zHc"] / q[y].std(), o.pvalues["zHc"]) for q in [prepare(e[e.country != x]) for x in c.index] for o in [ols(q, y)]]
            numbers[f"looL_lo_{y}"], numbers[f"looL_hi_{y}"] = f(min(x[0] for x in b), 2, True), f(max(x[0] for x in b), 2, True)
            numbers[f"looL_p_{y}"] = pe(max(x[1] for x in b))
            q = d.assign(Hcm=d.groupby("country")["HDI"].transform("mean"))
            o = smf.ols(f"{y} ~ C(tier) * Hcm + C(tier) * PD", q).fit(cov_type="cluster", cov_kwds={"groups": q["g"]}, use_t=True)
            numbers[f"slopes_{y}"] = pe(float(o.f_test("C(tier)[T.Low]:Hcm = 0, C(tier)[T.Medium]:Hcm = 0").pvalue))
    tables["T6"] = [[f"All cities (n = {len(d)}; {d.country.nunique()} countries)"]] + tables["T6"]


def national_hdi_only(d, national):
    """Table 6 again with the national HDI of the UNDP for every city, without any subnational value."""
    q = d.assign(HDI=d.city_id.map(national))
    for k, e in (("", q), ("L", q[q.tier == "Low"])):
        e = prepare(e)
        for y in Y:
            m = ols(e, y, ("zHc", "zPD"))
            numbers[f"nat{k}_be_{y}"], numbers[f"nat{k}_p_{y}"] = f(m.params["zHc"] / e[y].std(), 2, True), pe(m.pvalues["zHc"])


def best_bandwidth(D, X, v):
    """Number of neighbours with the lowest AICc. Every number from 48 (the lower limit of mgwr for four coefficients) to
    300 is tried, because the quicker search of mgwr can stop at a local minimum."""
    n, X = len(v), np.c_[np.ones(len(v)), X]
    order = np.sort(D, axis=1)
    best = (np.inf, 0)
    for k in range(48, n + 1):
        w = np.where(D < order[:, [k - 1]], (1 - (D / order[:, [k - 1]]) ** 2) ** 2, 0)
        XtW = X.T[None] * w[:, None, :]
        S = np.einsum("ij,ijk->ik", X, np.linalg.solve(XtW @ X, XtW))
        best = min(best, (aicc(((v - S @ v) ** 2).sum(), n, np.trace(S)), k))
    return best[1]


def run_gwr(d, metrics):
    co, X = list(zip(d["longitude"], d["latitude"])), d[XZ].values
    D, W = great_circle(d), sphere_weights(d)
    np.fill_diagonal(D, 0)
    fit, t7, t8, t9, s3 = {}, [], [], [], []
    for y in metrics:
        print("  GWR:", NAME[y])
        v = d[[y]].values.astype(float)
        bw = best_bandwidth(D, X, v.ravel())
        R = GWR(co, v, X, bw, kernel="bisquare", fixed=False, spherical=True).fit()
        o = sm.OLS(v.ravel(), sm.add_constant(X)).fit()
        o_aicc = aicc(o.ssr, len(d), 4)
        r2m, ml_aicc, _ = mixed_fit(d, y)
        tc = R.critical_tval()  # one threshold for the model, da Silva and Fotheringham (2016)
        for j, x in enumerate(XZ, 1):
            b, t = R.params[:, j], R.tvalues[:, j]
            pos, neg = int(((t > 1.96)).sum()), int((t < -1.96).sum())
            adj = 100 * (np.abs(t) > tc).mean()
            dd = {"NR": 3, "DE": 2}.get(y, 1)
            t7.append([NAME[y] if j == 1 else "", XNAME[x], str(pos), str(neg), str(len(d) - pos - neg), f(adj, 1), f(np.median(b), dd, True), f(b.min(), dd, True) + " to " + f(b.max(), dd, True)])
            numbers.update({f"g_{y}_{x}_pos": str(pos), f"g_{y}_{x}_neg": str(neg), f"g_{y}_{x}_ns": str(len(d) - pos - neg), f"g_{y}_{x}_adj": f(adj, 0), f"g_{y}_{x}_med": f(np.median(b), dd, True), f"g_{y}_{x}_min": f(b.min(), dd, True), f"g_{y}_{x}_max": f(b.max(), dd, True)})
        for t in TIERS:
            k = (d.tier == t).values
            t8.append([NAME[y] if t == "High" else "", f"{t} HDI", f(R.localR2[k].mean(), 2)] + [f(R.params[k, j].mean(), {"NR": 3, "DE": 2}.get(y, 1), True) for j in (1, 2, 3)])
            for j, x in enumerate(XZ, 1):
                numbers[f"t_{y}_{x}_{t[0]}"] = f(R.params[k, j].mean(), {"NR": 3, "DE": 2}.get(y, 1), True)
        # countries where at least half of the cities have a significant coefficient of this sign
        for j, x in enumerate(XZ, 1):
            for sign, hit in (("pos", R.tvalues[:, j] > 1.96), ("neg", R.tvalues[:, j] < -1.96)):
                share = pd.Series(hit).groupby(d.country.values).mean()
                numbers[f"where_{y}_{x}_{sign}"] = ", ".join(share.index[share >= 0.5])
        # how the kernel spreads its weight: own country, number of countries, distance to the edge of the kernel
        b_ = np.sort(D, axis=1)[:, bw - 1]
        w = np.where(D < b_[:, None], (1 - (D / b_[:, None]) ** 2) ** 2, 0)
        names = d.country.to_numpy(object)
        same = names[:, None] == names
        own = (w * same).sum(1) / w.sum(1)
        nc = [d.country[w[i] > 0].nunique() for i in range(len(d))]
        america = d.country.isin(["Chile", "Bolivia", "Nicaragua"]).values
        out = 1 - (w[america][:, america]).sum(1) / w[america].sum(1)
        if y == "NR":
            japan = (w * (names == "Japan")[:, None]).sum(0) / (w * (names == "Japan")[:, None]).sum()
            for k, c in [("jp", "Japan"), ("kr", "South Korea"), ("ph", "Philippines")]:
                numbers[f"japan_{k}"] = f(100 * japan[names == c].sum(), 0)
        cn, vif = R.local_collinearity()[2], R.local_collinearity()[1]
        Ig, pg = moran(R.resid_response, W)
        Io, po = moran(o.resid, W)
        kb = het_breuschpagan(o.resid, sm.add_constant(X))[1]
        # Monte Carlo test of non-stationarity: coordinates shuffled 99 times, bandwidth kept
        rng, sd0 = np.random.default_rng(7), R.params.std(axis=0)
        more = np.zeros(4)
        for _ in range(99):
            pm = rng.permutation(len(d))
            more += GWR([co[i] for i in pm], v, X, bw, kernel="bisquare", fixed=False, spherical=True).fit().params.std(axis=0) >= sd0
        mc = (1 + more) / 100
        t9.append([NAME[y], f(o.rsquared, 2), f(R.R2, 2), f(r2m, 2), f(o_aicc, 1), f(R.aicc, 1), f(ml_aicc, 1), str(bw)])
        s3.append([NAME[y], f(Io, 2), pv(po), f(Ig, 2), pv(pg), pv(kb), f(cn.max(), 1), f(vif.max(), 2), pv(mc[1]), pv(mc[2]), pv(mc[3]), f(100 * np.median(own), 0), f(np.median(nc), 0), f(np.median(b_), 0)])
        fit[y] = dict(R2=R.R2, ml=r2m, d_aicc=o_aicc - R.aicc, dm=R.aicc - ml_aicc, bw=bw, Ig=Ig, pg=pg, local=R.localR2.mean(), mc=mc, cn=cn.max(), own=np.median(own), params=R.params, t=R.tvalues)
        numbers.update({f"gR2_{y}": f(R.R2), f"mR2_{y}": f(r2m), f"bw_{y}": str(bw), f"gA_{y}": f(R.aicc, 1), f"oA_{y}": f(o_aicc, 1), f"mA_{y}": f(ml_aicc, 1), f"IO_{y}": f(Io), f"IG_{y}": f(Ig), f"pIG_{y}": pe(pg), f"lR2_{y}": f(R.localR2.mean()), f"own_{y}": f(100 * np.median(own), 0), f"nc_{y}": f(np.median(nc), 0), f"bkm_{y}": f(round(np.median(b_), -1), 0), f"out_{y}": f(100 * out.max(), 0), f"kb_{y}": pe(kb), f"mc_{y}_Hc": pe(mc[1]), f"mc_{y}_Hw": pe(mc[2]), f"mc_{y}_PD": pe(mc[3])})
    four = [fit[y] for y in Y]
    for k, name, m in [("R2", "gR2", 1), ("ml", "mR2", 1)]:
        numbers[f"{name}_min"], numbers[f"{name}_max"] = f(min(x[k] for x in four), 2), f(max(x[k] for x in four), 2)
        numbers[f"{name}p_min"], numbers[f"{name}p_max"] = f(100 * min(x[k] for x in four), 0), f(100 * max(x[k] for x in four), 0)
    numbers["bw_min"], numbers["bw_max"] = str(min(x["bw"] for x in four)), str(max(x["bw"] for x in four))
    numbers["out_max"] = str(max(int(numbers[f"out_{y}"]) for y in Y))
    numbers["dA_min"], numbers["dA_max"] = f(min(x["d_aicc"] for x in four), 0), f(max(x["d_aicc"] for x in four), 0)
    numbers["cn_max"] = f(max(x["cn"] for x in four), 1)
    numbers["vif_max"] = max(r[7] for r in s3)
    tables["T7"], tables["T8"], tables["T9"], tables["S1"] = t7, t8, t9, s3
    local = d[["country", "city", "tier"]].copy()
    for y in metrics:
        for j, x in enumerate(XZ, 1):
            local[f"{y} b {XNAME[x]}"], local[f"{y} t {XNAME[x]}"] = fit[y]["params"][:, j], fit[y]["t"][:, j]
    local.to_csv(os.path.join(OUT, "local_coefficients.csv"), index=False, encoding="utf-8-sig")
    return fit


def supplementary(d, models):
    # distributions, Pearson r, count and share models
    rows = []
    for y in Y:
        rows.append([NAME[y], f(d[y].min(), DEC[y]) + " to " + f(d[y].max(), DEC[y]), f(d[y].skew(), 1), f(d[y].corr(d.HDI)), f(d[y].corr(d.PD)), numbers[f"fit_lo_{y}"] + " to " + numbers[f"fit_hi_{y}"], numbers[f"neg_{y}"]])
        numbers[f"r_{y}_HDI"], numbers[f"r_{y}_PD"] = f(d[y].corr(d.HDI)), f(d[y].corr(d.PD))
    tables["pearson"] = rows
    numbers["zeros_DE"] = str(int((d.DE == 0).sum()))
    kw = dict(cov_type="cluster", cov_kwds={"groups": d["g"]}, use_t=True)
    X = sm.add_constant(d[XZ])
    fl = sm.GLM(d.DE / 100, X, family=sm.families.Binomial()).fit(**kw)
    alpha = sm.NegativeBinomial(d.n_intersections, X, exposure=d.area_km2).fit(disp=0, maxiter=500, method="bfgs").params["alpha"]
    nb = sm.GLM(d.n_intersections, X, family=sm.families.NegativeBinomial(alpha=alpha), offset=np.log(d.area_km2)).fit(**kw)
    rows = []
    for lab, m, k in [("Fractional logit, dead-end share (odds ratio)", fl, "fl"), ("Negative binomial, intersection count (rate ratio)", nb, "nb")]:
        r = [lab]
        for x in XZ:
            r += [f(np.exp(m.params[x])), pv(m.pvalues[x])]
            numbers[f"{k}_{x}"], numbers[f"{k}p_{x}"] = f(np.exp(m.params[x])), pe(m.pvalues[x])
        rows.append(r)
    tables["share_count_models"] = rows

    # country structure: share of the HDI tier in the between-country variance, multilevel model
    shares, ra = {}, {}
    for y in Y:
        ss_t = smf.ols(f"{y} ~ C(tier)", d).fit().ess
        ss_c = smf.ols(f"{y} ~ C(country)", d).fit().ess
        shares[y] = ss_t / ss_c
        T = pd.get_dummies(d.country).astype(float)
        dm = pd.DataFrame({"M": (d.dens == "M") * 1.0, "H": (d.dens == "H") * 1.0})
        for t in ("Medium", "Low"):
            for q in "MH":
                dm[f"{t}{q}"] = (d.tier == t) * dm[q]
        m = sm.OLS(d[y], pd.concat([T, dm], axis=1)).fit(**kw)
        w = m.wald_test(np.eye(len(m.params))[-4:], scalar=True, use_f=True)
        ml = mixed(d, y)
        ra[y] = ml.icc
        numbers.update({f"sh_{y}": f(100 * shares[y], 0), f"ric_{y}": f(ra[y]), f"pfe_{y}": pe(float(w.pvalue))})
        for x, z in [("Hc", "zHc"), ("Hw", "zHw"), ("PD", "zPD")]:
            numbers[f"ml_{y}_{x}"], numbers[f"pm_{y}_{x}"] = f(ml.params[z], 2, True), pe(ml.pvalues[z])
    numbers["sh_min"], numbers["sh_max"] = f(100 * min(shares.values()), 0), f(100 * max(shares.values()), 0)
    numbers["ric_min"], numbers["ric_max"] = f(100 * min(ra.values()), 0), f(100 * max(ra.values()), 0)

    # leave one country or continent out
    d["cont"] = d.country.map(CONTINENT).fillna("Africa")
    rows, res = [], {}
    for k in ["none", "Africa", "Asia", "Europe", "North America", "South America"]:
        e = prepare(d[d.cont != k])
        hi, lo = e[e.tier == "High"].DE.mean(), e[e.tier == "Low"].DE.mean()
        r = [k, str(len(e)), f(hi, 1), f(lo, 1)]
        for y in Y:
            m = ols(e, y)
            res[k, y] = (m.params["zHc"] / e[y].std(), m.pvalues["zHc"])
            r += [f(res[k, y][0], 2, True), pv(res[k, y][1])]
            numbers[f"lo_{k.replace(' ', '')}_{y}"], numbers[f"plo_{k.replace(' ', '')}_{y}"] = f(res[k, y][0], 2, True), pe(res[k, y][1])
        rows.append(r)
        numbers[f"de_hi_{k.replace(' ', '')}"], numbers[f"de_lo_{k.replace(' ', '')}"] = f(hi, 1), f(lo, 1)
    tables["continents"] = rows
    loo = {y: [] for y in Y}
    for c in d.country.unique():
        e = prepare(d[d.country != c])
        for y in Y:
            m = ols(e, y)
            loo[y].append((m.params["zHc"] / e[y].std(), m.pvalues["zHc"], c))
    rows = []
    for y in Y:
        b, p = np.array([x[0] for x in loo[y]]), np.array([x[1] for x in loo[y]])
        rows.append([NAME[y], f(b.min(), 2, True) + " to " + f(b.max(), 2, True), pv(p.min()) + " to " + pv(p.max()), f"{int((p < 0.05).sum())} of 30"])
        numbers.update({f"loo_{y}_lo": f(b.min(), 2, True), f"loo_{y}_hi": f(b.max(), 2, True), f"loo_{y}_plo": pv(p.min()), f"loo_{y}_phi": pv(p.max()), f"loo_{y}_n": str(int((p < 0.05).sum()))})
    tables["countries"] = rows
    # the nine African low-HDI countries replaced by the medium-HDI Asian and Latin American ones
    cm = d.groupby("country").agg(DE=("DE", "mean"), tier=("tier", "first"), cont=("cont", "first"))
    A = cm[cm.tier == "High"].DE
    B = cm[(cm.tier == "Low") & (cm.cont != "Africa") | (cm.tier == "Medium") & (cm.cont != "Africa")].DE
    w = stats.ttest_ind(A, cm[cm.tier == "Low"].DE, equal_var=False)
    w2 = stats.ttest_ind(A, B, equal_var=False)
    numbers.update({"welch_p": pe(w.pvalue), "repl_hi": f(A.mean(), 1), "repl_lo": f(B.mean(), 1), "repl_n": str(len(B) - 1), "repl_p": pe(w2.pvalue)})

    low3 = d[(d.tier == "Low") & ~d.country.isin(["Nigeria", "Tanzania", "Uganda"])]
    numbers["de_lo_strict"] = f(low3.DE.mean(), 1)

    # clusters of the four metrics against the nine cells
    Z = d.assign(ID=np.log(d.ID), AEL=np.log(d.AEL))[Y]
    cl = fcluster(linkage(((Z - Z.mean()) / Z.std()).values, "ward"), 9, "maxclust")
    ari = lambda a, b: adjusted_rand(pd.factorize(a)[0], pd.factorize(b)[0])
    v = [ari(cl, d.tier + d.dens), ari(cl, d.tier), ari(cl, d.dens)]
    tables["clusters"] = [[f"Ward clusters (9) vs {k}", f(x)] for k, x in zip(["the nine HDI × density cells", "HDI tier", "density group"], v)]
    numbers["ari"] = f(v[0])
    ct = pd.crosstab(d.tier, d.dens).reindex(index=TIERS, columns=["L", "M", "H"]).fillna(0).astype(int)
    lab = {"L": "low", "M": "medium", "H": "high"}
    rows = []
    for t in TIERS:
        for q in "LMH":
            s = d[(d.tier == t) & (d.dens == q)]
            rows.append([f"{t} HDI, {lab[q]} density", str(len(s))] + [f(s[y].median(), DEC[y]) for y in Y])
            numbers[f"n_{t[0]}{q}"] = str(ct.loc[t, q])
            numbers.update({f"cell_{y}_{t[0]}{q}": f(s[y].median(), DEC[y]) for y in Y})
    tables["cells"] = rows

    b = d.groupby("country").HDI.transform("mean")
    numbers["hdi_between"] = f(100 * ((b - d.HDI.mean()) ** 2).sum() / ((d.HDI - d.HDI.mean()) ** 2).sum(), 0)
    numbers["hdi_sd_b"], numbers["hdi_sd_w"] = f(d.groupby("country").HDI.mean().std(), 3), f(d.Hw.std(), 3)
    numbers["hdi_min"], numbers["hdi_max"] = f(d.HDI.min(), 2), f(d.HDI.max(), 2)

    # mapping completeness
    c = pd.read_csv(os.path.join(HERE, "osm_completeness.csv"), encoding="utf-8-sig").set_index("country").iloc[:, 0]
    cm = d.groupby("country")[Y + ["HDI"]].mean().assign(comp=c)
    full = cm[cm.comp >= 0.85]
    rows = []
    for y in Y:
        a, b, e = stats.spearmanr(cm[y], cm.comp), stats.spearmanr(cm[y], cm.HDI), stats.spearmanr(full[y], full.HDI)
        m = smf.ols(f"{y} ~ HDI + comp", (cm - cm.mean()) / cm.std()).fit(cov_type="HC3", use_t=True)
        rows.append([NAME[y]] + sum([[f(r.statistic), pv(r.pvalue)] for r in (a, b, e)], []) + [pv(m.pvalues["HDI"]), pv(m.pvalues["comp"])])
        numbers.update({f"oc_{y}": f(a.statistic), f"ocp_{y}": pe(a.pvalue), f"oh_{y}": f(b.statistic), f"ohp_{y}": pe(b.pvalue), f"of_{y}": f(e.statistic), f"ofp_{y}": pe(e.pvalue)})
    tables["completeness"] = rows
    numbers["n_full"] = str(len(full))
    return d.country.isin(full.index).values


def adjusted_rand(a, b):
    c = pd.crosstab(a, b).values
    k = lambda x: (x * (x - 1) / 2).sum()
    e = k(c.sum(0)) * k(c.sum(1)) / (len(a) * (len(a) - 1) / 2)
    return (k(c) - e) / ((k(c.sum(0)) + k(c.sum(1))) / 2 - e)


def further_checks(d, mapped):
    """HDI (country mean) and population density in other models and samples."""
    logs = d.assign(ID=np.log(d.ID), AEL=np.log(d.AEL), PD=np.log(d.PD))
    sets = [("all", "Main model (Table 6)", d, ols, Y),
            ("ml", "Multilevel model", d, mixed, Y),
            ("log", "Logarithms", logs, ols, ["ID", "AEL"]),
            ("bu", "Per km² of built-up surface", d.assign(ID=d.IDB), ols, ["ID"]),
            ("uae", "Without the United Arab Emirates", d[d.country != "United Arab Emirates"], ols, Y),
            ("fix", "Without the five cities whose population was corrected", d[~d.city.isin(gpd.read_file(CENSUS_UNITS).city)], ols, Y),
            ("afr", "Without the African countries", d[d.cont != "Africa"], ols, Y),
            ("map", "Countries at least 85% mapped", d[mapped], ols, Y)]
    rows = []
    for key, label, e, model, metrics in sets:
        e = prepare(e)
        row = [label, str(len(e))]
        numbers[f"e_{key}_n"] = str(len(e))
        for y in Y:
            if y not in metrics:
                row += ["–"] * 4
                continue
            m = model(e, y)
            sd = 1 if model is mixed else e[y].std()  # the multilevel model already works in standard deviations
            if model is ols:
                numbers[f"e_{key}_R2p_{y}"] = f(100 * m.rsquared, 0)
            for x, z in (("Hc", "zHc"), ("Hw", "zHw"), ("PD", "zPD")):
                numbers[f"e_{key}_be_{y}_{x}"], numbers[f"e_{key}_p_{y}_{x}"] = f(m.params[z] / sd, 2, True), pe(m.pvalues[z])
                if x != "Hw":
                    row += [f(m.params[z] / sd, 2, True), pv(m.pvalues[z])]
        rows.append(row)
    tables["checks"] = rows
    # number of intersections on area and people as separate predictors
    e = d.assign(lni=np.log(d.n_intersections), lna=np.log(d.area_km2), lnp=np.log(d.population))
    m = smf.ols("lni ~ lna + lnp + zHc + zHw", e).fit(cov_type="cluster", cov_kwds={"groups": e["g"]}, use_t=True)
    numbers["elas_P"], numbers["elasp_P"] = f(m.params["lnp"]), pe(m.pvalues["lnp"])


# ---------------------------------------------------------------- 2 x 2 matrix of the countries
QUADRANT = {"FC": "Fine and connected", "FD": "Fine with many dead ends",
            "CC": "Coarse and connected", "CD": "Coarse with many dead ends"}


def quadrants(m, grain="ID", connectivity="DE"):
    """Fine or coarse grain, connected or with many dead ends: above or below the median of the 30 country means."""
    fine = m[grain] >= m[grain].median() if grain == "ID" else m[grain] <= m[grain].median()
    conn = m[connectivity] <= m[connectivity].median() if connectivity == "DE" else m[connectivity] >= m[connectivity].median()
    return pd.Series(np.where(fine, "F", "C"), m.index) + np.where(conn, "C", "D")


def matrix(d):
    m = d.groupby("country")[Y + ["HDI", "PD"]].mean()
    m["tier"] = d.groupby("country").tier.first()
    m["q"] = quadrants(m)
    numbers["cut_ID"], numbers["cut_DE"] = f(m.ID.median(), 0), f(m.DE.median(), 1)
    # how stable is the place of a country? The ten cities of each country are drawn again 1,000 times
    rng, same = np.random.default_rng(11), pd.Series(0.0, m.index)
    v = {c: g[["ID", "DE"]].values for c, g in d.groupby("country")}
    for _ in range(1000):
        b = pd.DataFrame({c: a[rng.integers(len(a), size=len(a))].mean(axis=0) for c, a in v.items()}, index=["ID", "DE"]).T
        same += (quadrants(b).reindex(m.index) == m.q) / 1000
    m["stable"] = same
    # the same dividing lines applied to the single cities (outer ring of the charts in Appendix B)
    d["type"] = np.where(d.ID >= m.ID.median(), "F", "C") + pd.Series(np.where(d.DE <= m.DE.median(), "C", "D"), d.index)
    own = d["type"] == d.country.map(m.q)
    numbers["city_type_n"], numbers["city_type_p"] = str(int(own.sum())), f(100 * own.mean(), 0)
    alt = quadrants(m, "AEL", "NR")
    numbers["alt_same"], numbers["alt_diff"] = str(int((alt == m.q).sum())), ", ".join(m.index[alt != m.q])
    unsure = m.index[m.stable < 0.7]
    numbers["n_unsure"], numbers["unsure"] = str(len(unsure)), ", ".join(unsure)
    rows = []
    for q, name in QUADRANT.items():
        s = m[m.q == q].sort_values("HDI", ascending=False)
        names = ", ".join(c + ("*" if m.stable[c] < 0.7 else "") for c in s.index)
        tiers = [int((s.tier == t).sum()) for t in TIERS]
        rows.append([name, names, " / ".join(map(str, tiers))] + [f(s[k].mean(), DEC[k]) for k in ("ID", "AEL", "DE", "NR")] + [f(s.HDI.mean(), 2), f(s.PD.mean(), 0)])
        numbers.update({f"q_{q}_n": str(len(s)), f"q_{q}_names": ", ".join(sorted(s.index)), f"q_{q}_HDI": f(s.HDI.mean(), 2), f"q_{q}_PD": f(s.PD.mean(), 0)})
        numbers.update({f"q_{q}_{k}": f(s[k].mean(), DEC[k]) for k in Y} | {f"q_{q}_{t[0]}": str(n) for t, n in zip(TIERS, tiers)})
    tables["T10"] = rows
    # what the two sides of the matrix have to do with density and HDI (country means, rank tests)
    for side, k in (("grain", 0), ("conn", 1)):
        for x in ("PD", "HDI"):
            g = [m[m.q.str[k] == a][x] for a in ("FC" if k == 0 else "CD")]
            numbers[f"mw_{side}_{x}"] = pe(stats.mannwhitneyu(*g, method="exact").pvalue)
            numbers[f"mw_{side}_{x}_1"], numbers[f"mw_{side}_{x}_2"] = (f(a.mean(), 2 if x == "HDI" else 0) for a in g)
    for a, b in (("ID", "AEL"), ("NR", "DE"), ("ID", "DE"), ("ID", "PD"), ("DE", "PD"), ("ID", "HDI"), ("DE", "HDI"), ("AEL", "HDI"), ("AEL", "PD"), ("NR", "PD")):
        r = stats.spearmanr(m[a], m[b])
        numbers[f"cr_{a}_{b}"], numbers[f"crp_{a}_{b}"] = f(r.statistic), pe(r.pvalue)
    t = pd.crosstab(m.tier, m.q)
    numbers["tierq_min"], numbers["tierq_max"] = str(int((t > 0).sum(axis=1).min())), str(int((t > 0).sum(axis=1).max()))
    word = ["no", "one", "two", "three", "four"]
    numbers["tierq_min_w"] = word[int(numbers["tierq_min"])]
    h = m.groupby("q").HDI.mean()
    numbers["q_HDI_lo"], numbers["q_HDI_hi"] = f(h.min(), 2), f(h.max(), 2)
    # share of the variance between countries that the four groups and the three tiers account for
    for y in Y:
        ss = ((m[y] - m[y].mean()) ** 2).sum()
        for k, c in (("q", "q"), ("t", "tier")):
            g = m.groupby(c)[y]
            numbers[f"ssb_{k}_{y}"] = f(100 * (g.size() * (g.mean() - m[y].mean()) ** 2).sum() / ss, 0)
    m.reset_index().to_csv(os.path.join(OUT, "country_matrix.csv"), index=False, encoding="utf-8-sig")
    sheets["country_matrix"] = m.reset_index()


def area_facts(d):
    a = d.area_km2
    numbers.update({"ab_md": f(a.median(), 0), "ab_lo": f(a.min(), 0), "ab_hi": f(a.max(), 0), "ab_q1": f(a.quantile(0.25), 0),
                    "ab_q3": f(a.quantile(0.75), 0), "ab_big": d.city[a.idxmax()], "pd_big": d.city[d.PD.idxmax()], "pd_small": d.city[d.PD.idxmin()]})
    for t in TIERS:
        numbers[f"ab_{t[0]}"] = f(a[d.tier == t].median(), 0)
    numbers["nk_md"], numbers["nk_lo"] = f(d.nodes_kept_pct.median(), 1), f(d.nodes_kept_pct.min(), 0)


# ---------------------------------------------------------------- main
def main():
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(errors="replace")
    warnings.filterwarnings("ignore")
    n = len(pd.read_csv(METRICS_CSV, encoding="utf-8-sig")) if os.path.exists(METRICS_CSV) else 0
    if n < 300:
        sys.exit(f"{n} of 300 cities are finished. Run step2_streets.py again until all are done.")
    d = pd.read_csv(METRICS_CSV, encoding="utf-8-sig").rename(columns=COLUMNS).sort_values("city_id")
    # HDI comes from the list of cities, so a corrected value there needs no new download
    cities = pd.read_csv(os.path.join(HERE, "cities_300.csv"), encoding="utf-8-sig").set_index("city_id")
    for column in ("hdi", "national_hdi"):
        if column not in cities or cities[column].isna().any():
            sys.exit(f"The column {column} is missing or not complete. Add it to cities_300.csv first (see README.md).")
    d["HDI"] = d.city_id.map(cities.hdi)
    d = prepare(d)
    print(f"{len(d)} cities")
    area_facts(d)
    numbers["first_day"], numbers["last_day"] = d.run_date.min(), d.run_date.max()
    k = d.nodes_where_counts_differ[d.nodes_where_counts_differ > 0]
    numbers["CGNOTE"] = ("City2Graph and OSMnx give the same number of streets at every node" + (
        "." if k.empty else f", except for {k.sum()} of the {d.n_nodes.sum():,} nodes."))
    bu = 100 * d.built_up_km2 / d.area_km2
    numbers["bu_md"], numbers["bu_lo"], numbers["bu_hi"] = f(bu.median(), 0), f(bu.min(), 1), f(bu.max(), 0)
    numbers["n_nodes_total"], numbers["n_streets_total"] = f(d.n_nodes.sum() / 1e6, 1), f(d.n_streets.sum() / 1e6, 1)
    r = d[d.city == "Delhi"].iloc[0]
    numbers.update({"delhi_int": f(r.n_intersections, 0), "delhi_de": f(r.n_dead_ends, 0), "delhi_nodes": f(r.n_nodes, 0), "delhi_pct": f(r.DE, 1)})
    print("Tables 1 to 5")
    cvs, icc = table_1_to_5(d)
    models = table_6(d, YB)
    tables["built_up"], tables["T6"] = tables["T6"][4:], tables["T6"][:4]
    tiers_regression(d)
    national_hdi_only(d, cities.national_hdi)
    for k, n in cities.hdi_source.value_counts().items():
        numbers[f"src_{k}"] = str(n)
    print("Supplementary tables")
    mapped = supplementary(d, models)
    further_checks(d, mapped)
    matrix(d)
    print("Tables 7 to 9 (a few minutes)")
    run_gwr(d, Y)
    json.dump({"numbers": numbers, "tables": tables}, open(os.path.join(OUT, "numbers.json"), "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    head = json.load(open(os.path.join(HERE, "table_headers.json"), encoding="utf-8")) if os.path.exists(os.path.join(HERE, "table_headers.json")) else {}
    with pd.ExcelWriter(os.path.join(OUT, "analysis_results.xlsx")) as w:
        for k, rows in tables.items():
            pd.DataFrame(rows, columns=head.get(k)).to_excel(w, sheet_name=k, index=False)
        for k, t in sheets.items():
            t.to_excel(w, sheet_name=k, index=False)
        d.drop(columns=["g", "zHc", "zHw", "zPD"]).to_excel(w, sheet_name="data", index=False)
    print("Saved", os.path.join(OUT, "analysis_results.xlsx"))


if __name__ == "__main__":
    main()
