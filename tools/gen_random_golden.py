"""Seeded differential cases for the regular MoonBit test suite."""

import json

import numpy as np
import scipy
import statsmodels
import statsmodels.api as sm
from statsmodels.sandbox.regression.gmm import IV2SLS
from statsmodels.stats.diagnostic import (
    acorr_breusch_godfrey,
    het_breuschpagan,
    het_goldfeldquandt,
    het_white,
    linear_reset,
)
from statsmodels.stats.outliers_influence import OLSInfluence, variance_inflation_factor
from statsmodels.stats.stattools import durbin_watson, jarque_bera

from gen_golden import (
    COVS,
    ROOT,
    chow_reference,
    dw_bounds_reference,
    reference_intervals,
    write_json,
)

SEED = 20261212
CASE_COUNTS = {"ols": 84, "wls": 72, "iv": 60}
NOISE_RATIOS = (0.05, 0.15, 0.45, 1.0)
HETEROSKEDASTICITY = (0.0, 0.5, 1.0, 2.0)
ALPHAS = (0.01, 0.05, 0.10)
GQ_ALTERNATIVES = ("increasing", "decreasing", "two-sided")


def random_design(rng, method):
    intercept = bool(rng.integers(4))
    slopes = int(rng.integers(2 if method == "iv" else 1, 6))
    k = slopes + intercept
    # Leave residual degrees of freedom for White's full product design.
    min_n = max(18, k * (k + 1) // 2 + 4) if method == "ols" else 18
    n = int(rng.integers(min_n, 65))
    endog_count = int(rng.integers(1, min(2, slopes - 1) + 1)) if method == "iv" else 0
    exog = rng.normal(size=(n, slopes - endog_count))
    noise_ratio = float(rng.choice(NOISE_RATIOS))
    if exog.shape[1] > 1:
        exog[:, 1] = exog[:, 0] + noise_ratio * exog[:, 1]
    strength = float(rng.choice(HETEROSKEDASTICITY))
    log_variance = strength * np.tanh(exog[:, 0])
    # Lagged innovations exercise both residual autocorrelation tests and HAC.
    rho = float(rng.uniform(-0.65, 0.65))
    noise = rng.normal(size=n + 1)
    error = np.exp(log_variance / 2) * (noise[1:] + rho * noise[:-1])
    if intercept:
        exog = sm.add_constant(exog, has_constant="add")
    settings = dict(n=n, k=k, intercept=intercept, noise_ratio=noise_ratio,
                    heteroskedasticity=strength, ma1=rho, alpha=float(rng.choice(ALPHAS)))
    return exog, log_variance, error, endog_count, settings


def scalar(value):
    return float(np.asarray(value).item())


def fit_reference(result):
    return dict(params=result.params.tolist(), resid=result.resid.tolist(),
                df_model=int(result.df_model), df_resid=int(result.df_resid),
                rsquared=result.rsquared)


def inference_reference(result, alpha):
    ci = reference_intervals(result, alpha)
    return dict(bse=result.bse.tolist(), tvalues=result.tvalues.tolist(),
                pvalues=result.pvalues.tolist(), ci_low=ci[:, 0].tolist(),
                ci_high=ci[:, 1].tolist())


def covariance_references(rng, result, settings, wald_indices):
    k = settings["k"]
    lags = int(rng.integers(0, min(8, settings["n"] - 1) + 1))
    covariances = []
    for sm_name, mbt_name in [*COVS, ("HAC", "HAC")]:
        options = dict(maxlags=lags, use_correction=False) if sm_name == "HAC" else {}
        r = result if sm_name == "nonrobust" else result.get_robustcov_results(
            cov_type=sm_name, use_t=False, **options)
        entry = dict(kind=mbt_name, lags=options.get("maxlags", 0), use_t=bool(r.use_t),
                     matrix=r.cov_params().tolist(),
                     inference=inference_reference(r, settings["alpha"]),
                     fvalue=scalar(r.fvalue), f_pvalue=scalar(r.f_pvalue))
        if wald_indices:
            wald = r.f_test(np.eye(k)[wald_indices])
            entry["wald"] = [scalar(wald.fvalue), scalar(wald.pvalue)]
        covariances.append(entry)
    return covariances


def influence_reference(result):
    inf = OLSInfluence(result)
    cooks, cooks_pvalue = inf.cooks_distance
    # The deletion identity gives the coefficient change directly from the
    # statsmodels SVD pseudoinverse, preserving small differences.
    change = result.model.pinv_wexog.T * (result.resid / (1 - inf.hat_matrix_diag))[:, None]
    dfbetas = change / np.sqrt(inf.sigma2_not_obsi[:, None] * result.normalized_cov_params.diagonal())
    return dict(leverage=inf.hat_matrix_diag.tolist(), internal=inf.resid_studentized_internal.tolist(),
                external=inf.resid_studentized_external.tolist(), cooks=cooks.tolist(),
                cooks_pvalue=cooks_pvalue.tolist(), dffits=inf.dffits[0].tolist(),
                dfbetas=np.ravel(dfbetas).tolist())


def residual_references(rng, result, settings):
    n, k = result.model.exog.shape
    x, y, resid = result.model.exog, result.model.endog, result.resid
    has_const = settings["intercept"]
    bg_lags = int(rng.integers(1, min(10, n // 5) + 1))
    bg = acorr_breusch_godfrey(result, nlags=bg_lags, store=True, result_object=True)
    power = int(rng.integers(2, 5))
    reset_f = linear_reset(result, power=power, use_f=True)
    reset_chi = linear_reset(result, power=power, use_f=False)
    sort_column = int(rng.integers(int(has_const), k))
    assert np.unique(x[:, sort_column]).size == n
    cut = int(rng.integers(k + 1, n - k))
    drop = int(rng.integers(0, min(3, n - k - cut - 1) + 1))
    gq = [het_goldfeldquandt(y, x, idx=sort_column, split=cut, drop=drop,
                           alternative=alt, result_object=True)
          for alt in GQ_ALTERNATIVES]
    chow_sort = result.model.exog_names[sort_column] if rng.integers(2) else None
    chow = chow_reference(result, cut, chow_sort)
    if chow_sort is None:
        del chow["sort_column"]
    dw = float(durbin_watson(resid))
    out = dict(
        bg_lags=bg_lags, bg=list(bg[:4]), bg_df_resid=int(bg.res_store.resols.df_resid),
        reset_power=power, reset=[scalar(reset_f.fvalue), scalar(reset_f.pvalue),
                                  scalar(reset_chi.statistic), scalar(reset_chi.pvalue)],
        reset_df_resid=int(reset_f.df_denom), sort_column=sort_column, drop=drop,
        gq=[list(r[:2]) for r in gq], chow=chow, dw=dw,
        jb=list(jarque_bera(resid)),
        # With one predictor and no intercept, the empty auxiliary model gives R² = 0.
        vif=[variance_inflation_factor(x, j) for j in range(k)] if k > 1 else [1.0],
        influence=influence_reference(result),
    )
    if has_const:
        out["bp"] = list(het_breuschpagan(resid, x, robust=False))
        out["koenker"] = list(het_breuschpagan(resid, x))
        out["white"] = list(het_white(resid, x))
        lower, upper = dw_bounds_reference(n, k - 1, settings["alpha"])
        out["dw_bounds"] = dict(
            values=[lower, upper],
            decision=("positive autocorrelation" if dw < lower else "inconclusive"
                      if dw <= upper else "no evidence of positive autocorrelation"),
        )
    return out


def linear_case(rng, method, x, log_variance, error, settings):
    y = x @ rng.normal(scale=0.7, size=x.shape[1]) + error
    if method == "ols":
        model = sm.OLS(y, x)
        weights = None
        # Include an individual or joint restriction separate from overall F.
        indices = rng.permutation(x.shape[1])[:min(2, x.shape[1])].tolist()
    else:
        weights = np.exp(-log_variance)
        model = sm.WLS(y, x, weights=weights)
        indices = []
    r = model.fit()
    data = dict(settings=settings, x=x.tolist(), y=y.tolist(), fit=fit_reference(r),
                fitted=r.fittedvalues.tolist(),
                leverage=np.einsum("ij,ji->i", model.wexog, model.pinv_wexog).tolist(),
                rsquared_adj=r.rsquared_adj,
                covariances=covariance_references(rng, r, settings, indices))
    case = dict(linear=data)
    if method == "ols":
        case.update(wald_indices=indices, ssr=r.ssr, ess=r.ess, scale=r.scale,
                    llf=r.llf, aic=r.aic, bic=r.bic, condition_number=r.condition_number,
                    diagnostics=residual_references(rng, r, settings))
    else:
        case["weights"] = weights.tolist()
    return case


def iv_case(rng, exog, error, endog_count, settings):
    n, k = settings["n"], settings["k"]
    instrument_count = endog_count + int(rng.integers(0, 3))
    instruments = rng.normal(size=(n, instrument_count))
    strength = float(rng.choice((0.15, 0.45, 0.9)))
    first_stage = strength * np.eye(instrument_count, endog_count)
    first_stage[endog_count:] = strength / instrument_count
    endog = instruments @ first_stage + rng.normal(size=(n, endog_count)) + 0.5 * error[:, None]
    x = np.column_stack([exog, endog])
    z = np.column_stack([exog, instruments])
    y = x @ rng.normal(scale=0.7, size=k) + error
    r = IV2SLS(y, x, z).fit()
    indices = list(range(k - endog_count, k))
    excluded = list(range(exog.shape[1], z.shape[1]))
    stages = []
    for j in indices:
        first = sm.OLS(x[:, j], z).fit()
        f = first.f_test(np.eye(z.shape[1])[excluded])
        stages.append(dict(rsquared=first.rsquared, fvalue=scalar(f.fvalue),
                           f_pvalue=scalar(f.pvalue), df_num=int(f.df_num),
                           df_resid=int(f.df_denom)))
    return dict(settings=dict(settings, instrument_strength=strength),
                x=x.tolist(), y=y.tolist(), z=z.tolist(), fit=fit_reference(r),
                inference=inference_reference(r, settings["alpha"]),
                normalized_cov=r.normalized_cov_params.tolist(), ssr=r.ssr, scale=r.scale,
                endog=indices, excluded=excluded, stages=stages)


def mbt_case(method, name, case):
    # Wrap only between JSON tokens, so strings and numbers stay intact.
    encoder = json.JSONEncoder(allow_nan=False, separators=(", ", ": "))
    lines = []
    line = ""
    for token in encoder.iterencode(case):
        if len(line) + len(token) > 100:
            lines.append(line.rstrip())
            line = ""
        line += token
    lines.append(line.rstrip())
    literal = "\n".join("    #|" + line for line in lines)
    return (f'\n///|\ntest "golden random {name}" {{\n'
            f"  let fixture =\n{literal}\n"
            f"  check_random_{method}(@json.from_json(@json.parse(fixture)))\n}}\n")


def gen_random():
    rng = np.random.default_rng(SEED)
    for method, count in CASE_COUNTS.items():
        cases = {}
        for i in range(1, count + 1):
            name = f"{method}_{i:03d}"
            x, log_variance, error, endog_count, settings = random_design(rng, method)
            cases[name] = (
                iv_case(rng, x, error, endog_count, settings) if method == "iv"
                else linear_case(rng, method, x, log_variance, error, settings)
            )
        write_json("random", method, dict(seed=SEED, numpy=np.__version__,
                                         scipy=scipy.__version__, statsmodels=statsmodels.__version__,
                                         cases=cases))
        path = ROOT / f"random_{method}_golden_gen_test.mbt"
        body = "".join(mbt_case(method, name, case) for name, case in cases.items())
        path.write_text("// Generated by tools/gen_random_golden.py -- do not edit by hand.\n"
                        + body, encoding="utf-8", newline="\n")
        print("wrote", path.relative_to(ROOT))
    return sum(CASE_COUNTS.values())


if __name__ == "__main__":
    gen_random()
