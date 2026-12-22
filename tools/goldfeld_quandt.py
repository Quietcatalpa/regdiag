"""Goldfeld-Quandt reference values.

The statistic is `s2^2 / s1^2`, so under the null it follows F(df1, df2) with
`df1` from the second subsample. statsmodels 0.15.0 computes the F statistic,
its `df_fval` and the two-sided p-value in that order but swaps the degrees of
freedom in both one-sided p-values. The p-values here come from SciPy with the
order that `df_fval` states.
"""
import numpy as np
import scipy.stats as st
from statsmodels.stats.diagnostic import het_goldfeldquandt


def goldfeld_quandt(y, x, alternative, **kwargs):
    """Return `(fvalue, pvalue, df1, df2)`; `kwargs` go to statsmodels."""
    out = het_goldfeldquandt(y, x, alternative=alternative, store=True, **kwargs)
    df1, df2 = (int(df) for df in out.res_store.df_fval)
    fvalue = float(out.fval)
    upper, lower = st.f.sf(fvalue, df1, df2), st.f.cdf(fvalue, df1, df2)
    pvalue = float({"increasing": upper, "decreasing": lower,
                    "two-sided": 2 * min(upper, lower)}[alternative])
    if alternative == "two-sided" or df1 == df2:
        assert np.isclose(pvalue, out.pval, rtol=1e-12, atol=0)
    return fvalue, pvalue, df1, df2
