"""String dtype that writes to h5ad under both pandas 2 and pandas 3.

pandas' nullable "string" dtype (pd.NA) cannot be written to h5ad by anndata under
pandas 2 unless the user opts in. pandas 3's default `str` dtype (NaN for missing)
and plain `object` under pandas 2 both write as-is.
"""

import numpy as np
import pandas as pd

PANDAS3 = int(pd.__version__.split(".")[0]) >= 3
STR_DTYPE = pd.StringDtype(na_value=np.nan) if PANDAS3 else np.dtype(object)


def to_str(values, index=None, coerce: bool = False) -> pd.Series:
    """Series of strings with NaN for missing; `coerce` converts non-strings with str()."""
    s = values if isinstance(values, pd.Series) else pd.Series(values, index=index)
    s = s.astype(object)
    missing = s.isna()
    if coerce:
        s = s.map(str)
    s = s.where(~missing, np.nan)
    return s.astype(STR_DTYPE)


def na_str(index) -> pd.Series:
    """All-missing string Series."""
    return pd.Series(np.nan, index=index, dtype=object).astype(STR_DTYPE)
