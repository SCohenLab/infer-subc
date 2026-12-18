import numpy as np


# Stop with an informative error if an input table lacks required measurements.
def require_columns(frame, columns, name):
    missing = sorted(set(columns) - set(frame.columns))
    if missing:
        raise ValueError(f'{name} is missing columns: {missing}')

# Keep image- and CSV-derived overlap calls consistent at floating-point boundaries.
def overlap_exceeds_cutoff(fraction, cutoff):
    return (fraction > cutoff) & ~np.isclose(fraction, cutoff, rtol=1e-12, atol=0)