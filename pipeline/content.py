"""Canonical digest for the parsed archive columns, independent of response order."""
from hashlib import sha256

def digest(d):
    ordered=d.sort_values(['Source1','Source2']).sort_index(axis=1)
    return sha256(ordered.to_csv(index=False,lineterminator='\n',float_format='%.17g',na_rep='NA').encode()).hexdigest()
