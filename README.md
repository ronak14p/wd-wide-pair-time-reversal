# Do wide pairs containing white dwarfs widen as often as they narrow?

Ronak Patel, Avon Labs. Version 1.0.0.

The study measures the sign of angular separation change among selected Gaia EDR3 pairs. See paper/main.pdf for the analysis and NOVELTY.md for the literature comparison.

Check the original files before rebuilding. Use Python 3.12, a fresh external environment and Tectonic on PATH. Run from this directory.

    sha256sum -c SHA256SUMS.txt
    python -m pip install -r requirements.txt
    python -B verify.py
    python -B make_all.py

The last command rebuilds tables and figure, verifies the statistics and compiles the manuscript. Tectonic may need its font cache populated. For a new archive extraction use python -B make_all.py --fetch in a working copy. This replaces the archived snapshot and timestamps. PDF metadata and new archive responses can change checksums. Verification compares numerical values exactly against the saved results on the pinned environment. Other math libraries may differ at floating-point precision.

provenance.json contains the two exact VizieR GET requests, times and raw response digests. data/pairs.csv preserves selected catalogue fields parsed from TSV, with blank radial velocities represented as missing. Positions and theta are in degrees, proper motions in mas/yr, parallaxes in mas, projected separations in au. Source identifiers are integers. data/results.csv contains the statistics by type, zero-based bin and axis. Numeric column names give offsets in km/s and entries give rejection probabilities. k is the inclusive lower critical count. Strict and bright subsets are descriptive only. The perspective column persp gives a median absolute scale at 100 km/s. Synthetic operations consist only of sign randomization and shifts for sensitivity tests.

Original writing and figures are CC BY 4.0, code MIT. Source data retain their original terms.

## Archive integrity and physical scales

Each response_sha256 covers the original HTTP response body, including the VizieR request_date header. Repeat requests can change this timestamp and the row order. For a stable comparison use content_sha256 in provenance.json for each type. pipeline/content.py sorts rows by the two source identifiers and columns by name, serializes the parsed fields to UTF-8 CSV with LF endings, 17 significant digits and NA for missing values, then hashes those bytes. verify.py checks these against the cached extract. Compare these digests across fetches using the pinned dependencies.

data/context.csv gives circular orbital scales based on projected separation and assumed masses. The drift columns are illustrative duty-cycle estimates in m/s for 100 and 1000 Myr. RV columns give counts and medians before and after adding the perspective term in km/s where DR2 velocities exist. Missing velocities are excluded from that comparison. The twelve primary tests remain on apparent motion.
