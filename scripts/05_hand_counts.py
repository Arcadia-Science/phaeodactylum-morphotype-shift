"""Table 1: hand counts of oval, fusiform, and triradiate cells, with a chi-square test.

The per-field tallies in data/hand_counts.csv were made by eye on the same nine brightfield
fields that scripts/02_segment_cells.py segments (originally in
analyze_manual_morpho_counts.ipynb). The chi-square test pools cells across fields and so
treats every cell as independent.
"""

import pandas as pd
from scipy.stats import chi2_contingency

from phaeo_pleo.config import DATA, MEDIA, RESULTS


def main() -> None:
    counts = pd.read_csv(DATA / "hand_counts.csv")
    table = counts.groupby("medium")[["oval", "fusiform", "triradiate"]].sum().loc[MEDIA]
    chi2, p, dof, _ = chi2_contingency(table.values)
    percent = (100 * table.div(table.sum(axis=1), axis=0)).round(1)
    out = table.astype(str) + " (" + percent.astype(str) + "%)"
    out["total"] = table.sum(axis=1)
    print(out.to_string())
    print(f"\nchi-square = {chi2:.1f}, df = {dof}, p = {p:.1e} (cells pooled across fields)")
    RESULTS.mkdir(exist_ok=True)
    out.to_csv(RESULTS / "table1_hand_counts.csv")


if __name__ == "__main__":
    main()
