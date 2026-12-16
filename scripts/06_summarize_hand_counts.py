"""Table 1: hand counts of oval, fusiform, and triradiate cells, with a chi-square test.

The per-field tallies in data/hand_counts.csv were made by eye on the same nine brightfield
fields that scripts/04_segment_brightfield_cells.py segments. The chi-square test pools cells
across fields and so treats every cell as independent.
"""

import pandas as pd
from scipy.stats import chi2_contingency

from phaeo_pleo.config import DATA, MEDIA, RESULTS

MORPHOTYPE_COLS = ["oval", "fusiform", "triradiate"]


def summarize_hand_counts(counts: pd.DataFrame) -> tuple[pd.DataFrame, float, float, int]:
    """Validate per-field hand counts, build Table 1 strings, and run a chi-square test."""
    required = {"medium", *MORPHOTYPE_COLS}
    missing_cols = required - set(counts.columns)
    if missing_cols:
        raise ValueError(f"Missing required column(s) in hand counts: {sorted(missing_cols)}")

    numeric = counts[MORPHOTYPE_COLS]
    if numeric.isna().any().any():
        raise ValueError("Hand counts contain missing (NaN) tally values")
    if (numeric < 0).any().any():
        raise ValueError("Hand counts cannot contain negative values")

    grouped = counts.groupby("medium")[MORPHOTYPE_COLS].sum()
    missing_media = [m for m in MEDIA if m not in grouped.index]
    if missing_media:
        raise ValueError(f"Missing expected medium row(s) in hand counts: {missing_media}")

    table = grouped.loc[MEDIA]
    if not (table.sum(axis=1) > 0).all():
        zero_media = table.index[table.sum(axis=1) <= 0].tolist()
        raise ValueError(f"Hand counts have zero total cells for medium/media: {zero_media}")
    if not (table.sum(axis=0) > 0).all():
        zero_cols = table.columns[table.sum(axis=0) <= 0].tolist()
        raise ValueError(f"Hand counts have zero total cells for morphotype(s): {zero_cols}")

    chi2, p, dof, _ = chi2_contingency(table.values)
    percent = (100 * table.div(table.sum(axis=1), axis=0)).round(1)
    out = table.astype(str) + " (" + percent.astype(str) + "%)"
    out["total"] = table.sum(axis=1)
    return out, float(chi2), float(p), int(dof)


def main() -> None:
    counts = pd.read_csv(DATA / "hand_counts.csv")
    out, chi2, p, dof = summarize_hand_counts(counts)
    print(out.to_string())
    print(f"\nchi-square = {chi2:.1f}, df = {dof}, p = {p:.1e} (cells pooled across fields)")
    RESULTS.mkdir(parents=True, exist_ok=True)
    out.to_csv(RESULTS / "table1_hand_counts.csv")


if __name__ == "__main__":
    main()
