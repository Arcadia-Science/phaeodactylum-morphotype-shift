"""Shape labels used by Figure 3, after the brightfield check.

Twelve masks cover two or more cells, or no cell, and are left out. Triradiate
is a three-armed cell, including eight whose third arm was too short for the
peak counter and two whose fourth peak was another object touching an arm.
Oval-like and fusiform-like remain the cluster names for the other cells.
"""

import pandas as pd

from phaeo_pleo.config import DATA

EXCLUDE = {
    ("105518_F2_SW_001", 12),
    ("105518_F2_SW_001", 18),
    ("105518_F2_SW_001", 22),
    ("105518_F2_SW_002", 62),
    ("105518_F2_SW_003", 3),
    ("105518_F2_SW_003", 4),
    ("105518_F2_SW_003", 33),
    ("105518_F2_SW_003", 40),
    ("105518_F2_SW_003", 55),
    ("105518_F2_SW_003", 57),
    ("105518_F2_SW_004", 103),
    ("105518_F2+Peptone_YeastExtract_SW_002", 7),
}
FORCE_TRIRADIATE = {
    ("105518_F2_SW_001", 8),
    ("105518_F2_SW_002", 18),
    ("105518_F2_SW_002", 23),
    ("105518_F2+Peptone_YeastExtract_SW_002", 16),
    ("105518_F2+Peptone_YeastExtract_SW_003", 11),
    ("105518_F2+Peptone_YeastExtract_SW_003", 20),
    ("105518_F2+Peptone_YeastExtract_SW_004", 8),
    ("105518_F2+Peptone_YeastExtract_SW_005", 14),
    ("105518_F2+Peptone_YeastExtract_SW_005", 15),
    ("105518_F2+Peptone_YeastExtract_SW_005", 21),
}
SHAPES = ("oval-like", "fusiform-like", "triradiate")


def assign_shape(cells: pd.DataFrame) -> pd.DataFrame:
    """Add a shape column. Excluded masks are labeled 'excluded'."""
    cells = cells.copy()
    labels = []
    for row in cells.itertuples():
        key = (row.file, int(row.cell_id))
        if key in EXCLUDE:
            labels.append("excluded")
        elif key in FORCE_TRIRADIATE or row.n_arms == 3:
            labels.append("triradiate")
        elif row.morphotype == "fusiform-like":
            labels.append("fusiform-like")
        else:
            labels.append("oval-like")
    cells["shape"] = labels
    return cells


def load_kept() -> pd.DataFrame:
    """Cells that remain one cell of one shape."""
    cells = assign_shape(pd.read_csv(DATA / "shape" / "cell_clusters.csv"))
    kept = cells[cells["shape"] != "excluded"].copy()
    print(f"kept {len(kept)} of {len(cells)} cells")
    print(pd.crosstab(kept.medium, kept["shape"]).reindex(columns=list(SHAPES)).to_string())
    return kept
