"""Comparison tables with verdicts and result-file writers (aggregate metrics only)."""

from pathlib import Path

import pandas as pd

RESULTS_DIR = Path(__file__).resolve().parents[1] / "results"


def verdict(paper: float, ours: float, decimals: int = 3) -> str:
    """'reproduced' within the paper's rounding or 10%; 'not reproduced' beyond 50% or with opposite sign; else partial."""
    diff = abs(ours - paper)
    if diff <= 0.5 * 10.0 ** (-decimals) * 1.0001 or diff <= 0.10 * abs(paper):
        return "reproduced"
    if paper * ours < 0 or diff > 0.5 * abs(paper):
        return "not reproduced"
    return "partially reproduced"


def compare_row(experiment: str, metric: str, paper: float, ours: float, decimals: int = 3) -> dict:
    """One row of the paper-vs-replication table."""
    return {"experiment": experiment, "metric": metric, "paper": paper, "replication": ours,
            "abs_diff": abs(ours - paper), "verdict": verdict(paper, ours, decimals)}


def save_table(df: pd.DataFrame, name: str) -> Path:
    """Write an aggregate table to results/<name>.csv."""
    RESULTS_DIR.mkdir(exist_ok=True)
    path = RESULTS_DIR / f"{name}.csv"
    df.to_csv(path, index=False, float_format="%.8g")
    return path
