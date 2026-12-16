"""Integration tests: each experiment runs end-to-end and every compared quantity is reproduced."""

import importlib

import pandas as pd
import pytest


@pytest.mark.parametrize("name", [f"exp{i}" for i in range(1, 9)])
def test_experiment_reproduces_paper_values(name: str) -> None:
    module = importlib.import_module(f"exp.{name}")
    tables = module.run()
    comparison = tables[f"{name}_comparison"] if f"{name}_comparison" in tables else next(
        df for key, df in tables.items() if "comparison" in key)
    assert isinstance(comparison, pd.DataFrame) and len(comparison) > 0
    failing = comparison[comparison["verdict"] != "reproduced"]
    assert failing.empty, failing.to_string()
