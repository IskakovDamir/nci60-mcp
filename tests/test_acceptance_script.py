import importlib.util
from pathlib import Path

import numpy as np

from nci60_mcp._datasets import DATASETS, Dataset

SCRIPT = Path(__file__).parent.parent / "scripts" / "compare_pattern_comparison.py"


def _load_script():
    spec = importlib.util.spec_from_file_location("compare_pattern_comparison", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_compare_block_separates_the_two_rules_for_missing_values():
    script = _load_script()
    rng = np.random.default_rng(3)
    pattern = rng.normal(size=60)
    values = rng.normal(loc=5.0, size=(4, 60))
    values[0, 7] = values[1, 20] = np.nan  # two genes with a missing value, two complete
    as_zero = np.where(np.isnan(values), 0.0, values)
    # A reference that counts a missing value as 0 and prints r to three decimals, as CellMiner's output does.
    reference = {f"G{i}": [round(float(np.corrcoef(pattern, row)[0, 1]), 3)] for i, row in enumerate(as_zero)}
    reference["DOUBLED"] = [0.1, 0.2]  # several rows on one side: left out of the comparison
    dataset = Dataset(
        spec=DATASETS["copy_number"],
        meta={},
        annotation_columns=["Gene name"],
        annotations=[[f"G{i}"] for i in range(4)],
        values=values,
    )
    block = script.compare_block(dataset, reference, {"same_input": pattern})
    assert block["in_both_with_one_row_each"] == 4 and block["with_a_missing_value"] == 2
    found = block["same_input"]
    assert found["missing_as_zero"]["within_tolerance"] == 4
    assert found["lines_left_out"]["within_tolerance"] == 2
    assert found["with_a_missing_value"]["lines_left_out"]["within_tolerance"] == 0
    assert [name for name, _, _ in found["lines_left_out"]["largest_deviations"]] in (["G0", "G1"], ["G1", "G0"])
