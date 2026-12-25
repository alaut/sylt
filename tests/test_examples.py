"""Run each example script at a reduced turn count in a temporary copy."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

EXAMPLES = Path(__file__).parents[1] / "examples"

SCRIPTS = {  # script: files it writes
    "bunch_generation.py": [],
    "demo_spm.py": ["figs/demo.png"],
    "demo_comparison.py": ["data/SPM.npz", "data/SPM+SC.npz", "data/SPM+SC+TM.npz"],
    "plot_comparison.py": ["figs/comparison.png", "figs/comparison.gif"],
    "demo_tune_blur.py": ["figs/tune.png", "figs/tune.pdf", "figs/tune.svg"],
}


@pytest.fixture(scope="module")
def workdir(tmp_path_factory):
    path = tmp_path_factory.mktemp("examples")
    shutil.copytree(EXAMPLES, path, dirs_exist_ok=True)
    return path


@pytest.mark.parametrize("script", SCRIPTS)
def test_example(workdir, script):
    """The script exits with status 0 and writes its output files."""
    env = os.environ | {"MPLBACKEND": "Agg", "SYLT_NUM_TURNS": "200"}
    result = subprocess.run(
        [sys.executable, script],
        cwd=workdir,
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    for name in SCRIPTS[script]:
        assert (workdir / name).is_file(), name
