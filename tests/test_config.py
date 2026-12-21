import subprocess
import sys
from pathlib import Path

import pytest
import yaml


@pytest.mark.parametrize("profile", ["slurm-biowulf", "slurm-fnlcr", "unknown"])
def test_profile_uses_shared_containers(tmp_path, profile):
    config_dir = Path(__file__).resolve().parents[1] / "config"
    shared = config_dir / "config.yaml"
    profile_dir = config_dir / profile
    expected = yaml.safe_load(shared.read_text())["containers"]
    assert "containers" not in yaml.safe_load((profile_dir / "config.yaml").read_text())

    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(
        f"assert config['containers'] == {expected!r}\n" "rule all:\n" "    input: []\n"
    )
    subprocess.run(
        [
            sys.executable,
            "-m",
            "snakemake",
            "--snakefile",
            str(snakefile),
            "--profile",
            str(profile_dir),
            "--configfile",
            str(shared),
            "--list",
        ],
        cwd=tmp_path,
        check=True,
    )
