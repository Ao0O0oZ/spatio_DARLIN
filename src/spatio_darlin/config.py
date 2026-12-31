"""Shared analysis settings and sample paths."""

from pathlib import Path

import yaml

LOCUS_NAMES = {"CA": "Col1a1", "RA": "Rosa", "TA": "Tigre"}


class _Loader(yaml.SafeLoader):
    """Reject duplicate settings instead of silently keeping the last one."""

    def construct_mapping(self, node, deep=False):
        keys = set()
        for key_node, _ in node.value:
            key = self.construct_object(key_node)
            if not isinstance(key, str) or key in keys:
                raise ValueError(
                    f"Invalid or duplicate YAML key {key!r} on line {key_node.start_mark.line + 1}"
                )
            keys.add(key)
        return super().construct_mapping(node, deep=deep)


def load_config(filename="config.yaml", *, stage="run", locus=None):
    """Validate settings and resolve only paths supplied in the YAML file."""
    from .settings import validate_settings

    path = Path(filename).resolve()
    try:
        config = yaml.load(path.read_text(), Loader=_Loader)
    except yaml.YAMLError as error:
        raise ValueError(f"Invalid YAML in {path}\n{error}") from error
    validate_settings(config, stage, locus)
    config["paths"] = {
        name: (path.parent / value).resolve() for name, value in config["paths"].items()
    }
    return config


def sample_dir(config, sample):
    return config["paths"]["output"] / sample


def save_config(config, sample):
    """Save a runnable copy with absolute paths, independent of its new location."""
    root = sample_dir(config, sample)
    root.mkdir(parents=True, exist_ok=True)
    paths = {key: str(path) for key, path in config["paths"].items()}
    (root / "config.yaml").write_text(yaml.safe_dump({**config, "paths": paths}, sort_keys=False))


def work_dir(config, sample, locus):
    return sample_dir(config, sample) / "intermediate" / locus


def log_path(config, sample, locus, stage):
    logs = sample_dir(config, sample) / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    return logs / f"{locus}_{stage}.log"
