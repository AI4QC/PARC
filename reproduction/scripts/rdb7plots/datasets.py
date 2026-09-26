# -*- coding: utf-8 -*-
"""Dataset resolution and CSV loading.

``--dataset full`` reads the complete benchmark from ``data/benchmarks/``;
``--dataset easy`` and ``--dataset intermediate`` read the difficulty-tiered
Green (RDB7) subsets from ``data/tiers/``.  The copies under ``archive/v1_superseded/``
are byte-identical duplicates and are not used.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import pandas as pd

from .config import ROOT_DIR


@dataclass(frozen=True)
class DatasetSpec:
    """Where one ``--dataset`` choice reads from and writes to."""

    name: str
    label: str            # row/panel label, e.g. "Green24k"
    data_dir: Path        # directory holding the CSV files
    reaction: str         # forward+backward reactions
    reaction_f: Optional[str]
    reaction_b: Optional[str]
    mol: str              # molecule-level file (TS rows carry the NN std)
    out_dir: Path
    is_full: bool         # full benchmark (GMTKN55 + BH9 + Green) vs Green-only

    def path(self, filename: str) -> Path:
        return self.data_dir / filename


_FULL = DatasetSpec(
    name="full",
    label="Green24k",
    data_dir=ROOT_DIR / "data" / "benchmarks",
    reaction="Green-reaction.csv",
    reaction_f=None,
    reaction_b=None,
    mol="Green-mol.csv",
    out_dir=ROOT_DIR / "reproduction" / "results",
    is_full=True,
)

_EASY = DatasetSpec(
    name="easy",
    label="Green-easy",
    data_dir=ROOT_DIR / "data" / "tiers",
    reaction="Green-reaction-easy.csv",
    reaction_f="Green-reaction-easy-f.csv",
    reaction_b="Green-reaction-easy-b.csv",
    mol="Green-mol-easy-ts.csv",
    out_dir=ROOT_DIR / "reproduction" / "results" / "easy",
    is_full=False,
)

_INTERMEDIATE = DatasetSpec(
    name="intermediate",
    label="Green-intermediate",
    data_dir=ROOT_DIR / "data" / "tiers",
    reaction="Green-reaction-intermediate.csv",
    reaction_f="Green-reaction-intermediate-f.csv",
    reaction_b="Green-reaction-intermediate-b.csv",
    mol="Green-mol-intermediate-ts.csv",
    out_dir=ROOT_DIR / "reproduction" / "results" / "intermediate",
    is_full=False,
)

DATASETS = {s.name: s for s in (_FULL, _EASY, _INTERMEDIATE)}


def resolve(name: str, out_dir: Optional[str] = None) -> DatasetSpec:
    """Look up a ``--dataset`` choice, optionally overriding the output dir."""
    try:
        spec = DATASETS[name]
    except KeyError:
        raise SystemExit(
            f"unknown dataset {name!r}; choose from {sorted(DATASETS)}"
        ) from None
    if out_dir is not None:
        spec = DatasetSpec(**{**spec.__dict__, "out_dir": Path(out_dir)})
    spec.out_dir.mkdir(parents=True, exist_ok=True)
    return spec


def read_csv_or_none(path: Path) -> Optional[pd.DataFrame]:
    """Read a CSV, returning ``None`` (with a warning) if it is missing or empty.

    ``data/benchmarks/Green-mol.csv`` was once truncated to a 2-byte
    placeholder and had to be restored from git history. It is intact now;
    this guard stays so that a recurrence degrades gracefully rather than
    crashing with ``EmptyDataError``.
    """
    path = Path(path)
    if not path.exists():
        print(f"WARNING: {path} does not exist -- skipping what depends on it.")
        return None
    try:
        df = pd.read_csv(path)
    except pd.errors.EmptyDataError:
        print(f"WARNING: {path} is empty -- skipping what depends on it.")
        return None
    if df.empty:
        print(f"WARNING: {path} has no rows -- skipping what depends on it.")
        return None
    return df


def read_csv(path: Path) -> pd.DataFrame:
    """Read a CSV that the caller cannot do without."""
    df = read_csv_or_none(path)
    if df is None:
        raise SystemExit(f"required input {path} is missing or empty")
    return df


def strip_direction(reactions: pd.Series) -> pd.Series:
    """``rxn000003_f`` / ``02_121_b`` -> the base reaction id.

    Anchored on the end of the string, so an id that happens to contain
    ``_f`` or ``_b`` in the middle survives intact.
    """
    return reactions.str.replace(r"_[fb]$", "", regex=True)


def ts_rows(mol: pd.DataFrame) -> pd.DataFrame:
    """The transition-state rows of a molecule-level table.

    The tiered ``*-mol-*-ts.csv`` files are TS-only already, but they still
    carry the ``type`` column, so one filter serves both layouts.
    """
    if "type" in mol.columns:
        return mol[mol["type"] == "TS"].copy()
    return mol.copy()
