"""Carry a Percolator model to a file whose features are not the same columns.

PercolatorAdapter writes the pin file of each call from what that call reads:
one ``chargeN`` column for every charge from the lowest to the highest charge
of its matches. Percolator reads the weights of ``-init_weights`` by position,
not by name. A model learned on runs with charges 2 to 5 and applied to a run
with charges 2 to 3 would put the weight of ``charge4`` on ``enzN`` and shift
every weight after it.

This module reads the feature names of both sides and writes, for the file a
model is applied to, the model's weights in that file's column order:

- a feature the file has and the model has gets the model's weight;
- a charge column the model has and the file lacks is left out: no match of
  the file has that charge, so the column would be zero for every match;
- a charge the model never saw, or any other feature one side lacks, makes the
  model unusable for that file (``IncompatibleFeatures``). The charge columns
  are one-hot and absorbed into the intercept, so a match of an unseen charge
  would get an arbitrary offset.

The intercept (``m0``) is kept. The raw weights are those of the first
cross-validation fold, the ones ``-init_weights`` reads from an unchanged
weights file, so a file whose columns match gets the same model either way.

Streamlit-free: execution() runs it in the workflow process.
"""
from __future__ import annotations

import re
from pathlib import Path

INTERCEPT = "m0"
# Percolator reads these right after SpecId and Label as metadata, not features
# (SetHandler::readTab, the optional headers before the first feature).
_OPTIONAL = {"scannr", "expmass", "calcmass", "rt", "retentiontime", "filename", "spectrafile"}
_TRAILING = {"peptide", "proteins"}
_CHARGE = re.compile(r"^charge(\d+)$")


class IncompatibleFeatures(ValueError):
    """The model's features cannot be mapped onto the file's by name."""


def _numeric(line: str) -> bool:
    return bool(line) and (line[0] == "-" or line[0].isdigit())


def read_weights(path) -> tuple[list[str], list[float]]:
    """Feature names (without the intercept) and the raw weights, intercept last.

    A weights file written by ``-weights`` holds, for each fold, a line of
    feature names ending in ``m0``, the normalized weights and the raw weights.
    The first fold's raw weights are returned, as ``-init_weights`` reads them.
    """
    lines = [l.rstrip("\n") for l in Path(path).read_text(encoding="utf-8").splitlines()]
    lines = [l for l in lines if l.strip() and not l.startswith("#")]
    names = None
    folds = []
    i = 0
    while i < len(lines):
        if not _numeric(lines[i]):
            header = lines[i].split("\t")
            if header[-1] != INTERCEPT:
                raise IncompatibleFeatures(f"weights file without an intercept column: {path}")
            if names is not None and header[:-1] != names:
                raise IncompatibleFeatures(f"folds with different features in {path}")
            names = header[:-1]
            # normalized line, then raw line
            if i + 2 >= len(lines):
                raise IncompatibleFeatures(f"truncated weights file: {path}")
            raw = [float(v) for v in lines[i + 2].split("\t")]
            if len(raw) != len(names) + 1:
                raise IncompatibleFeatures(f"weights and feature names differ in length in {path}")
            folds.append(raw)
            i += 3
        else:
            i += 1
    if names is None or not folds:
        raise IncompatibleFeatures(f"no weights in {path}")
    return names, folds[0]


def pin_features(path) -> list[str]:
    """The feature names Percolator reads from a pin file's header."""
    with open(path, encoding="utf-8") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
    columns = header[2:]  # SpecId, Label
    while columns and columns[0].lower() in _OPTIONAL:
        columns = columns[1:]
    while columns and columns[-1].lower() in _TRAILING:
        columns = columns[:-1]
    return columns


def align(names: list[str], raw: list[float], target: list[str]) -> list[float]:
    """The model's raw weights in the order of ``target``, intercept last.

    Raises ``IncompatibleFeatures`` when a feature cannot be mapped by name.
    """
    weight = dict(zip(names, raw[:-1]))
    other = lambda cols: {c for c in cols if not _CHARGE.match(c)}  # noqa: E731
    if other(names) != other(target):
        missing = sorted(other(names) ^ other(target))
        raise IncompatibleFeatures(f"features on one side only: {', '.join(missing)}")
    unseen = [c for c in target if _CHARGE.match(c) and c not in weight]
    if unseen:
        raise IncompatibleFeatures(f"charges the model was not trained on: {', '.join(unseen)}")
    return [weight[c] for c in target] + [raw[-1]]


def write_weights(path, names: list[str], raw: list[float]) -> None:
    """Write raw weights in the layout ``-init_weights`` reads.

    Percolator skips to the first line of numbers and reads the line after it,
    so the raw weights are written twice, as the normalized and the raw line.
    """
    numbers = "\t".join(repr(float(v)) for v in raw)
    Path(path).write_text(
        "# Weights of a model learned on other files, aligned to this file's features by name\n"
        + "\t".join(names + [INTERCEPT]) + "\n" + numbers + "\n" + numbers + "\n",
        encoding="utf-8",
    )


def weights_for(model, pin, out) -> bool:
    """Write the model's weights for the file of ``pin`` to ``out``.

    Returns False when the file's features already are the model's (``model``
    applies as it is, nothing is written). Raises ``IncompatibleFeatures`` when
    the model cannot be mapped onto them.
    """
    names, raw = read_weights(model)
    target = pin_features(pin)
    if target == names:
        return False
    write_weights(out, target, align(names, raw, target))
    return True
