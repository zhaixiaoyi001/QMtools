"""
reactions.py - Reaction profiles, energetic spans and forward barriers.

Copyright (C) 2026 Xiaoyi Zhai <zhaixiaoyi001@outlook.com>

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
"""

from collections import Counter
import csv
from dataclasses import dataclass
from io import StringIO
import math
from pathlib import Path
import re

from ._files import write_text
from .thermochemistry import HARTREE_TO_KCAL_MOL

_LEGACY_HEADER = re.compile(r"^-{2,}\s*Reaction\s*-{2,}$", re.I)
_HEADER = re.compile(r"\[(open|cycle)\s+([\w.-]+)(?:\s+catalyst=([^\s\[\]]+))?\]")


@dataclass(frozen=True, slots=True)
class ReactionStep:
    reactants: tuple[str, ...]
    products: tuple[str, ...]
    transition_state: bool = False

    @property
    def equation(self):
        return " + ".join(self.reactants) + " = " + " + ".join(self.products)


@dataclass(frozen=True, slots=True)
class ReactionPath:
    name: str
    kind: str
    steps: tuple[ReactionStep, ...]
    catalyst: str | None = None

    @property
    def species(self):
        return frozenset(name for step in self.steps for side in (step.reactants, step.products) for name in side)


@dataclass(frozen=True, slots=True)
class ProfilePoint:
    index: int
    label: str
    kind: str
    delta_g_kcal_mol: float
    step_delta_g_kcal_mol: float
    reaction: str


@dataclass(frozen=True, slots=True)
class PathAnalysis:
    name: str
    kind: str
    points: tuple[ProfilePoint, ...]
    energetic_span_kcal_mol: float | None
    forward_barrier_kcal_mol: float | None
    intermediate: ProfilePoint | None
    transition_state: ProfilePoint | None


def read_reaction_model(path) -> tuple[ReactionPath, ...]:
    paths = []
    names = set()
    steps = []
    name, kind, catalyst = "path-1", "unannotated", None

    def finish_path():
        if steps:
            if name in names:
                raise ValueError(f"{path}: duplicate path name {name}")
            names.add(name)
            paths.append(ReactionPath(name, kind, tuple(steps), catalyst))
            steps.clear()
        elif kind != "unannotated":
            raise ValueError(f"{path}: path {name} has no reactions")

    with Path(path).open(encoding="utf-8-sig") as stream:
        for number, raw in enumerate(stream, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            if match := _HEADER.fullmatch(line):
                finish_path()
                kind, name, catalyst = match.groups()
                if (kind == "cycle") != (catalyst is not None):
                    raise ValueError(f"{path}:{number}: cycle headers require a catalyst, open headers omit it")
                continue
            if _LEGACY_HEADER.fullmatch(line):
                finish_path()
                name, kind, catalyst = f"path-{len(paths) + 1}", "unannotated", None
                continue

            equation, separator, label = line.partition("|")
            left, equals, right = equation.partition("=")
            reactants, products = (tuple(token.strip() for token in part.split("+")) for part in (left, right))
            if not equals or any(re.search(r"[\s=|]", token) or not token for token in reactants + products):
                raise ValueError(f"{path}:{number}: expected a reaction such as A + B = C")
            if separator and (kind == "unannotated" or label.strip() not in {"ts", "intermediate"}):
                raise ValueError(f"{path}:{number}: use | ts or | intermediate in an annotated path")
            steps.append(ReactionStep(reactants, products, label.strip() == "ts"))
    finish_path()
    if not paths:
        raise ValueError(f"{path}: no reaction paths")
    return tuple(paths)


def _validate_cycle(path):
    net = Counter()
    for step in path.steps:
        net.update(step.products)
        net.subtract(step.reactants)
    if (path.catalyst is None or path.catalyst not in path.steps[0].reactants
        or path.catalyst not in path.steps[-1].products or net[path.catalyst] != 0):
        raise ValueError(f"{path.name}: the cycle does not regenerate catalyst {path.catalyst}")


def analyze_path(path: ReactionPath, gibbs_hartree) -> PathAnalysis:
    if not path.steps:
        raise ValueError(f"{path.name}: no reactions")
    if path.kind == "cycle":
        _validate_cycle(path)
    elif path.kind not in {"open", "unannotated"}:
        raise ValueError(f"Unknown reaction path kind {path.kind!r}")
    if path.steps[-1].transition_state:
        raise ValueError(f"{path.name}: the endpoint must be a stable state")
    missing = path.species.difference(gibbs_hartree)
    if missing:
        raise ValueError(f"{path.name}: missing Gibbs energies for {', '.join(sorted(missing))}")
    energy = {species: float(gibbs_hartree[species]) for species in path.species}
    if not all(map(math.isfinite, energy.values())):
        raise ValueError(f"{path.name}: Gibbs energies must be finite")

    points = [ProfilePoint(0, " + ".join(path.steps[0].reactants), "entry", 0.0, 0.0, "")]
    cumulative = 0.0
    for i, step in enumerate(path.steps, 1):
        net = Counter(step.products)
        net.subtract(step.reactants)
        increment = math.fsum(coefficient * energy[name] for name, coefficient in net.items()) * HARTREE_TO_KCAL_MOL
        cumulative += increment
        kind = "endpoint" if i == len(path.steps) else ("ts" if step.transition_state else "intermediate")
        points.append(ProfilePoint(i, " + ".join(step.products), kind, cumulative, increment, step.equation))
    if path.kind == "unannotated":
        return PathAnalysis(path.name, path.kind, tuple(points), None, None, None, None)

    transitions = [point for point in points if point.kind == "ts"]
    stable = [point for point in points if point.kind in {"entry", "intermediate"}]
    if not transitions:
        raise ValueError(f"{path.name}: mark at least one transition state with | ts")
    candidates = (
        (ts.delta_g_kcal_mol - mid.delta_g_kcal_mol + (cumulative if ts.index < mid.index else 0.0), ts, mid)
        for ts in transitions for mid in stable
        if path.kind == "cycle" or mid.index < ts.index
    )
    barrier, ts, mid = max(candidates, key=lambda item: item[0])
    span = barrier if path.kind == "cycle" else None
    forward = barrier if path.kind == "open" else None
    return PathAnalysis(path.name, path.kind, tuple(points), span, forward, mid, ts)


def export_profiles(analyses, output_dir, *, overwrite=False):
    output_dir = Path(output_dir)
    profile_path, summary_path = output_dir / "profile.csv", output_dir / "summary.csv"
    if not overwrite:
        for path in (profile_path, summary_path):
            if path.exists() or path.is_symlink():
                raise FileExistsError(path)
    profile = StringIO(newline="")
    summary = StringIO(newline="")
    profile_rows = csv.writer(profile, lineterminator="\n")
    summary_rows = csv.writer(summary, lineterminator="\n")
    profile_rows.writerow(("path", "state_index", "state", "state_kind", "reaction",
                           "step_delta_g_kcal_mol", "delta_g_kcal_mol"))
    summary_rows.writerow(("path", "path_kind", "reaction_delta_g_kcal_mol", "energetic_span_kcal_mol",
                           "forward_barrier_kcal_mol", "intermediate_index", "intermediate",
                           "transition_state_index", "transition_state"))
    for analysis in analyses:
        for point in analysis.points:
            profile_rows.writerow((analysis.name, point.index, point.label, point.kind, point.reaction,
                                   point.step_delta_g_kcal_mol, point.delta_g_kcal_mol))
        mid, ts = analysis.intermediate, analysis.transition_state
        summary_rows.writerow((analysis.name, analysis.kind, analysis.points[-1].delta_g_kcal_mol,
                               analysis.energetic_span_kcal_mol, analysis.forward_barrier_kcal_mol,
                               mid.index if mid else None, mid.label if mid else None,
                               ts.index if ts else None, ts.label if ts else None))
    output_dir.mkdir(parents=True, exist_ok=True)
    write_text(profile_path, profile.getvalue(), overwrite=overwrite)
    write_text(summary_path, summary.getvalue(), overwrite=overwrite)
    return profile_path, summary_path
