#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
V7_bpRNA_align_plus.py

A modular RNA structure aligner that:
1) Reproduces bpRNA-align style reference alignment on .st inputs.
2) Adds a DBN -> bpRNA-semantic parser with Q split into X/E.
3) Keeps both per-nucleotide feature arrays and compressed token views.
4) Provides hybrid mode with a small sequence bonus.
5) Ships with built-in demo/tests for author examples and semantic sanity checks.

Author-facing semantic alphabet
-------------------------------
L/R : left/right stem
H   : hairpin loop
I   : internal loop
B   : bulge
M   : multiloop
X   : exterior loop (between top-level stems, not touching sequence ends)
E   : end / dangling end (exterior run touching 5' or 3' end)

For DBN-only inputs, pseudoknot brackets []{}<> are optionally downgraded to dots.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
from collections import defaultdict
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np


# ============================================================
# 1) Constants and data model
# ============================================================

RIGHT_SYMBOLS = ")]}>"
LEFT_SYMBOLS = "([<{"
STEM_SYMBOLS = set(RIGHT_SYMBOLS + LEFT_SYMBOLS)

PK_LEFT = "[{<"
PK_RIGHT = "]}>"

BASE_MAP = {
    "T": "U",
    "P": "U",   # pseudouridine coarse mapping
    "I": "G",   # inosine coarse mapping
}

SOFT_COMPAT = {("I", "B"), ("B", "I"), ("E", "X"), ("X", "E")}

# Author-style structure substitution matrix.
SCORE_DICTIONARY: Dict[Tuple[str, str], float] = {
    ("M", "M"): 4, ("M", "I"): -4, ("M", "R"): -4, ("M", "L"): -4,
    ("M", "B"): -4, ("M", "E"): -2, ("M", "X"): -2, ("M", "H"): -4,
    ("I", "I"): 2, ("I", "R"): -4, ("I", "L"): -4, ("I", "B"): 0,
    ("I", "E"): -2, ("I", "X"): -2, ("I", "H"): -4,
    ("R", "R"): 6, ("R", "L"): -8, ("R", "B"): -4, ("R", "E"): -4,
    ("R", "X"): -2, ("R", "H"): -4,
    ("L", "L"): 6, ("L", "B"): -4, ("L", "E"): -4, ("L", "X"): -2,
    ("L", "H"): -4,
    ("B", "B"): 2, ("B", "E"): -2, ("B", "X"): -2, ("B", "H"): -4,
    ("E", "E"): 2, ("E", "X"): -2, ("E", "H"): -4,
    ("X", "X"): 2, ("X", "H"): -4,
    ("H", "H"): 4,
}

DEFAULT_GAP_OPEN = -3.0
DEFAULT_GAP_EXTEND = -6.0
CONTEXT_GAP_OPEN = {
    "M": -2.9, "I": -2.8, "R": -2.9, "L": -2.9,
    "B": -2.9, "E": -0.5, "X": -1.7, "H": -1.8,
}
CONTEXT_GAP_EXTEND = {
    "M": -5.7, "I": -5.6, "R": -5.8, "L": -5.8,
    "B": -5.8, "E": -1.0, "X": -3.4, "H": -3.6,
}

SEQ_FEATURE_FACTOR = {
    "L": 1.0, "R": 1.0, "H": 0.75, "I": 0.65, "B": 0.65,
    "M": 0.55, "X": 0.35, "E": 0.35,
}
PURINES = {"A", "G"}
PYRIMIDINES = {"C", "U"}


@dataclass
class StructRecord:
    name: str
    seq: str
    dot: str
    raw_array: str
    feat_array: str
    token_view: str
    token_map: List[Dict[str, int]]
    source: str


@dataclass
class Token:
    ch: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start + 1


@dataclass
class AlignConfig:
    band_width: Optional[int] = 20
    seq_weight: float = 0.35
    seq_match_bonus: float = 1.0
    seq_transition_bonus: float = 0.15
    seq_enabled: bool = True
    width: int = 78


@dataclass
class AlignmentStep:
    op: str
    feat_a: str
    feat_b: str
    base_a: str
    base_b: str
    score: float
    structure_score: float
    sequence_score: float
    gap_kind: str
    matrix: str
    source_matrix: str
    i: int
    j: int


@dataclass
class AlignmentResult:
    mode: str
    score: float
    distance: float
    feature_identity: float
    aligned_features_a: str
    aligned_features_b: str
    aligned_seq_a: str
    aligned_seq_b: str
    match_line: str
    steps: List[AlignmentStep]
    structure_total: float
    sequence_total: float
    gap_open_total: float
    gap_extend_total: float
    gap_open_count: int
    gap_extend_count: int
    final_state: str
    band_width: Optional[int]
    max_matrix: np.ndarray
    path_coords: List[Tuple[int, int]]


# ============================================================
# 2) Input and normalization
# ============================================================

def normalize_base(ch: str) -> str:
    ch = ch.upper()
    return BASE_MAP.get(ch, ch)

def normalize_sequence(seq: str) -> str:
    return "".join(normalize_base(c) for c in seq.strip())


def remove_pseudoknot_pairs_to_dots(dot: str) -> str:
    trans = {c: "." for c in PK_LEFT + PK_RIGHT}
    return "".join(trans.get(ch, ch) for ch in dot)


def parse_pairs_parentheses_only(dot: str) -> Dict[int, int]:
    stack: List[int] = []
    pair: Dict[int, int] = {}
    for i, ch in enumerate(dot):
        if ch == "(":
            stack.append(i)
        elif ch == ")":
            if stack:
                op = stack.pop()
                pair[op] = i
                pair[i] = op
    return pair


def intervals_from_pairs(pair: Dict[int, int]) -> List[Tuple[int, int]]:
    intervals = [(i, j) for i, j in pair.items() if i < j]
    intervals.sort(key=lambda x: (x[1] - x[0], x[0]))
    return intervals


def minimal_enclosing(i: int, intervals: List[Tuple[int, int]]) -> Optional[Tuple[int, int]]:
    best = None
    best_len = None
    for l, r in intervals:
        if l < i < r:
            L = r - l
            if best is None or L < best_len:
                best = (l, r)
                best_len = L
    return best


def build_parent_children(intervals: List[Tuple[int, int]]) -> Dict[Optional[Tuple[int, int]], List[Tuple[int, int]]]:
    parent: Dict[Tuple[int, int], Optional[Tuple[int, int]]] = {}
    for op, cl in intervals:
        parent[(op, cl)] = minimal_enclosing(op, intervals)
    children_map: Dict[Optional[Tuple[int, int]], List[Tuple[int, int]]] = defaultdict(list)
    for child, par in parent.items():
        children_map[par].append(child)
    for key in list(children_map):
        children_map[key].sort()
    return children_map


def is_inside_any_pair(i: int, intervals: List[Tuple[int, int]]) -> bool:
    for l, r in intervals:
        if l < i < r:
            return True
    return False


# ============================================================
# 3) DBN -> bpRNA semantics (your zz_V6 logic upgraded with X/E)
# ============================================================

def infer_feature_array_from_dot(dot: str, *, treat_pseudoknot_as_unpaired: bool = True) -> Tuple[str, str]:
    """
    Returns (feat_array, dot_used)
    feat_array uses L/R/H/I/B/M/X/E and is length-preserving.

    Semantics:
    - paired positions: ( -> L, ) -> R
    - unpaired outside all enclosing pairs:
        run touching 5' or 3' end -> E
        other exterior run         -> X
    - unpaired inside a minimal enclosing pair:
        no child pair      -> H
        >=2 child pairs    -> M
        1 child pair:
            unpaired on both sides of child -> I
            only one side                    -> B
    """
    dot_used = remove_pseudoknot_pairs_to_dots(dot) if treat_pseudoknot_as_unpaired else dot
    n = len(dot_used)
    out = list(dot_used)

    pair = parse_pairs_parentheses_only(dot_used)
    intervals = intervals_from_pairs(pair)
    children_map = build_parent_children(intervals)

    owner: List[Optional[Tuple[int, int]]] = [None] * n
    for i, ch in enumerate(dot_used):
        if ch == ".":
            owner[i] = minimal_enclosing(i, intervals)

    def left_right_counts_for_single_child(par: Tuple[int, int], child: Tuple[int, int]) -> Tuple[int, int]:
        l, r = par
        c_op, c_cl = child
        left_count = 0
        right_count = 0
        for k in range(l + 1, r):
            if dot_used[k] == "." and owner[k] == par:
                if k < c_op:
                    left_count += 1
                elif k > c_cl:
                    right_count += 1
        return left_count, right_count

    # First mark paired positions and interior unpaired positions.
    for i, ch in enumerate(dot_used):
        if ch == "(":
            out[i] = "L"
        elif ch == ")":
            out[i] = "R"
        elif ch != ".":
            out[i] = "X"  # defensive fallback for any other symbol

    for i, ch in enumerate(dot_used):
        if ch != ".":
            continue

        if not is_inside_any_pair(i, intervals):
            # exterior region; split to X/E later per contiguous run
            out[i] = "Q"
            continue

        par = owner[i]
        if par is None:
            out[i] = "Q"
            continue

        childs = children_map.get(par, [])
        if len(childs) == 0:
            out[i] = "H"
        elif len(childs) >= 2:
            out[i] = "M"
        else:
            left_c, right_c = left_right_counts_for_single_child(par, childs[0])
            out[i] = "I" if (left_c > 0 and right_c > 0) else "B"

    # Now split exterior Q -> X/E by contiguous run and boundary contact.
    i = 0
    while i < n:
        if out[i] != "Q":
            i += 1
            continue
        j = i
        while j < n and out[j] == "Q":
            j += 1
        label = "E" if i == 0 or j == n else "X"
        for k in range(i, j):
            out[k] = label
        i = j

    return "".join(out), dot_used


def compress_feature_array(feat_array: str) -> Tuple[str, List[Dict[str, int]]]:
    tokens: List[Token] = []
    n = len(feat_array)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and feat_array[j + 1] == feat_array[i]:
            j += 1
        tokens.append(Token(feat_array[i], i, j))
        i = j + 1
    token_view = "".join(t.ch for t in tokens)
    token_map = [{
        "final_index": idx,
        "char": t.ch,
        "orig_start": t.start,
        "orig_end": t.end,
        "length": t.length,
    } for idx, t in enumerate(tokens)]
    return token_view, token_map


def edit_ss_array(raw_array: str, dotbracket: str) -> str:
    """Convert author raw array S/H/I/B/M/X/E into L/R/H/I/B/M/X/E."""
    out = []
    for s, d in zip(raw_array, dotbracket):
        if s == "S":
            if d in RIGHT_SYMBOLS or d.islower():
                out.append("R")
            elif d in LEFT_SYMBOLS or d.isupper():
                out.append("L")
            else:
                out.append("S")
        else:
            out.append(s)
    return "".join(out)


def raw_from_feat_array(feat_array: str) -> str:
    return feat_array.replace("L", "S").replace("R", "S")


def load_st(path: Path) -> StructRecord:
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 6:
        raise ValueError(f"{path} does not look like a valid .st file")
    name = lines[0].split(":", 1)[1].strip() if lines[0].startswith("#Name:") else path.stem
    seq = normalize_sequence(lines[3].strip())
    dot = lines[4].strip()
    raw_array = lines[5].strip()
    feat_array = edit_ss_array(raw_array, dot)
    token_view, token_map = compress_feature_array(feat_array)
    if not (len(seq) == len(dot) == len(raw_array) == len(feat_array)):
        raise ValueError(f"Length mismatch in {path}")
    return StructRecord(
        name=name, seq=seq, dot=dot, raw_array=raw_array, feat_array=feat_array,
        token_view=token_view, token_map=token_map, source=str(path)
    )


def load_dbn(path: Path, *, name: Optional[str] = None) -> StructRecord:
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if len(lines) == 1:
        raise ValueError("DBN/text input needs at least sequence and dot-bracket lines")
    if len(lines) >= 3 and lines[0].startswith(">"):
        rec_name = lines[0][1:].strip() or path.stem
        seq = normalize_sequence(lines[1])
        dot = lines[2]
    else:
        rec_name = name or path.stem
        seq = normalize_sequence(lines[0])
        dot = lines[1]
    feat_array, dot_used = infer_feature_array_from_dot(dot)
    raw_array = raw_from_feat_array(feat_array)
    token_view, token_map = compress_feature_array(feat_array)
    if len(seq) != len(dot_used):
        raise ValueError(f"Sequence length != structure length in {path}")
    return StructRecord(
        name=rec_name, seq=seq, dot=dot_used, raw_array=raw_array, feat_array=feat_array,
        token_view=token_view, token_map=token_map, source=str(path)
    )


def load_record(path: Path) -> StructRecord:
    if path.suffix.lower() == ".st":
        return load_st(path)
    return load_dbn(path)


# ============================================================
# 4) Alignment scoring
# ============================================================

def lookup_structure_score(a: str, b: str) -> float:
    if (a, b) in SCORE_DICTIONARY:
        return SCORE_DICTIONARY[(a, b)]
    if (b, a) in SCORE_DICTIONARY:
        return SCORE_DICTIONARY[(b, a)]
    raise KeyError(f"No structure score for ({a}, {b})")


def is_transition(a: str, b: str) -> bool:
    return (a in PURINES and b in PURINES) or (a in PYRIMIDINES and b in PYRIMIDINES)


def compatible_features(a: str, b: str) -> bool:
    return a == b or (a, b) in SOFT_COMPAT


def sequence_bonus(base_a: str, base_b: str, feat_a: str, feat_b: str, cfg: AlignConfig) -> float:
    if not cfg.seq_enabled or cfg.seq_weight <= 0:
        return 0.0
    if not compatible_features(feat_a, feat_b):
        return 0.0
    if base_a == "N" or base_b == "N":
        return 0.0
    raw = 0.0
    if base_a == base_b:
        raw = cfg.seq_match_bonus
    elif is_transition(base_a, base_b):
        raw = cfg.seq_transition_bonus
    factor = 0.5 * (SEQ_FEATURE_FACTOR.get(feat_a, 0.5) + SEQ_FEATURE_FACTOR.get(feat_b, 0.5))
    return cfg.seq_weight * raw * factor


def contextual_gap_score(i: int, j: int, direction: str, ss_1: str, ss_2: str, *, extend: bool) -> float:
    lookup = CONTEXT_GAP_EXTEND if extend else CONTEXT_GAP_OPEN
    default = DEFAULT_GAP_EXTEND if extend else DEFAULT_GAP_OPEN

    if direction == "up":
        feat = ss_1[i - 1]
        if i - 2 >= 0 and j - 2 >= 0 and i < len(ss_1) and j < len(ss_2):
            cond = ss_2[j] == ss_1[i] and ss_1[i - 2] == ss_2[j - 1] and ss_1[i] == ss_2[j - 1]
            if cond:
                return lookup.get(feat, default)
        return default

    if direction == "left":
        feat = ss_2[j - 1]
        if i - 2 >= 0 and j - 2 >= 0 and i < len(ss_1) and j < len(ss_2):
            cond = ss_2[j] == ss_1[i] and ss_1[i - 1] == ss_2[j - 2] and ss_1[i] == ss_2[j - 1]
            if cond:
                return lookup.get(feat, default)
        return default

    raise ValueError(f"Unknown gap direction: {direction}")


# ============================================================
# 5) Three-matrix DP and traceback
# ============================================================

def inside_band(i: int, j: int, n: int, m: int, k: int) -> bool:
    if k is None:
        return True
    if m == 0:
        return i == 0
    center = (float(n) / float(m)) * j
    return abs(i - center) <= k


def pick_best(score_m: float, score_x: float, score_y: float) -> Tuple[float, str]:
    if score_m >= score_x and score_m >= score_y:
        return score_m, "m"
    if score_x >= score_m and score_x >= score_y:
        return score_x, "x"
    return score_y, "y"


def choose_final_state(score_x: float, score_y: float, score_m: float) -> Tuple[float, str]:
    if score_m >= score_x and score_m >= score_y:
        return score_m, "m"
    if score_x >= score_y:
        return score_x, "x"
    return score_y, "y"


def next_move(M_dir: np.ndarray, X_dir: np.ndarray, Y_dir: np.ndarray,
              current_matrix: str, direction: str, i: int, j: int) -> Tuple[str, str, int, int]:
    if current_matrix == "m":
        i -= 1
        j -= 1
        current_matrix = direction
    elif current_matrix == "x":
        j -= 1
        current_matrix = direction
    elif current_matrix == "y":
        i -= 1
        current_matrix = direction
    else:
        raise ValueError(f"Unknown matrix {current_matrix}")

    if i < 0 or j < 0:
        raise ValueError("Traceback moved outside matrix")
    if current_matrix == "m":
        direction = M_dir[i, j]
    elif current_matrix == "x":
        direction = X_dir[i, j]
    else:
        direction = Y_dir[i, j]
    return current_matrix, direction, i, j


def traceback_alignment(record_a: StructRecord, record_b: StructRecord,
                        M_dir: np.ndarray, X_dir: np.ndarray, Y_dir: np.ndarray,
                        final_state: str, *, mode: str, cfg: AlignConfig) -> Dict[str, object]:
    s1, s2 = record_a.feat_array, record_b.feat_array
    q1, q2 = record_a.seq, record_b.seq
    i, j = len(s1), len(s2)
    current_matrix = final_state
    direction = M_dir[i, j] if final_state == "m" else (X_dir[i, j] if final_state == "x" else Y_dir[i, j])

    feat_a, feat_b = [], []
    seq_a, seq_b = [], []
    steps: List[AlignmentStep] = []
    coords: List[Tuple[int, int]] = [(i, j)]
    struct_total = 0.0
    seq_total = 0.0
    gap_open_total = 0.0
    gap_extend_total = 0.0
    gap_open_count = 0
    gap_extend_count = 0

    while not (i == 0 and j == 0):
        source_matrix = direction

        # ---- 边界情况：到顶边后只能向左，不再调用 next_move() ----
        if i == 0 and j > 0:
            a_feat, b_feat = "-", s2[j - 1]
            a_base, b_base = "-", q2[j - 1]
            cost = DEFAULT_GAP_OPEN if j == 1 else DEFAULT_GAP_EXTEND
            gap_kind = "open" if j == 1 else "extend"
            step = AlignmentStep(
                "gap_in_a", a_feat, b_feat, a_base, b_base,
                cost, 0.0, 0.0, gap_kind, "x", "x", i, j
            )
            if gap_kind == "open":
                gap_open_total += cost
                gap_open_count += 1
            else:
                gap_extend_total += cost
                gap_extend_count += 1

            feat_a.append(step.feat_a)
            feat_b.append(step.feat_b)
            seq_a.append(step.base_a)
            seq_b.append(step.base_b)
            steps.append(step)

            j -= 1
            current_matrix = "x"
            direction = "x"
            coords.append((i, j))
            continue

        # ---- 边界情况：到左边后只能向上，不再调用 next_move() ----
        elif j == 0 and i > 0:
            a_feat, b_feat = s1[i - 1], "-"
            a_base, b_base = q1[i - 1], "-"
            cost = DEFAULT_GAP_OPEN if i == 1 else DEFAULT_GAP_EXTEND
            gap_kind = "open" if i == 1 else "extend"
            step = AlignmentStep(
                "gap_in_b", a_feat, b_feat, a_base, b_base,
                cost, 0.0, 0.0, gap_kind, "y", "y", i, j
            )
            if gap_kind == "open":
                gap_open_total += cost
                gap_open_count += 1
            else:
                gap_extend_total += cost
                gap_extend_count += 1

            feat_a.append(step.feat_a)
            feat_b.append(step.feat_b)
            seq_a.append(step.base_a)
            seq_b.append(step.base_b)
            steps.append(step)

            i -= 1
            current_matrix = "y"
            direction = "y"
            coords.append((i, j))
            continue

        # ---- 正常内部 traceback ----
        elif current_matrix == "m":
            a_feat, b_feat = s1[i - 1], s2[j - 1]
            a_base, b_base = q1[i - 1], q2[j - 1]
            struct_score = lookup_structure_score(a_feat, b_feat)
            seq_score = sequence_bonus(a_base, b_base, a_feat, b_feat, cfg) if mode == "hybrid" else 0.0
            total = struct_score + seq_score
            struct_total += struct_score
            seq_total += seq_score
            step = AlignmentStep(
                "match", a_feat, b_feat, a_base, b_base,
                total, struct_score, seq_score, "", "m", source_matrix, i, j
            )

        elif current_matrix == "x":
            a_feat, b_feat = "-", s2[j - 1]
            a_base, b_base = "-", q2[j - 1]
            gap_kind = "extend" if source_matrix == "x" else "open"
            cost = contextual_gap_score(i, j, "left", s1, s2, extend=(gap_kind == "extend"))
            if gap_kind == "open":
                gap_open_total += cost
                gap_open_count += 1
            else:
                gap_extend_total += cost
                gap_extend_count += 1
            step = AlignmentStep(
                "gap_in_a", a_feat, b_feat, a_base, b_base,
                cost, 0.0, 0.0, gap_kind, "x", source_matrix, i, j
            )

        else:
            a_feat, b_feat = s1[i - 1], "-"
            a_base, b_base = q1[i - 1], "-"
            gap_kind = "extend" if source_matrix == "y" else "open"
            cost = contextual_gap_score(i, j, "up", s1, s2, extend=(gap_kind == "extend"))
            if gap_kind == "open":
                gap_open_total += cost
                gap_open_count += 1
            else:
                gap_extend_total += cost
                gap_extend_count += 1
            step = AlignmentStep(
                "gap_in_b", a_feat, b_feat, a_base, b_base,
                cost, 0.0, 0.0, gap_kind, "y", source_matrix, i, j
            )

        feat_a.append(step.feat_a)
        feat_b.append(step.feat_b)
        seq_a.append(step.base_a)
        seq_b.append(step.base_b)
        steps.append(step)

        current_matrix, direction, i, j = next_move(
            M_dir, X_dir, Y_dir, current_matrix, direction, i, j
        )
        coords.append((i, j))

    feat_a.reverse()
    feat_b.reverse()
    seq_a.reverse()
    seq_b.reverse()
    steps.reverse()
    coords.reverse()

    aligned_features_a = "".join(feat_a)
    aligned_features_b = "".join(feat_b)
    aligned_seq_a = "".join(seq_a)
    aligned_seq_b = "".join(seq_b)

    matches = 0
    comparable = 0
    for a, b in zip(aligned_features_a, aligned_features_b):
        if a != "-" and b != "-":
            comparable += 1
            if a == b:
                matches += 1
    feature_identity = (matches / comparable) if comparable else 0.0

    diffs = sum(1 for a, b in zip(aligned_features_a, aligned_features_b) if a != b)
    distance = diffs / max(len(aligned_features_a), 1)

    return {
        "distance": distance,
        "feature_identity": feature_identity,
        "aligned_features_a": aligned_features_a,
        "aligned_features_b": aligned_features_b,
        "aligned_seq_a": aligned_seq_a,
        "aligned_seq_b": aligned_seq_b,
        "match_line": build_match_line(aligned_features_a, aligned_features_b),
        "steps": steps,
        "structure_total": struct_total,
        "sequence_total": seq_total,
        "gap_open_total": gap_open_total,
        "gap_extend_total": gap_extend_total,
        "gap_open_count": gap_open_count,
        "gap_extend_count": gap_extend_count,
        "path_coords": coords,
    }


def align_records(record_a: StructRecord, record_b: StructRecord, cfg: AlignConfig, *, mode: str) -> AlignmentResult:
    use_sequence = mode.lower() == "hybrid"
    local_cfg = AlignConfig(
        band_width=cfg.band_width,
        seq_weight=cfg.seq_weight if use_sequence else 0.0,
        seq_match_bonus=cfg.seq_match_bonus,
        seq_transition_bonus=cfg.seq_transition_bonus,
        seq_enabled=use_sequence,
        width=cfg.width,
    )

    s1, s2 = record_a.feat_array, record_b.feat_array
    q1, q2 = record_a.seq, record_b.seq
    n, m = len(s1), len(s2)
    k = cfg.band_width if cfg.band_width is not None else max(n, m)
    if n <= k or m <= k:
        k = min(n, m)

    neg_inf = -1e15
    M = np.full((n + 1, m + 1), neg_inf)
    X = np.full((n + 1, m + 1), neg_inf)
    Y = np.full((n + 1, m + 1), neg_inf)

    M_dir = np.full((n + 1, m + 1), "m", dtype=object)
    X_dir = np.full((n + 1, m + 1), "x", dtype=object)
    Y_dir = np.full((n + 1, m + 1), "y", dtype=object)

    M[0, 0] = 0.0
    X[0, 0] = 0.0
    Y[0, 0] = 0.0
    M_dir[:, 0] = "y"; M_dir[0, :] = "x"
    X_dir[:, 0] = "y"; X_dir[0, :] = "x"
    Y_dir[:, 0] = "y"; Y_dir[0, :] = "x"

    for j in range(1, m + 1):
        if j in range(1, k + 1):
            X[0, j] = DEFAULT_GAP_OPEN + (j - 1) * DEFAULT_GAP_EXTEND
        for d in range(-k, k + 1):
            i = int(math.ceil((float(n) / float(m)) * j + d)) if m > 0 else 0
            if 1 <= i <= n:
                Y[i, 0] = DEFAULT_GAP_OPEN + (i - 1) * DEFAULT_GAP_EXTEND

                struct_score = lookup_structure_score(s1[i - 1], s2[j - 1])
                seq_score = sequence_bonus(q1[i - 1], q2[j - 1], s1[i - 1], s2[j - 1], local_cfg)
                match_score = struct_score + seq_score

                if inside_band(i - 1, j, n, m, k):
                    gap_up_open = contextual_gap_score(i, j, "up", s1, s2, extend=False)
                    gap_up_extend = contextual_gap_score(i, j, "up", s1, s2, extend=True)
                    score_my = M[i - 1, j] + gap_up_open
                    score_xy = X[i - 1, j] + gap_up_open
                    score_yy = Y[i - 1, j] + gap_up_extend
                    Y[i, j], Y_dir[i, j] = pick_best(score_my, score_xy, score_yy)
                else:
                    Y[i, j] = Y[i - 1, j - 1] + contextual_gap_score(i, j, "up", s1, s2, extend=True)
                    Y_dir[i, j] = "y"

                if inside_band(i, j - 1, n, m, k):
                    gap_left_open = contextual_gap_score(i, j, "left", s1, s2, extend=False)
                    gap_left_extend = contextual_gap_score(i, j, "left", s1, s2, extend=True)
                    score_mx = M[i, j - 1] + gap_left_open
                    score_xx = X[i, j - 1] + gap_left_extend
                    score_yx = Y[i, j - 1] + gap_left_open
                    X[i, j], X_dir[i, j] = pick_best(score_mx, score_xx, score_yx)
                else:
                    X[i, j] = X[i - 1, j - 1] + contextual_gap_score(i, j, "left", s1, s2, extend=True)
                    X_dir[i, j] = "x"

                score_mm = M[i - 1, j - 1] + match_score
                score_xm = X[i - 1, j - 1] + match_score
                score_ym = Y[i - 1, j - 1] + match_score
                M[i, j], M_dir[i, j] = pick_best(score_mm, score_xm, score_ym)

    final_score, final_state = choose_final_state(X[n, m], Y[n, m], M[n, m])
    aligned = traceback_alignment(record_a, record_b, M_dir, X_dir, Y_dir, final_state, mode=mode, cfg=local_cfg)
    max_matrix = np.maximum.reduce([M, X, Y])
    return AlignmentResult(
        mode=mode,
        score=float(final_score),
        distance=aligned["distance"],
        feature_identity=aligned["feature_identity"],
        aligned_features_a=aligned["aligned_features_a"],
        aligned_features_b=aligned["aligned_features_b"],
        aligned_seq_a=aligned["aligned_seq_a"],
        aligned_seq_b=aligned["aligned_seq_b"],
        match_line=aligned["match_line"],
        steps=aligned["steps"],
        structure_total=aligned["structure_total"],
        sequence_total=aligned["sequence_total"],
        gap_open_total=aligned["gap_open_total"],
        gap_extend_total=aligned["gap_extend_total"],
        gap_open_count=aligned["gap_open_count"],
        gap_extend_count=aligned["gap_extend_count"],
        final_state=final_state,
        band_width=cfg.band_width,
        max_matrix=max_matrix,
        path_coords=aligned["path_coords"],
    )


# ============================================================
# 6) Reporting helpers
# ============================================================

def build_match_line(a: str, b: str) -> str:
    chars = []
    for x, y in zip(a, b):
        if x == y and x != "-":
            chars.append("|")
        elif x == "-" or y == "-":
            chars.append(" ")
        elif compatible_features(x, y):
            chars.append(":")
        else:
            chars.append(".")
    return "".join(chars)


def format_alignment(title: str, a: str, line: str, b: str, *, width: int = 78) -> str:
    chunks = [f"{title}"]
    for i in range(0, len(a), width):
        chunks.append(a[i:i+width])
        chunks.append(line[i:i+width])
        chunks.append(b[i:i+width])
        chunks.append("")
    return "\n".join(chunks).rstrip()


def result_to_dict(res: AlignmentResult) -> Dict[str, object]:
    out = asdict(res)
    out["max_matrix_shape"] = list(res.max_matrix.shape)
    out["steps"] = [asdict(s) for s in res.steps]
    del out["max_matrix"]
    return out


def run_self_score(record: StructRecord, cfg: AlignConfig, *, mode: str) -> float:
    res = align_records(record, record, cfg, mode=mode)
    return float(res.score)


def safe_norm(score: float, aa: float, bb: float) -> float:
    denom = math.sqrt(max(aa, 1e-12) * max(bb, 1e-12))
    return score / denom if denom else 0.0


def feature_run_summary(record: StructRecord) -> str:
    parts = [f"{t['char']}{t['length']}" for t in record.token_map]
    return " ".join(parts)


# ============================================================
# 7) Optional comparison against author module
# ============================================================

def load_official_module(module_path: Path):
    spec = importlib.util.spec_from_file_location("bpRNA_align_module", str(module_path))
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load module from {module_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def compare_with_official(module_path: Path, record_a: StructRecord, record_b: StructRecord, band: int) -> Dict[str, object]:
    mod = load_official_module(module_path)
    arr_a = mod.edit_ss_array(record_a.raw_array, record_a.dot)
    arr_b = mod.edit_ss_array(record_b.raw_array, record_b.dot)
    off_a, off_b, off_dist, off_score, *_ = mod.score_alignment(arr_a, arr_b, band)
    return {
        "score": float(off_score),
        "distance": float(off_dist),
        "aligned_features_a": off_a,
        "aligned_features_b": off_b,
    }


# ============================================================
# 8) Visualization
# ============================================================

def make_visualization(record_a: StructRecord, record_b: StructRecord,
                       ref_res: AlignmentResult, hyb_res: AlignmentResult,
                       out_png: Path) -> None:
    fig = plt.figure(figsize=(12, 8))
    gs = fig.add_gridspec(3, 1, height_ratios=[1.2, 1.2, 2.2])

    ax1 = fig.add_subplot(gs[0, 0])
    ax1.set_title("Per-position feature arrays")
    ax1.text(0.01, 0.7, f"{record_a.name}: {record_a.feat_array}", family="monospace", fontsize=8)
    ax1.text(0.01, 0.35, f"{record_b.name}: {record_b.feat_array}", family="monospace", fontsize=8)
    ax1.axis("off")

    ax2 = fig.add_subplot(gs[1, 0])
    ax2.set_title("Compressed token views")
    ax2.text(0.01, 0.7, f"{record_a.name}: {feature_run_summary(record_a)}", family="monospace", fontsize=9)
    ax2.text(0.01, 0.35, f"{record_b.name}: {feature_run_summary(record_b)}", family="monospace", fontsize=9)
    ax2.axis("off")

    ax3 = fig.add_subplot(gs[2, 0])
    ax3.set_title("Reference vs Hybrid score summary")
    labels = ["score", "distance", "feature_identity", "seq_total"]
    ref_vals = [ref_res.score, ref_res.distance, ref_res.feature_identity, ref_res.sequence_total]
    hyb_vals = [hyb_res.score, hyb_res.distance, hyb_res.feature_identity, hyb_res.sequence_total]
    x = np.arange(len(labels))
    width = 0.35
    ax3.bar(x - width/2, ref_vals, width, label="reference")
    ax3.bar(x + width/2, hyb_vals, width, label="hybrid")
    ax3.set_xticks(x)
    ax3.set_xticklabels(labels)
    ax3.legend()
    fig.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


# ============================================================
# 9) Tests / demos
# ============================================================

def semantic_examples() -> List[Dict[str, str]]:
    examples = []
    for name, dot in [
        ("end_example", "..(((...)))"),
        ("exterior_example", "(((...)))..(((...)))"),
        ("bulge_example", "((..((...))).)"),
    ]:
        feat, used = infer_feature_array_from_dot(dot)
        examples.append({"name": name, "dot": dot, "used": used, "feat": feat})
    return examples


def run_author_demo(a_path: Path, b_path: Path, out_dir: Path,
                    official_module: Optional[Path] = None,
                    band: int = 20, seq_weight: float = 0.35) -> Dict[str, object]:
    out_dir.mkdir(parents=True, exist_ok=True)
    record_a = load_record(a_path)
    record_b = load_record(b_path)
    cfg = AlignConfig(band_width=band, seq_weight=seq_weight)

    ref_res = align_records(record_a, record_b, cfg, mode="reference")
    hyb_res = align_records(record_a, record_b, cfg, mode="hybrid")

    ref_self_a = run_self_score(record_a, cfg, mode="reference")
    ref_self_b = run_self_score(record_b, cfg, mode="reference")
    hyb_self_a = run_self_score(record_a, cfg, mode="hybrid")
    hyb_self_b = run_self_score(record_b, cfg, mode="hybrid")

    payload = {
        "record_a": {
            "name": record_a.name, "source": record_a.source,
            "feat_array": record_a.feat_array, "token_view": record_a.token_view,
            "token_summary": feature_run_summary(record_a),
        },
        "record_b": {
            "name": record_b.name, "source": record_b.source,
            "feat_array": record_b.feat_array, "token_view": record_b.token_view,
            "token_summary": feature_run_summary(record_b),
        },
        "reference": result_to_dict(ref_res),
        "hybrid": result_to_dict(hyb_res),
        "normalized": {
            "reference": safe_norm(ref_res.score, ref_self_a, ref_self_b),
            "hybrid": safe_norm(hyb_res.score, hyb_self_a, hyb_self_b),
        },
        "semantic_examples": semantic_examples(),
    }

    if official_module is not None and official_module.exists():
        payload["official_compare"] = compare_with_official(official_module, record_a, record_b, band)

    json_path = out_dir / "v7_demo_results.json"
    json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    md_lines = []
    md_lines.append("# V7 bpRNA-align++ demo\n")
    md_lines.append("## Module-level design\n")
    md_lines.append("1. Input layer: `.st` preferred, DBN fallback with `Q -> X/E` semantic split.\n")
    md_lines.append("2. Semantic layer: per-nucleotide `L/R/H/I/B/M/X/E` plus compressed token view.\n")
    md_lines.append("3. Alignment core: three-matrix global DP with author-style inverted/contextual affine gaps.\n")
    md_lines.append("4. Scoring: author structure matrix + optional light sequence bonus in hybrid mode.\n")
    md_lines.append("5. Evaluation: raw score, normalized score, feature identity, and optional official-module comparison.\n")
    md_lines.append("\n## Records\n")
    md_lines.append(f"- A: **{record_a.name}** from `{record_a.source}`\n")
    md_lines.append(f"- B: **{record_b.name}** from `{record_b.source}`\n")
    md_lines.append("\n## Semantic examples (`Q` split check)\n")
    for ex in payload["semantic_examples"]:
        md_lines.append(f"- {ex['name']}: `{ex['dot']}` -> `{ex['feat']}`\n")
    md_lines.append("\n## Reference mode\n")
    md_lines.append(f"- score: {ref_res.score:.2f}\n")
    md_lines.append(f"- distance: {ref_res.distance:.4f}\n")
    md_lines.append(f"- feature identity: {ref_res.feature_identity:.4f}\n")
    md_lines.append(f"- normalized score: {payload['normalized']['reference']:.4f}\n")
    md_lines.append("\n```text\n")
    md_lines.append(format_alignment(
        "reference feature alignment",
        ref_res.aligned_features_a, ref_res.match_line, ref_res.aligned_features_b,
        width=cfg.width
    ))
    md_lines.append("\n```\n")

    md_lines.append("\n## Hybrid mode\n")
    md_lines.append(f"- score: {hyb_res.score:.2f}\n")
    md_lines.append(f"- distance: {hyb_res.distance:.4f}\n")
    md_lines.append(f"- feature identity: {hyb_res.feature_identity:.4f}\n")
    md_lines.append(f"- sequence total bonus: {hyb_res.sequence_total:.2f}\n")
    md_lines.append(f"- normalized score: {payload['normalized']['hybrid']:.4f}\n")
    md_lines.append("\n```text\n")
    md_lines.append(format_alignment(
        "hybrid feature alignment",
        hyb_res.aligned_features_a, hyb_res.match_line, hyb_res.aligned_features_b,
        width=cfg.width
    ))
    md_lines.append("\n```\n")

    if "official_compare" in payload:
        off = payload["official_compare"]
        md_lines.append("\n## Official module comparison\n")
        md_lines.append(f"- official score: {off['score']:.2f}\n")
        md_lines.append(f"- official distance: {off['distance']:.4f}\n")
        md_lines.append(f"- score delta (V7 reference - official): {ref_res.score - off['score']:.4f}\n")
        md_lines.append(f"- alignment identical: {str(ref_res.aligned_features_a == off['aligned_features_a'] and ref_res.aligned_features_b == off['aligned_features_b'])}\n")

    md_path = out_dir / "v7_demo_report.md"
    md_path.write_text("".join(md_lines), encoding="utf-8")

    png_path = out_dir / "v7_demo.png"
    make_visualization(record_a, record_b, ref_res, hyb_res, png_path)

    return {
        "json": str(json_path),
        "md": str(md_path),
        "png": str(png_path),
        "payload": payload,
    }


# ============================================================
# 10) CLI
# ============================================================

def main() -> None:
    parser = argparse.ArgumentParser(description="V7 bpRNA-align++")
    parser.add_argument("--a", type=Path, help="First input (.st preferred, .dbn/text also supported)")
    parser.add_argument("--b", type=Path, help="Second input")
    parser.add_argument("--band", type=int, default=20)
    parser.add_argument("--seq-weight", type=float, default=0.35)
    parser.add_argument("--official-module", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, default=Path("v7_out"))
    parser.add_argument("--demo", action="store_true", help="Run the author demo pair from local files if present")
    args = parser.parse_args()

    if args.demo:
        a = args.a or Path("bpRNA_RFAM_1154.st")
        b = args.b or Path("bpRNA_PDB_528.st")
        out = run_author_demo(a, b, args.out_dir, args.official_module, band=args.band, seq_weight=args.seq_weight)
        print(json.dumps({"ok": True, **{k: v for k, v in out.items() if k != "payload"}}, ensure_ascii=False, indent=2))
        return

    if not args.a or not args.b:
        parser.error("Need --a and --b, or use --demo")

    out = run_author_demo(args.a, args.b, args.out_dir, args.official_module, band=args.band, seq_weight=args.seq_weight)
    print(json.dumps({"ok": True, **{k: v for k, v in out.items() if k != "payload"}}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
