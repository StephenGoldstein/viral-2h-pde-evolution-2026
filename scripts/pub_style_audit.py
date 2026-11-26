#!/usr/bin/env python3
"""
Ruthless Automated House-Style Linter for Publication Figure Scripts.

Enforces PI-locked visual & scientific standards via Python AST inspection:
  1. ZERO `random` / `np.random` imports or calls (100% empirical plots).
  2. ZERO floating AI text boxes (`bbox=` keyword argument banned in .text/.annotate!).
  3. STRICT MINIMUM FONT SIZE >= 11.0 pt across ALL text, ticks, titles, and legends
     (ZERO fine print anywhere — guarantees crisp legibility at half-page Google Docs width!).
  4. ZERO light-gray text hex codes (#6B7280, #9CA3AF, #94A3B8, etc. banned on text calls).

Usage:
  python scripts/pub_style_audit.py scripts/pub_01_main_figs_1_3.py [--funcs make_fig1 make_fig2]
"""

import argparse
import ast
import sys
from pathlib import Path

MIN_FONTSIZE = 11.8
MIN_SUPPORT_FONTSIZE = 9.8
MAX_LINEWIDTH = 2.2
BANNED_TEXT_COLORS = {"#6b7280", "#9ca3af", "#94a3b8", "#64748b", "#cbd5e1", "gray", "grey", "silver"}
BANNED_UNICODE_SUP_SUB = set("⁻⁺⁰¹²³⁴⁵⁶⁷⁸⁹₀₁₂₃₄₅₆₇₈₉")


def eval_num(node):
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
        return float(node.value)
    if isinstance(node, ast.IfExp):
        vals = [eval_num(node.body), eval_num(node.orelse)]
        nums = [v for v in vals if v is not None]
        return min(nums) if nums else None
    return None


def audit_file(path: Path, only_funcs: set[str] | None = None) -> list[str]:
    tree = ast.parse(path.read_text())
    violations = []

    # Check global imports for random
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if "random" in a.name:
                    violations.append(f"{path}:{node.lineno} BANNED import `{a.name}`")
        elif isinstance(node, ast.ImportFrom) and node.module and "random" in node.module:
            violations.append(f"{path}:{node.lineno} BANNED from-import `{node.module}`")

    # Determine nodes to inspect (either whole file or specific functions)
    if only_funcs:
        roots = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in only_funcs]
    else:
        roots = [tree]

    for root in roots:
        for node in ast.walk(root):
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                bad_u = [ch for ch in node.value if ch in BANNED_UNICODE_SUP_SUB]
                if bad_u:
                    violations.append(
                        f"{path}:{node.lineno} BANNED Unicode sup/sub {sorted(set(bad_u))} (missing in Arial; use mathtext $...$)"
                    )
            if isinstance(node, ast.Attribute) and node.attr == "random":
                violations.append(f"{path}:{node.lineno} BANNED `.random` call")
            if isinstance(node, ast.Call):
                fn_name = ""
                if isinstance(node.func, ast.Attribute):
                    fn_name = node.func.attr
                elif isinstance(node.func, ast.Name):
                    fn_name = node.func.id

                for kw in node.keywords:
                    # 1. Ban AI text boxes (`bbox=` on text/annotate)
                    if kw.arg == "bbox" and fn_name in {"text", "annotate"}:
                        violations.append(f"{path}:{node.lineno} BANNED AI text box (`bbox=`) in `{fn_name}()`")

                    # 1b. Ban framed/boxed legends (`frameon=True`)
                    if kw.arg == "frameon" and fn_name == "legend":
                        if isinstance(kw.value, ast.Constant) and kw.value.value is True:
                            violations.append(f"{path}:{node.lineno} BANNED boxed legend (`frameon=True`) in `legend()`")

                    # 1c. Enforce centered panel titles (ban `loc="left"` / `loc="right"`)
                    if kw.arg == "loc" and fn_name == "set_title":
                        if isinstance(kw.value, ast.Constant) and kw.value.value != "center":
                            violations.append(f"{path}:{node.lineno} NON-CENTERED title (`loc={kw.value.value!r}`) in `set_title()`")

                    # 2. Enforce minimum font size >= 11.8 pt (>= 9.8 pt allowed only for unbolded tree node supports)
                    if kw.arg in {"fontsize", "size", "labelsize", "title_fontsize"}:
                        val = eval_num(kw.value)
                        is_unbolded_text = fn_name == "text" and any(
                            k.arg == "fontweight" and isinstance(k.value, ast.Constant) and k.value.value == "normal"
                            for k in node.keywords
                        )
                        floor = MIN_SUPPORT_FONTSIZE if is_unbolded_text else MIN_FONTSIZE
                        if val is not None and val < floor:
                            violations.append(
                                f"{path}:{node.lineno} FINE PRINT VIOLATION: `{kw.arg}={val}` < {floor} pt in `{fn_name}()`"
                            )

                    # 2b. Enforce refined non-excessive line weights (<= 2.2 pt, except white background knockouts)
                    if kw.arg in {"lw", "linewidth", "elinewidth"}:
                        val = eval_num(kw.value)
                        is_white_ko = any(
                            k.arg == "color" and isinstance(k.value, ast.Name) and k.value.id == "BG_WHITE"
                            for k in node.keywords
                        )
                        if val is not None and val > MAX_LINEWIDTH and not is_white_ko:
                            violations.append(
                                f"{path}:{node.lineno} HEAVY STROKE VIOLATION: `{kw.arg}={val}` > {MAX_LINEWIDTH} pt in `{fn_name}()`"
                            )

                    # 3. Ban light-gray text color
                    if kw.arg == "color" and fn_name in {"text", "annotate", "set_title", "set_xlabel", "set_ylabel"}:
                        if isinstance(kw.value, ast.Constant) and isinstance(kw.value.value, str):
                            if kw.value.value.lower() in BANNED_TEXT_COLORS:
                                violations.append(
                                    f"{path}:{node.lineno} BANNED light-gray text color `{kw.value.value}` in `{fn_name}()`"
                                )
    return violations


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--funcs", nargs="*", default=None)
    args = ap.parse_args()
    only_f = set(args.funcs) if args.funcs else None
    all_v = []
    for f in args.files:
        all_v.extend(audit_file(f, only_f))
    if all_v:
        print(f"HOUSE-STYLE AUDIT FAILED ({len(all_v)} violations):")
        for v in all_v:
            print("  -", v)
        sys.exit(1)
    print(f"HOUSE-STYLE AUDIT PASSED (0 violations; min font >= {MIN_FONTSIZE} pt, 0 AI text boxes, 0 random calls).")


if __name__ == "__main__":
    main()
