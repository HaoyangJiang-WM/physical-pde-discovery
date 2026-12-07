"""Rows of the paper's appendix table of systems: true equations, box, library and its size.

    python src/paper_appendix.py   ->  paper/tab_systems.tex (rows only; pasted into main.tex)
"""
import os
import re

import numpy as np

import domains as dm
import experiments as ex
import small_budget as sb

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
GREEK = {"φ": r"\varphi"}


def tex_term(t):
    if t == "1":
        return ""
    t = t.replace("·", "")
    m = re.fullmatch(r"1/\(1\+(\w)²\)", t)
    if m:
        return r"\frac{1}{1+%s^2}" % m.group(1)
    m = re.fullmatch(r"(\w)/\(1\+(\w)²\)", t)
    if m:
        return r"\frac{%s}{1+%s^2}" % (m.group(1), m.group(2))
    m = re.fullmatch(r"(\w)/\(([\d.]+)\+(\w)\)", t)
    if m:
        return r"\frac{%s}{%s+%s}" % (m.group(1), m.group(2), m.group(3))
    if "(" in t:
        return t.replace("ce(T)", "c\\,e(T)")
    f = t.split("*")
    out = ""
    for v in dict.fromkeys(f):
        k = f.count(v)
        out += GREEK.get(v, v) + ("^%d" % k if k > 1 else "")
    return out


def num(v):
    if abs(v * 3 - round(v * 3)) < 1e-9 and abs(v * 1000 - round(v * 1000)) > 1e-9:
        return chr(92) + "tfrac{%d}{3}" % round(v * 3)
    return "%g" % v


def equation(terms, c):
    parts = []
    for (t, cc), v in terms.items():
        if cc != c:
            continue
        tt = tex_term(t)
        a = abs(v)
        coef = "" if (abs(a - 1) < 1e-12 and tt) else num(a)
        if coef and tt.startswith(chr(92) + "frac{"):              # 4/(1+v^2), 2S/(0.5+S): coefficient into the numerator
            num_, rest = tt[6:].split("}", 1)
            tt, coef = chr(92) + "frac{" + coef + ("" if num_ == "1" else num_) + "}" + rest, ""
        parts.append(("-" if v < 0 else "+") + coef + tt)
    s = "".join(parts)
    return s[1:] if s.startswith("+") else s


def box(lo, hi):
    return r"$" + r"\times".join("[%g,%g]" % (a, b) for a, b in zip(lo, hi)) + r"$"


def rows():
    out = []
    for s in sb.POLY:
        terms, lo, hi = ex.SYSTEMS[s][:3]
        lib = ex.make_system(s, 0.0)["lib"]
        names = ["x", "y", "z"][: len(lo)]
        eqs = r"; ".join(r"$\dot %s=%s$" % (n, equation(terms, c)) for c, n in enumerate(names))
        out.append((s, eqs, box(lo, hi), "monomials, degree $\\le3$", lib.p))
    for s in sorted(dm.MODELS, key=lambda k: NAMES[k].lower()):
        field, title, names, lo, hi, cols, terms = dm.MODELS[s]
        lib = dm.FuncLibrary(cols(names), len(names), lo, hi)
        eqs = r"; ".join(r"$\dot %s=%s$" % (GREEK.get(n, n), equation(terms, c)) for c, n in enumerate(names))
        out.append((s, eqs, box(lo, hi), LIBS[s], lib.p))
    return out


NAMES = dict(sir="SIR", fhn="FitzHugh--Nagumo", selkov="Selkov", toggle="toggle switch", mm="Michaelis--Menten",
             brusselator="Brusselator", binding="reversible binding", arrhenius="Arrhenius", allencahn="Allen--Cahn",
             grain="grain growth", landau="Landau", lorenz="Lorenz", chen="Chen", vanderpol="Van der Pol",
             duffing="Duffing", hopf="Hopf", lotka="Lotka--Volterra")
LIBS = dict(sir="monomials, degree $\\le2$", fhn="monomials, degree $\\le3$", selkov="monomials, degree $\\le3$",
            toggle="monomials $\\le2$, 4 Hill terms", mm="monomials $\\le2$, 3 saturating terms",
            brusselator="monomials, degree $\\le3$", binding="monomials, degree $\\le2$",
            arrhenius="monomials $\\le2$, $e(T)$, $c\\,e(T)$", allencahn="monomials, degree $\\le5$",
            grain="monomials, degree 1--3", landau="monomials, degree 1--5")


if __name__ == "__main__":
    lines = []
    for s, eqs, bx, lib, p in rows():
        lines.append(f"{NAMES[s]} & {eqs} & {bx} & {lib} & {p}" + "\\\\")
        if s == sb.POLY[-1]:
            lines.append(r"\midrule")
    txt = "\n".join(lines) + "\n"
    open(os.path.join(ROOT, "paper", "tab_systems.tex"), "w", encoding="utf-8").write(txt)
    print(txt)
