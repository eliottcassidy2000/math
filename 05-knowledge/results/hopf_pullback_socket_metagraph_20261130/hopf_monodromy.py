"""Quadratic branch-pair moves on the displayed S6 local system."""
from pathlib import Path
from runpy import run_path
from sympy import Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form

PREVIOUS = Path(__file__).resolve().parents[3] / "04-computation" / "hopf_s6_triangle_monodromy_snf_audit_20260824.py"
audit = run_path(str(PREVIOUS))
wedge = audit["exterior_power"]
smith = audit["smith_diagonal"]


def relations(generators, q):
    images = [wedge(g, q) for g in generators]
    return Matrix.hstack(*(g-eye(g.rows) for g in images))


def restricted_generators(a, b, parity):
    if parity == (0, 0):
        return [a, b]
    rep = a if parity[0] else b
    generators = []
    for bit, r in enumerate((eye(4), rep)):
        for g, e in zip((a, b), parity):
            new_bit = bit ^ e
            h = r*g*(rep.inv() if new_bit else eye(4))
            if h != eye(4):
                generators.append(h)
    return generators


def main():
    a = Matrix([[1,0,0,0], [6,0,1,0], [-6,-1,-1,0], [-2,1,0,1]])
    b = Matrix([[1,0,0,0], [0,0,-1,0], [-6,1,0,0], [3,0,1,1]])
    unit = eye(4)
    assert a**3 == unit and a != unit and b**4 == unit and b**2 != unit
    cusp = (a*b).inv()
    assert (cusp-unit)**2 == 0*unit
    assert smith(cusp-unit) == (1,1,0,0)
    assert smith(cusp**2-unit) == (2,2,0,0)
    assert smith(wedge(cusp**2, 3)-unit) == (2,2,0,0)
    for parity in ((0,0), (1,1), (1,0), (0,1)):
        gen = restricted_generators(a, b, parity)
        distinct = parity == (0,1)
        results = [smith(relations(gen, q)) for q in (1,2,3)]
        assert results == [(1,1,1,0), (1,1,1,1,1,0), (1,1,2 if distinct else 1,0)]
        hermite = hermite_normal_form(relations(gen, 3))
        assert hermite == Matrix([[0,0,0], [1,0,0], [0,1,0], [0,0,2 if distinct else 1]])
        print('order-3/4 loop parity:', parity, 'wedge 1,2,3 Smith factors:', results)


if __name__ == '__main__':
    main()
