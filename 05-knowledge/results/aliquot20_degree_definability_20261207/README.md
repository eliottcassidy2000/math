# Naming 20 after the arithmetic labels are erased

## What the Turing-degree comparison says

In the full Turing-degree order the bottom is named in one universal block, by ∀x (d ≤ x). The cited [bounds table](https://github.com/jrobert1430-cyber/turing-degrees-delta6#summary-of-bounds-in-pure-mathcald-le_t) reports that this is the only universal singleton and attributes the Π20 result for degrees at or below 0′, and subsequent Π11 improvement, to Kjos-Hanssen. The indices count alternating quantifier blocks, not individual variables, runtime, degree levels, or a sharp lower bound. The [OpenAI formalization](https://github.com/openai/math/blob/main/lean/docs/241.md) proves rigidity of the **full** degree order, not the quantitative bound, and not rigidity of the order restricted to [0,0′]. Rigidity eliminates a necessary obstruction to parameter-free definability, but it is not sufficient by itself in general: the well-order ω₁ is rigid and has more points than first-order formulas. Quantitative naming requires a separate coding and decoding argument. The linked repository proposes Δ6 singleton definitions for all arithmetic degrees and Δ6 definitions of iterated jump; its [verification boundary](https://github.com/jrobert1430-cyber/turing-degrees-delta6/blob/main/docs/VERIFICATION_BOUNDARY.md) separates kernel-checked syntax and parameterized semantics from the paper-level realization in the actual degree order. We do not independently certify that realization here.

## A literal aliquot decoder

Prior notes gave the [20/28/36 divisor slots](../aliquot20_fermat_mersenne_sandwich_20261205/README.md), the [18/20/22 reflected readout](../aliquot_reflection_six_golden_rails_20261206/README.md), and [two routes to 400](../micro_macro_descent_atlas_20261205/ALIQUOT-20-PROJECTIVE-400-AND-FERMAT-32.md). Those charts use arithmetic coordinates. Here erase them. Let E(a,b) mean s(a)=b on the nonnegative integers, taking s(0)=0. Mark only the vertex r=22. Then the exact incoming levels are

    34, 361 → 20 ┐
                  ├→ 22
       1369 → 38 ┘

The depth-one incoming picture permits transposing 20 and 38 while fixing 22. Depth two distinguishes them by the multiplicities 2 and 1. The existential formula below names 20 relative to r:

    E(x,r) ∧ ∃u,v [u≠v ∧ E(u,x) ∧ E(v,x)].

So does the following universal formula, which denies any *competing* two-parent witness:

    E(x,r) ∧ ∀z,u,v [(E(z,r) ∧ u≠v ∧ E(u,z) ∧ E(v,z)) ⇒ z=x].

The universal version needs the certified existence of a two-parent witness somewhere in the fibre; otherwise its implication would be vacuous. It uses three quantified variables but only **one** block. The local decoder is Δ1 in the parameterized arrow language. It neither removes the mark on 22 nor asserts that 20 is undefinable without it. At r=13 there is a second instance: 27 and 35 are its only parents, with two and three parents respectively. The same construction with three witnesses recovers 35.

### Finite certification of the entire inverse fibres

For m>1 every predecessor n of m is composite. If p is its least prime factor, 1 and n/p are distinct proper divisors, so n/p≤m−1 and p≤n/p imply n≤(m−1)². This cutoff proves exhaustiveness rather than testing an arbitrary range. An elementary divisor-pair replay is:

~~~python
from math import isqrt

def aliquot(n):
    if n <= 1:
        return 0
    result = 1
    for d in range(2, isqrt(n)+1):
        q, r = divmod(n, d)
        if r == 0:
            result += d if q == d else d+q
    return result

for m, expected in [(20,[34,361]), (22,[20,38]), (38,[1369]),
                    (13,[27,35]), (27,[69,133]), (35,[93,145,253])]:
    assert [n for n in range(1,(m-1)**2+1) if aliquot(n)==m] == expected
~~~

## Transferable principle: compare completed inverse witnesses, not just outcomes

For any binary relation E, a marked fibre has a one-block existential and a one-block universal singleton description when exactly one member admits some given quantifier-free existential witness pattern. As above, existential asserts a witness at the target; universal rules out witnesses at every competitor. The same proof works for witnesses recording colored arcs, loops, port labels, and simultaneous incidences in a metagraph. This is a selector *inside an already located fibre*, not a universal construction for all counts. The relevant next metagraph test is whether two nodes with the same blue/black local counts separate when we preserve which second-step continuations share a first step; pooling the continuations can erase the very asymmetry the formula needs.

Do not identify four different meanings of 20: an aliquot input, the cardinality of a point set, the order of an affine label group, and a bound on quantifier blocks. The shared question is which information survives erasure, not a numerical equality between those structures.
