# Exactly three ternary bypass blocks over Z[1/30]

This sharpens the [S-unit/torsion threshold](https://github.com/eliottcassidy2000/math/commit/9944082ef566b7c4c22d381f38834661c054d874). The auxiliary unit equation is the same arithmetic behind the archive's [Størmer/Ramanujan phase repairs](https://github.com/eliottcassidy2000/math/commit/aec4698c0712894169fd113337bbc6081a23d79f), but it now controls *simultaneous* differences after multiplying sets. Compare the seminar's [integral golden Petersen gain](https://github.com/eliottcassidy2000/math/commit/38c42654842de3e0b45424490174ddad842c2358): in the golden ring, a single ramified reduction decides the corresponding depth problem.

## Exact statement

Let \(U=R^\times\). A block is a finite \(A_i\subset U\) such that all differences of distinct gains are units. A common terminal bypass is \(b\in U\) for which every difference \(b-a_1\cdots a_k\) is a unit. A sign block means a unit multiple of \(\{1,-1\}\).

* Over \(R=\mathbb Z[1/30]\), the possible nonempty lists of widths at least three, ignoring order, are \(3,4,5,33,333\). This is the exact projection onto large widths: additional blocks can be deleted by choosing and absorbing one gain from each. If at least one sign block is required, only \(3\) and \(4\) remain, each with arbitrarily many sign blocks.
* Every finite quotient of \(\mathbb Z[1/30]\), and its full profinite completion, supports a bypass through arbitrarily many ternary blocks. In particular, even a compatible family of every congruence-level solution cannot detect the fourth-block obstruction.
* For \(R=\mathbb Z[\phi,1/2]\), \(\phi^2=\phi+1\), one ternary block exists. It cannot coexist with *any* other nonsingleton block, and no width greater than three works.

## Rational upper bounds and exact replay

Reduce first modulo 7. Each gain set injects in \(\mathbb F_7^\times\), and the bypass excludes one value from its product set, so a single block has size at most five. For two blocks \(A,B\), their images \(A,b/B\) are disjoint, so their sizes sum to at most six. Thus any two large blocks must both be ternary.

If a sign block is present, width five is excluded by that same disjointness test. Two ternary blocks plus a sign block are also impossible mod 7. In the cyclic group of order six, quotient by the sign subgroup. If a ternary set projects onto all three classes then every product with it does too. Otherwise each ternary image projects onto at least two classes, and two subsets of size at least two in a group of order three multiply onto the whole group. The sign block then fills every class, including the bypass.

For the sharp cutoff at three in the absence of a forced sign block, normalize each block by one member and divide the bypass by the product of those members. Every normalized set contains 1. Put \(E=\{x\in U:1-x\in U\}\), and \(e=1/b\) for the *normalized* bypass. The initial state is \(\{e\}\subset E\). A normalized ternary block is exactly \(\{1,a,c\}\) with \(a,c,a/c\in E\), distinct \(a,c\). From state \(S\), it produces \(S\cup aS\cup cS\), provided this new state is contained in \(E\). Every intermediate state is forced to lie in \(E\) because the remaining blocks can choose 1. Conversely each accepted trajectory is realized, taking \(b=1/e\). Therefore identical sets, and only the information in those sets, need to be retained.

The complete \(E\) has 99 elements by [Slilaty, Theorem 3.1](https://combinatorialpress.com/article/jcmcc/volume-124/the-p-smooth-and-p-golden-partial-fields.pdf#page=3). Closing his orbit representatives under \(x\mapsto1-x\) and \(x\mapsto1/x\) gives the following small exact certificate. The state counts are \(99,3100,2426,30,0\); the fourth block is impossible. Deduplication is of actual subsets of \(E\), not of their sizes, residues or real approximations.

~~~python
from fractions import Fraction as F
from itertools import combinations

seed = [F(3,128), F(2,27), F(5,32), F(9,25), F(3,8),
        F(2,5), F(4,9)] + list(map(F,[2,3,4,5,6,9,10,16,25,81]))
E, stack = set(), seed[:]
while stack:
    x = stack.pop()
    if x not in E:
        E.add(x)
        stack.extend([1-x, 1/x])

v = sorted(E)
index = {x: i for i, x in enumerate(v)}
masks = []
for a,c in combinations(v, 2):
    if a/c not in E:
        continue
    masks.append([
        ((1<<i) | (1<<index[a*x]) | (1<<index[c*x]))
        if a*x in E and c*x in E else 0
        for i,x in enumerate(v)
    ])
states = {1<<i for i in range(len(v))}
counts = [len(states)]
for _ in range(4):
    out = set()
    for state in states:
        I = [i for i in range(len(v)) if state >> i & 1]
        for row in masks:
            t = 0
            for i in I:
                if not row[i]:
                    break
                t |= row[i]
            else:
                out.add(t)
    states = out
    counts.append(len(states))
assert counts == [99, 3100, 2426, 30, 0]
~~~

## Witnesses

* Width five: \(A=\{1,2,3,4,5\}\), bypass 6; taking subsets gives widths three and four.
* Three width-three blocks: take \(A_i=\{-3,1,2\}\), bypass 3. The ten values of \(3-(-3)^a2^c\), \(a,c\ge0,\ a+c\le3\), are \(30,15,9,6,2,1,-1,-5,-6,-15\) in the order of increasing product. All are units. Any shorter chain is obtained by fixing omitted gains to 1.
* A width-four block with arbitrarily many sign blocks: take \(A=\{6,-6,-3,-4\}\), bypass 12. Subtracting the signed products tests just \(12\pm6,12\pm3,12\pm4\), all units. A subset of \(A\) offers width three.

## Profinite versus golden

At every prime \(p\notin\{2,3,5\}\), choose three distinct nonzero quadratic residues and a nonsquare bypass. Products stay square; distinct choices within a block stay distinct. Lift these same units to \(\mathbb Z_p\); all required differences are still units and the construction works for any length. The choices made once for each \(p\) give a solution in the profinite product and therefore in every finite quotient, compatibly. The obstruction over the rational localization is genuinely not a congruence obstruction.

In the golden ring use the ramified prime above 5, whose residue field is \(\mathbb F_5\). Its multiplicative group has order four; any two subsets of sizes adding to more than four multiply onto it. This forbids a triple with any second nonsingleton block, and the excluded bypass forbids width four even alone. Sharpness: \(A=\{1,-1,\phi\}\), \(b=\phi^{-1}\). The block differences are units by \(2\in U\), \(\phi-1=\phi^{-1}\), and \(\phi+1=\phi^2\); the bypass differences are \(-\phi^{-2},\phi,-1\). Thus the same integral golden geometry that keeps nontrivial rank-two arithmetic at the prime 5 can also make a gluing obstruction visible at a single prime, in contrast to the rational ternary-depth cutoff.

This is a computation for a specific unit-difference gluing problem, not a construction of absolute shtukas. The comparison suggests using both the reduced chart and the exact admissible product states when testing a proposed integral gluing law: more congruence levels need not substitute for the latter.
