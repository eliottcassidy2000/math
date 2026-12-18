# Pollock versus Moore: two-step modular coverage, but infinitely many integral diamonds

**Status.** Exact modular and integral results; not a proof of the tetrahedral or octahedral Pollock conjecture. The icosahedral and dodecahedral cases have a separate [published proof](https://doi.org/10.1093/imrn/rnaf180). For context on generalized octahedra (negative indices permitted), see [Brady et al.](https://vadim.sdsu.edu/maa-octahedral-v3.pdf).

## 1. All modulus tests already pass with two pieces

Use centered tetrahedral indices: T(x)=(x³−x)/6 (x≥1), O(x)=(2x³+x)/3 (x≥0). For either F=T or F=O and any m≥1, **every residue mod m is F(x)+F(y) for centered indices 2≤x,y≤2+m gcd(m,6)**.

For p≥5, multiplying by the leading coefficient inverse reduces the value-set calculation to g(x)=x³+bx, b≠0. Write ε=(-3|p), and let d be the number of roots of 3x²+b=0. The equal-value, distinct-input pairs are the points of x²+xy+y²=−b off the diagonal. The full conic has p−ε points: use ((2x+y)²+3y²)/4=−b and the norm count in the split or nonsplit quadratic algebra. Remove the d diagonal points. Each critical value has two distinct preimages, one simple: if the double root is u, the simple root is −2u; the two critical values, if present, are distinct. All other occupied fibers have size 1 or 3. Counting ordered off-diagonal pairs gives p−ε−d=2d+6n₃, hence the image A has size p−d−2n₃=(2p+ε)/3. In particular the two translates A and t−A intersect in at least (p+2ε)/3 values. Choose simple preimages and lift by Hensel to any p-power. In fact at p^a there are at least ((p+2ε)/3)p^(a−1) ordered pair solutions, by lifting each mod-p pair with either first input freely prescribed above its residue.

At 2 and 3, T(pz) is a p-integral polynomial congruent to a nonzero multiple of z mod p and with unit derivative. O(x) at 2 is x mod 2 with unit derivative; O(3z)=18z³+z has the same property at 3. The assertion also holds for O(2z)=2(8z³+z)/3 only after dividing by 2, so for the octahedral CRT argument use the rail factor 3 only, not 6. Write x=dz, y=dw, taking d=gcd(m,6) for T and d=gcd(m,3) for O. Choose z,w by CRT modulo m, then choose positive representatives, using m+1 instead of 1 if d=1. F(dz) is p-integral on each selected local chart, so these changes preserve the marks.

At the actual integer 17, tetrahedra need five pieces: without 10 four pieces sum to at most 16, and 7 is not a sum of three elements of {0,1,4}. Octahedra need seven: the only positive pieces available are 1 and 6, so optimal uses two 6s and five 1s. The local word radius is two in both cases, but the positive integral radii at 17 differ.

## 2. Even unordered two-step paths can collide infinitely often

The diameter-two Moore test needs distance-two pairs to have one intermediate vertex. The arithmetic analogue cannot enforce such uniqueness even after identifying the two orders of the same pair. For positive centered x,y and s=x+y, d=x−y,
    
    24(T(x)+T(y)) = s(s²+3d²−4).

For each positive odd j write X+Y√42=(13+2√42)^j, u=X/13, v=Y. The recurrence X_{j+2}=26X_{j+1}−X_j shows 13|X for odd j, and norm 1 gives 169u²−42v²=1. Then
     
    T(8u)+T(7u) = T(7u+v)+T(7u−v).

Indeed the two (s,d) rows are (15u,u) and (14u,2v), and their difference in the s-formula is 4(169u²−42v²−1). Both pairs are positive centered indices (7u−v>4u), and they are different by their sums. The first two collisions in this family are 140 and 43,437,021,740. The seed is T(8)+T(7)=T(9)+T(5)=140. Moreover both marked pairs can be kept in their seed residue classes modulo any m: take j≡1 modulo twice the order of 13+2√42 in (Z/(13m))[√42]×. The norm-one matrix is invertible, so the order exists and preserves both u and v modulo m. The duplication is an integral carry, not a short path reordering or modular wraparound.

## 3. What to retain from the Moore and archive comparisons

The [Petersen collar note](https://github.com/eliottcassidy2000/math/blob/05d03d909b4dfc75c271d3d8a716c8f0c8274494/research/petersen-collar-gram-matrix-tiling-parity-vs-stretch.md) separates parity from the cost of a named lift. Here the analogous distinction is congruence reachability versus a positive lift with summands inside the target's height bound. Neither the degree-two pentagon nor the degree-three Petersen uniqueness axiom transfers to this arithmetic move graph.

In the [archived defect-pair descent](https://github.com/eliottcassidy2000/math/blob/05d03d909b4dfc75c271d3d8a716c8f0c8274494/07-reflections/pollock-tetrahedral-defect-pair-descent.md), a blocked pair of anchors has both r and r+binom(k+1,2) outside 4T. Since every residue is already in 2T modulo every modulus, testing whether either remainder has *no modular representation* cannot detect a pair, even with a finite CRT bank. This does not rule out estimates that track bounded lifts or exploit the joint distribution of actual defects.

The exact bounded-lift readout is smaller than the full pair graph. For n>0, test divisors s≥4 of 24n. Accept if (24n/s−s²+4)/3 is a nonnegative square d² with d≡s mod 2 and |d|≤s−4. This is necessary and sufficient for two positive tetrahedra. Thus one can replay the four-piece defect test by intersecting two exact pair banks with zero added (the zero and singleton cases are explicit), rather than projecting to a finite wheel. The missing result is a uniform estimate excluding simultaneous *empty* height-bounded intersections along the triangular spacing, not a congruence obstruction or an injective two-step expansion.

## Checks

Exhaustively replayed two-piece modular coverage for both polynomials for every modulus 2 through 300 (598 tests); checked the image-size formula at every prime between 5 and 300 (120 tests); and replayed the first 14 odd Pell powers with integers. These checks support the exact formulas above; they are not an infinite search for Pollock counterexamples.
