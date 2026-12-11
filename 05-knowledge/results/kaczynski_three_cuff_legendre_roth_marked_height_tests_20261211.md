# Three-cuff arithmetic tests: the Legendre elliptic seam and the missing Roth height input

2026-12-11. Combines the [tournament pair of pants](pair_of_pants_four_vertex_tilings_20261127/README.md), [integral elliptic comparison packet](https://github.com/eliottcassidy2000/math/commit/7033093e827b919f419af5bcad42a2a8b88edeb7) and [same-frame height test](https://github.com/eliottcassidy2000/math/commit/f327ecb1f7d2d5fcb6b1679962f89228db1b2786). The target is a candidate integral comparison for arithmetic geometry, not an assertion that an absolute shtuka has been constructed. The benchmark is [Roth's 1955 rational approximation theorem](https://doi.org/10.1112/S0025579300000644); no effective version is proved here.

## One elliptic family with three exact local depths

Write t=A/C with A+B=C, A,B,C nonzero pairwise coprime integers. The three pants cusps 0,1,infinity are visible in the Legendre family
```
E_t: y²=x(x−1)(x−t),
j(t)=256(1−t+t²)^3/[t²(1−t)²].
```
The three nonnegative cusp depths at prime l are max(v_l(t),0), max(v_l(1−t),0), max(−v_l(t),0), at most one positive. Let w_l be their sum. Then for every odd l,
```
max(−v_l j(t),0)=2 w_l,
w_l = v_l(ABC).
```
If t or 1−t is small the numerator is a unit; if t is large its quadratic leading term dominates and the denominator has degree four versus degree six in the numerator. With all three depths zero, the Legendre discriminant 16t²(1−t)² is a unit and gives good reduction. The odd-place formula is an exact marked depth read, stronger than just seeing a cuspidal reduction. Summing the odd depths gives log |ABC| minus the explicit dyadic contribution. The unweighted cusp labels forget this multiplicity. At infinity one must retain an independent height, for example H=max(|A|,|B|,|C|), not replace it by a count of bad places. These formulas do not produce an analytic Habiro descent object.

## Fixed-point test on the same rank-two frame

An isolated projective fixed point of a nonidentity rational Möbius map satisfies only a quadratic equation: for matrix (a,b;c,d), it reads c t²+(d−a)t−b=0. Composing a finite number of pants comparison matrices still gives a Möbius map. Thus a rank-two rational fixed-point mechanism can see the quadratic case, but cannot force an isolated higher-degree algebraic direction in that same frame. In the quadratic case this has an arithmetic payoff: if f is the integral quadratic for t with other root t', the nonzero integer q²f(p/q) gives |p/q−t|≥c(t) q^(−2) for |p/q−t|≤1, by bounding |p/q−t'| above there. This gives an effective quadratic Roth bound. In higher degree a companion matrix fixes the algebraic eigenline but the same norm calculation only gives exponent degree(t), not two.

There is a useful constraint even without the fixed-point hypothesis: two distinct good approximants p/q,p'/q' to t at exponent 2+ε, q'≥q, have
```
1 ≤ |p q'−p' q| ≤ 2 q'/q^(1+ε).
```
The exact determinant gluing gives the usual gap, but gaps only force large jumps, not termination. Any new Roth argument must add a global comparison bounding the height or number of persistent jumps on the same arithmetic mark.

## Finite local marks cannot supply that global bound by themselves

Fix any finite set of primes and precisions, any prescribed residues for the lower coefficients of a monic degree-D integral polynomial at those precisions, D≥2, any nonempty open real interval I, and ε>0. There are degree-D real algebraic numbers in I obeying those coefficient marks with arbitrarily many distinct approximants of error <q^(−2−ε). No bounds on their global coefficient heights are imposed.

Proof: choose finitely many nested open subintervals inside I, each contained in the q^(−2−ε) neighborhood of a fresh rational p/q of successively larger reduced denominator. Such a rational and a smaller open interval always exist by density. It remains to put an algebraic root with the prescribed local marks in the final subinterval. Choose an auxiliary prime ell outside the marked list. Fix all coefficients of degrees 2 through D−1 in the required CRT residue classes and divisible by ell. Choose a positive linear coefficient N tending to infinity in its prescribed arithmetic progression and divisible by ell. Choose the constant coefficient M_N in its required progression, with exact ell-valuation one, nearest to −N t_0 for some t_0 in the final interval; its discrepancy is O(1) since this progression is fixed. The polynomial is monic and Eisenstein at ell, hence irreducible of degree D. Dividing it by N on a fixed compact interval gives uniform convergence, with derivative, to t−t_0. A real root in the required interval tends to t_0. It obeys every marked coefficient congruence and every chosen rational approximation. The irreducible polynomial is already primitive and monic, so these marks apply to the minimal polynomial itself.

The test does not contradict Roth: the algebraic target changes as the desired number of approximants grows. It rules out a uniform count from a fixed finite collection of coefficient marks and the degree alone. In particular a finite local model plus real topology needs a new same-frame height estimate before it can be used to recover effective Roth in degree at least three.
