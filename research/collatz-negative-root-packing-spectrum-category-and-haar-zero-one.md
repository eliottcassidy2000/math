# The same inverse cost has different packing, category, and Haar answers

2026-12-16. Work in the ternary units Z₃^× on the minus-rail magnitude inverse. An odd packet of cost a≥1 is N↦(2^aN+1)/3. Its inverse parametrization is g_a(z)=(3z−1)/2^a. Let c_h(N) be the least cost of an h-packet word valid at N, with unrestricted terminal state. For a real threshold s write E_inf(s)={liminf_h c_h/h≤s} and E_sup(s)={limsup_h c_h/h≤s}.

The [cylinder-pressure result](https://github.com/eliottcassidy2000/math/blob/6265ac9c6ecf9e7ccee4a9fc075e4774a6ee4974/research/collatz-negative-shadow-exact-dimension-pressure-and-periodic-integer-boundary.md) and the [fast histogram and limsup result](https://github.com/eliottcassidy2000/math/blob/ee05351fc7424d893fde8c9c7e8e276932d506af/research/ramanujan-collatz-negative-roots-exact-dimension-limit-fast-histogram.md) identify their common Hausdorff dimension F(s) as distinct-cylinder growth, continuous for s>1 and right-continuous at 1 with F(1)=0. The packing dimensions are **not** the same.

## Infinitely often versus eventually: an exact packing split

For every s≥1,
     
    dim_P E_inf(s)=1,            dim_P E_sup(s)=F(s).
     
In particular at the height-neutral s=log₂3 these sets share the same Hausdorff dimension <1, but only the infinitely-often set has full packing dimension. At s=1 the infinitely-often set already has Hausdorff dimension zero and packing dimension one.

Every unit cylinder of depth d is g_w(Z₃) for a finite admissible word w. This follows from the usual at-most-four-cost unit steps, or by choosing a parity-compatible delay and adding two if it would otherwise kill the next ternary unit. Thus, given any open cylinder, ε>0 and H, append sufficiently many delay-one packets to one witness word for it. The resulting finer cylinder has c_h/h≤1+ε for some h≥H. The union over those h is open and dense; intersecting over H and ε↓0 proves that E_inf(1) is residual. A nonempty cylinder has upper box dimension one. Any set with upper box dimension <1 has closure with empty interior, hence is nowhere dense. Using the [countable-cover characterization of packing dimension](https://ems.press/content/serial-article-files/37326#page=20), equivalently the modified upper box dimension on this compact ultrametric tree, a residual set cannot have packing dimension below one by Baire's theorem. This proves the first claim.

For the other direction fix ε>0. Cover E_sup(s) by the countably many sets on which c_h/h≤s+ε for **all** h≥H, one set for each H. Their box-cover numbers at radius 3^(−h) are bounded by the pressure cylinder count at s+ε. Thus their upper box dimensions are at most F(s+ε). Let ε↓0, and use the known Hausdorff lower bound. At s>1 the same split holds with strict inequalities as well, by approximating from below and using the residual core E_inf(1).

## A different meaning of typical root

Let a_* be the root in (1,2) of
     
    a_* H₂(1/a_*) = log₂3,
     
where H₂ is binary entropy. It is about 1.641794. For each 1<s<a_* the number of candidate delay words of total cost at most sh with h positive parts is binom(floor(sh),h). Each word covers just one ternary cylinder, so the measure of this finite-depth event decays geometrically. Borel–Cantelli yields liminf c_h/h≥a_* for Haar-almost every unit. For category, the complementary large-depth event is open and occurs at arbitrarily large depth in every cylinder, because the good-event measures tend to zero. Intersecting the resulting open dense sets shows:
     
    on a residual set:  liminf c_h/h=1 while limsup c_h/h≥a_*;
    Haar almost surely: liminf c_h/h≥a_*.
     
Thus in particular the Baire-typical cost ratio has no limit, while the Haar argument alone does not decide existence of an almost-sure limit. Neither is a statement about the one named integer root 2.

## A zero-one law for both asymptotic sublevels

Each E_inf(s) and E_sup(s) has normalized Haar measure either zero or one. Indeed, for any prefix word w of length d and cost C, c_(d+h)(g_w(z))≤C+c_h(z). Consequently g_w maps either asymptotic sublevel set into itself. Inside any unit cylinder B=g_w(Z₃), the copy g_w(E) has relative Haar measure (2/3)µ(E), where µ is normalized Haar measure on the units. If µ(E)>0, no cylinder can have relative density of the complement greater than 1−(2/3)µ(E). This rules out Haar density points of the complement, by convergence of the conditional averages on the nested residue partitions, so it has measure zero. Each of the two asymptotic costs is therefore almost surely constant, by intersecting the zero-one conclusions at rational thresholds. This does not identify those constants or show they are equal.

## Kept separate

The [bounded lookahead controller](https://github.com/eliottcassidy2000/math/blob/8928774afdb8d83ffb75d343017621b3811dfb88/research/collatz-negative-tree-variable-length-thirteen-sixths-policy.md) asks for a policy that works on every incoming unit, not any of these notions of typical root. The [early positive-reference obstruction](https://github.com/eliottcassidy2000/math/blob/15222cdf0a0d74f9ca697be4fd517768fb5c9539/research/collatz-early-join-exact-coverage-and-positive-reference-obstruction.md) instead keeps a named integer and specified landing. Finally, the [finite-prime valuation-priority construction](https://github.com/eliottcassidy2000/math/blob/be774ae2274345a4d7fbf07f0d86440c11654a78/research/gilbreath-consecutive-prime-patches-independent-primewise-priority-metrics.md) proves recurring finite patterns on actual consecutive primes. Neither prevalence of cheap ternary cylinders nor the ability to extend any finite prefix by a cheap block establishes a uniform law on the leading prime-2 wall. 
