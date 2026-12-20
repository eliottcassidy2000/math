# Fermat rung blocks when the first test prime is not stable

This removes the valuation-one hypothesis in the [stable-prime rung count](https://github.com/eliottcassidy2000/math/blob/9c7a80478478f0886f9647b9b7fa60e5c746b913/research/heraclitus-fermat-power-two-order-odd-prime-rung-discrepancy.md), in the same local square model. Take e=ord_p(2)=2^a≥8, h=v_p(2^e−1), and set A_j=(2^(e·2^j)−1)/p^h. Analyze whether y²−(1+2^(e·2^j)) is a square in Z_p. The higher-valuation case is conditional on a prime with that property; no such prime is asserted to exist.

If v_p(y²−2)<h, all rungs give the single answer determined by y²−2. Otherwise let t=(y²−2)/p^h. Define e marks M_c=A_c mod p^h for c=0,…,e−1. They are already distinct mod p. For each nonmatching phase c (t≠M_c mod p^h), assign s_c=1 if h+v_p(t−M_c) is even and the first unit of t−M_c is square; otherwise put s_c=0. The answer stays fixed throughout that phase. At most one phase matches. Let u be the sum of the nonmatching 1s, and ε∈{0,1} the number of matching phases.

**Exact full-block law.** In any consecutive ep^k rungs the pass count is
```
u p^k + ε (B_k+b),    b∈{0,1},
B_k=(p−1)/2 · Σ_(0≤i<k, i even) p^(k−1−i).
```
Thus the limiting frequency is u/e+ε p/[2e(p+1)], with absolute discrepancy strictly less than one on each such block. General intervals have the earlier logarithmic discrepancy by base-p decomposition. In particular higher valuation does not simply replace p by p^h in the old frequency. It inserts h−1 **fixed normalized digits**, and the first varying square test always has physical valuation 2h, which is even even when h is odd.

**Proof.** The binomial valuation identity gives v_p(A_j−A_l)=v_p(2^j−2^l), and 2 has exact order ep^k modulo p^(h+k): there is no growth during the first h levels. In a fixed phase c, all A_j reduce to M_c mod p^h, and across a block ep^k they fill every extension of this mark mod p^(h+k) once. This is because the power exponents 2^j are distinct mod p^(h+k) and the normalized valuation identity preserves their first differing digit. Differences outside the marked ball retain their value at the first nonmatching digit. Inside it, remove p^(2h): the residual difference covers all residues modulo p^k once. The first differing digit i contributes if i is even and its leading unit is square, supplying (p−1)p^(k−1−i)/2. The last undetermined word contributes one bit (zero itself counts as square). Summing the geometric series gives B_k=floor(p^k·p/[2(p+1)]), so the claimed discrepancy follows.

**Checks and scope.** Tested 810 blocks modulo sufficiently high powers of 17. In addition to the true base 2, the control clocks b=155 and b=1022 have v₁₇(b^8−1)=2 and 3; for them use b^(8·b^j) throughout so the outer and inner clocks have the same valuation jump. They are controls, not Fermat factors. This makes the rare high-valuation local screen exact, but says neither that any Fermat rung has a second divisor orientation nor that all n≥5 are composite.
