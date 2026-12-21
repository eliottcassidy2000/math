# Prescribing one sign profile can raise the excursion height from square-root to linear

The [two sharp free-sign constants](https://github.com/eliottcassidy2000/math/blob/ed22c19dd7be36601deb7ce2b3d4c677c16c3f1d/research/gilbreath-excursion-marked-height-two-residue-asymptotic-constants.md) allow each unforced prime to choose its sign. For fixed signs let U,V be the coprime odd products assigned to the smaller factor A=2m−C and larger factor B=2m+C, respectively. Here A and B refer to the factor order, not the order of U,V. The height conditions are 0<A<B<5A/3, A+B≡0 mod 4, A divisible by U but coprime to V, and B divisible by V but coprime to U. Multiply m by the forced primorial P to recover M.

If all signs are equal, exactly one bank is Q. As Q grows through odd squarefree products, the two profiles have different sharp leading constants:
```
Q assigned to B: min m = (2/5)Q + o(Q).
Q assigned to A: min m = (1/2)Q + o(Q).
```
In contrast the free-sign answer in the growing wheel is of order sqrt(Q), after dividing by P.

## Uniform estimate for a sufficiently uneven split

Put G(W)=8·2^ω(W)·W/φ(W), with the conventional values at W=1. Every interval of length G(W) contains an integer in any prescribed class modulo 4 coprime to W. Indeed Möbius inclusion–exclusion counts such integers as

    length · φ(W)/(4W) + error of absolute value at most 2^ω(W),

since W is odd and each divisor of W cuts the chosen class with period 4 times that divisor. Endpoints can be made strict with this margin.

If V is the larger bank and U G(V)<2V/5, set B=V. Choose A=Ua in (3V/5, 3V/5+U G(V)) with a coprime to V and a≡−V U^(−1) mod 4. Then A<V, and all the exact marked conditions hold. Conversely B≥V and A>3B/5 for every feasible pair. Thus

    2V/5 < min m < 2V/5 + U G(V)/4.

If U is the larger bank and V G(U)<2U/3, set A=U. Choose B=Vb in (U, U+V G(U)) with b coprime to U and b≡−U V^(−1) mod 4. Every feasible pair has B>A≥U. This gives

    U/2 < min m < U/2 + V G(U)/4.

For the all-equal profiles the smaller bank is one and G(Q)=o(Q): for an unbounded set of distinct odd prime factors φ(Q)/2^ω(Q)=∏_(p|Q)(p−1)/2 tends to infinity, since at most one factor is 1 and the factors increase; for a bounded number of factors and Q tending to infinity at least one factor tends to infinity. Thus the two bounds above prove the stated asymptotics. The same estimates hold for uneven splits with smaller bank times G(larger bank)=o(larger bank).

This difference depends on which factor owns the large prime bank. Reflection is allowed in free sign optimization but not after prescribing every mark. No assertion is made about simultaneous prime occurrence.
