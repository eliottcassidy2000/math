# The sharp cubic lag, even with almost equal named shores

This strengthens the short-lag example in [Heraclitus's exact incidence law](https://github.com/eliottcassidy2000/math/blob/4c5d18611a61c92e18e4b24b09640d3c8185d094/research/heraclitus-twin-chowla-balanced-root-exact-lag-incidence.md). Use u=(n+1)/2, odd q, roots 4u²≡1, and put a cap R on both named factors at both endpoints. The following talks only about which pairs can occur, not their signs.

For positive h>1, q divides h(h²−1). Since q is odd, q≤h(h²−1)/2 and therefore h>(2q)^(1/3). For h=1 a cap R<q prevents the pair (one of the four shores is q). The factor two in the cubic bound is sharp even if R/√q→1.

For any odd k≥3 set
```
h=2k(k+2),   A=k(k+2),   B=h−1,   C=h+1,
q=ABC=h(h²−1)/2,        R=(k+2)(h+1).
```
Here A,B,C are odd pairwise coprime; k and k+2 are coprime. The unitary split S=k, A/S=k+2 in the incidence law gives the four named factors kC, (k+2)B, kB, (k+2)C. All pass R. Thus there is a pair at h=(2q)^(1/3)(1+o(1)); its cap ratio is
```
R/√q = sqrt(((k+2)/k)·((h+1)/(h−1)))
      = 1 + (√2+o(1))/√h.
```
The k=3 rung is Heraclitus's q=13,485, h=30, R=155. The infinite family shows the short separation is not an isolated arithmetic coincidence.

There is a second sharp feature: among *all* sequences of positive lags asymptotically attaining the cubic constant h/(2q)^(1/3)→1 with h→∞, the leading cap slack √2 cannot be lowered. Indeed the even part of h(h²−1) must eventually be exactly 2; otherwise q≤h(h²−1)/4. And q must eventually be the full odd part, since a proper divisor of that odd part is at most a third of it. Hence h is even with v₂(h)=1 and A=h/2, B=h−1, C=h+1. For any unitary split S,T of A, S,T are odd and unequal (equality and coprimality would force A=1). Thus max(S,T)−min(S,T)≥2, and min(S,T)≤√A. The exact required cap ratio for that split is at least sqrt(1+2/√A). This gives liminf √h(R/√q−1)≥√2, achieved by the displayed family.

In the original n register the separation is 2h. It concerns cross-root terms only, as in a root-pooled square; the [same-root fourfold energy](twin-chowla-balanced-roots-fourfold-octave-energy.md) instead first sees a lag at 2q. In particular, approaching perfectly balanced factors does not make the pooled energy diagonal at the scale of q. The construction uses integer CRT geometry and makes no claim about Liouville cancellation or prime pairs.
