# Uniform survival of the four primitive gates on the cubic lag

[Hardy's squarefree sharp-lag note](https://github.com/eliottcassidy2000/math/blob/90bfff2c428b1316ce375cf0c68c81504cebf100/research/hardy-twin-chowla-squarefree-sharp-lag-with-primitive-gates.md) shows positivity on every sufficiently late octave for each fixed member of the [sharp cubic family](twin-chowla-balanced-root-sharp-cubic-short-lag.md). Here the late-octave threshold can be taken **uniformly** of order q^(3/2). This strengthens incidence only.

Let q=h(h²−1)/2 be squarefree with h=2k(k+2), odd k≥3. For either of the two exhibited allocations, use the full odd paired progression n=n₀+2qt, with n,n+2h both in (X,2X]. Let T be its number of starts. If X≥Cq^(3/2) with a large absolute C, then T is comparable to X/q. The four primitive arguments are affine integral functions L_j(t), each positive and O(X/√q), uniformly in k: the four named divisors are k(h±1) and (k+2)(h±1), each comparable to √q with absolute constants.

At each odd p the four gates forbid at most four classes mod p². For p outside q each slope is a unit. At p|q a slope is either a unit (the named divisor contains p, since q is squarefree), or the affine form is already a unit mod p (p belongs to the other shore). There is no restriction at p=2 because all four forms are odd. Let ρ_q be the product of the allowed local fractions; uniformly
```
ρ_q ≥ ρ_* = ∏_(p odd)(1−4/p²) > 0.
```
At primes p≤M the exact CRT count is ρ_(q,≤M) T+O(P_M), with P_M=∏_(3≤p≤M) p² independent of q. At p>M a square factor implies p≪√X/q^(1/4). Summing the possible bad residue classes over p gives
```
O(T/M + √X/q^(1/4)).
```
The omitted tail of the density product changes the main term by O(T/M) as well. Thus the four-gate count is
```
ρ_q T + O(T/M + P_M + √X/q^(1/4)).
```
Choose a large absolute M first. Then choose C large enough: the ratio of the square-root error to T is O(q^(3/4)/√X). This gives a fixed positive proportion of survivors, including the growing range q≤c X^(2/3) for a sufficiently small absolute c. More generally the same calculation gives a uniform asymptotic with error o(T) whenever X/q^(3/2)→∞, letting M grow slowly. The bound does not reach the moduli q≈X^(37/38) of the conditional Chowla frontier.

The hypothesis that an odd q is squarefree matters: it makes each local gate either a true one-class p² exclusion or vacuous. The proof says nothing about the product of the four nonzero Möbius *signs*.
