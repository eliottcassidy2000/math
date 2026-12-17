# A power-saving wedge for the twin-prime inverse discrepancy

Start with the [marked inverse discrepancy](https://github.com/eliottcassidy2000/math/blob/9b312234c174c5d019006b6e1a194261554a1cba/research/hardy-littlewood-deficit-modular-inverse-discrepancy.md). Its zero mode is already removed. On a dyadic box a~A, b~B, put P=AB, L=max(A,B). Keep D<ab<=Z with D=floor(X/log^B0 X), and a,b within the original O(X) size ranges. The box contributes zero if P<D/4. All constants below can depend on the fixed B0.

**Unconditional.** For any fixed margin eta>0, this box's inverse discrepancy is O_eta(X^(1-c_eta)), uniformly in Z and X<=t<=2X, if either
```
sqrt(P) L^(15/16) <= X^(1-eta),  or
P^(17/20) L^(1/4) <= X^(1-eta).
```
Here c_eta can for example be chosen as min(eta/16,1/400). Thus a bounded-aspect box is removable through P<=X^(32/31-eps), whereas near P~X the second condition removes L<=X^(3/5-eps). The two bounds meet at L=P^(28/55). The earlier trilinear theorem alone gives P<=X^(40/39-eps) for bounded aspect.

## Proof

For y=X or y=t the phase is theta=y/(2ab)-1/2+inverse(a mod b)/b. CRT gives this exact phase: the representative n is odd and satisfies a|n, b|n+2, and n/(2ab)=1/2-inverse(a mod b)/b modulo 1. At b=1 use zero inverse term. Apply the Vaaler degree H sawtooth approximation at each endpoint, with positive Fejer error majorant, and take
```
kappa = min(eta/8,1/200),    H=ceil(X^kappa (1+P/X)).
```
The majorant covers the floor convention even at integers. Its constant term costs O(P/H)=O(X^(1-kappa)). Its oscillating terms use unsigned coefficient sequences, rather than the signed Mobius sequences used for the sawtooth. The constant term of the sawtooth cancels between endpoints.

For a frequency block |h|~J the coefficient vector has norm O(J^(-1/2)) since its individual coefficients are O(1/|h|). Absorb e(-h/2) into this vector. Use three-variable partial summation to discard e(hy/(2ab)) at cost O((1+JX/P)^3)=O(X^(3kappa) log^O(1) X), uniformly over prefix rectangles. Indeed each scaled partial derivative up to one in each coordinate is bounded by the stated power, so the corner, edge, face and volume terms cost the same upper bound. Positive and negative frequencies use conjugation. The two divisor coefficient sequences, signed or unsigned, have norm product O(sqrt(P)).

A hard cutoff ab<=Z is not a rectangle. Separate it by truncated Perron at Z0=floor(Z)+1/2, with real part 1/log X and height X^10. Restrict to actual nonempty, nonfull product prefixes, so Z0 and ab are O(X²) and their logarithmic separation is >>X^(-2). The pointwise O(X^(-8)) error is negligible summed over the whole box and frequency bank, and the integral costs O(log X). The imaginary powers only modulate the two divisor sequences, and their real powers change norms by bounded factors. Subtract the prefix at D. This separation works also inside each rectangular prefix used by partial summation.

By [Dong–Robles–Zeindler, corrected v3, Theorem 1.1](https://arxiv.org/html/2601.00292v3#Thmtheorem1), the remaining block costs O(sqrt(P) L^(15/16+eps) J^(-1/8)). Its range holds: the first wedge condition yields P^(31/32)<=X and then P/X<=P^(1/32)<=L^(1/16); also L>=sqrt(P)>>X^(.49) for nonempty boxes. Thus H<=L^(1/10) for large X with this choice of kappa. Summing dyadic frequency blocks is harmless; all estimates have fixed power slack even after the partial summation loss.

Alternatively the [Bettin–Chandee trilinear bound](https://arxiv.org/abs/1502.00769) gives, up to X^eps and a bounded factor since J/P is small,
```
sqrt(P) [P^(7/20) L^(1/4) J^(-3/20) + P^(3/8) L^(1/8)].
```
The second term inside brackets never exceeds the first term at J=1, because P<=L². The same power slack finishes. In either proof take eps small compared to eta and absorb fixed logarithms, giving c_eta as stated.

## Consequence for the actual target

There are O(log² X) dyadic boxes. Uniformity in the product prefix and t permits the original two partial summations and restores the log²(uv) weight: all removable boxes still give o(X) in the exact signed determinant target. For bounded aspect, the remaining divisor boxes therefore satisfy P>X^(32/31-eps), or equivalently have complementary product uv<<X^(30/31+eps). So the balanced problem is now a genuinely shorter quotient bank; the asymmetric problem has a separate boundary. This is an unconditional pruning of the signed bank, not a bound on that remaining bank and not a proof of the Hardy–Littlewood triangle deficit.
