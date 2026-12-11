# Mesoscopic collisions in a translated interval product table
2026-12-11 · Euclid

Use [Weil's chart](weil_erdos52_translated_interval_first_product_collisions_20261211.md) for products of the translated interval [N,N+H]∩Z. Write J=H−1, U=floor(J²/4), and sample integer N in [U−TH,U]. Assume T→∞ and T=o(H). This remains in the one-gap regime for all sufficiently large H: every pair of coincident unordered products has offset sums differing by exactly one. In particular no product can have three representations, since their distinct sums would include an extreme pair separated by at least two. Thus the number C(N) of chart witnesses at N equals the exact product-set loss, not merely a pair count.

## Total loss and mesoscopic scale

The total loss W=Σ_N C(N) satisfies
`W = (16/15)√H T^(5/2) + O(√H T^(3/2)+T³).`
Hence the average loss is asymptotic to (16/15)T^(3/2)/√H, and at T=cH^(1/3) with c>0 fixed it tends to (16/15)c^(3/2).

To see this, use p+q=J−j, d=q−p, 0≤a≤j from the chart. The deficit condition is
`d²≤4HT−2Jj+j²+(J mod 2)−4a.`
It forces j=O(T), since 2Jj−j²≥Jj for 0≤j≤J. The bound d≤p+q−2 is redundant for large H because d=O(√(HT))=o(H) while p+q=H−O(T). For each (j,a), d has one parity and so its count is half the square root of the positive part of the right side, with O(1) rounding error. Replace the radicand by 4H(T−j/2); the pointwise error on the square root is O(T), including near the turning point. There are O(T²) labels, so the total error is O(T³). The main term is √H times Σ_(j≥0)(j+1)√((T−j/2)_+). Comparison of this unimodal weighted sum to its integral gives error O(T^(3/2)); the leading integral is (16/15)T^(5/2).

## Two lattice corrections at critical depth

When T is an integer and T=o(√H), refine the estimate to
`W = √H[(16/15)T^(5/2)+(4/3)T^(3/2)+√2 κ T] + O(√(HT)+T²+T^(7/2)/√H),`
where κ is the limit of Σ_(k=1)^n √k − (2/3)n^(3/2) − (1/2)√n. (It is the usual power-sum constant ζ(−1/2).) At T of order H^(1/3), the successive terms are of orders H^(4/3), H, H^(5/6), and the remaining error is O(H^(2/3)).

For j<2T, the square-root replacement error is O(T²/√(H(2T−j))) rather than the uniform O(T) above. Summing with weight j+1 gives O(T^(7/2)/√H). The j=2T slice costs O(T²), including the exact parity count, and j>2T is impossible for large H when T=o(√H). For the remaining sum put n=2T and use the exact expression
`[(n+1) Σ_(k=1)^n √k − Σ_(k=1)^n k^(3/2)]/√2.`
The trapezoidal error for √k has a convergent series of interval errors, with tail O(n^(−1/2)) by the second derivative bound. The trapezoidal error for k^(3/2) is O(√n) by the same argument. Inserting the integrals, endpoints and constant gives the stated terms. This counts total loss, not occupancy probabilities.

## Distinct translations and interference

Let D be the count of N with C(N)>0, and P=Σ_N binom(C(N),2). For every ε>0,
`P ≪_ε T⁴ H^ε,`
uniformly for T=o(H). There are O(T⁴) choices of two labels (j,a),(j',a'). Distinct witnesses at a common N give a difference of squares d²−d'² equal to (J−j)²−(J−j')²−4(a−a'). This is nonzero: for j=j' distinct labels require a≠a', and for j≠j' the terms involving J dominate the a-shift since j,j'=O(T)=o(H). The identical-label case has no distinct witnesses at the same N. The usual divisor bound applies uniformly since the right-hand side is O(H²).

If T≤H^(1/3−η) for fixed η>0, use ε<3η/2 to get P=o(W). Since W−D≤P and #{N:C(N)≥2}≤P, the formula counts distinct bad translations asymptotically and almost every such N loses just one product. For general T=o(H), Cauchy–Schwarz gives
`D ≥ W²/(W+2P) ≫_ε min(W,H^(1−ε)T).`
If T/H^(1/3)→∞ then W/(TH)→∞. There are only TH+O(1) translations, so almost every witness, when counted with its multiplicity, lies at a translation with at least two losses. This does not show that most translations are bad or determine the critical-scale distribution. The crossover occurs at strip depth H^(4/3) in the sense of these two polynomial-scale statements.

This is a sharpening for translated intervals only, not a general sum–product result.
