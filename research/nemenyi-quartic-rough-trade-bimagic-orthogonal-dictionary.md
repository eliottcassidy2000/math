# Quartic rough trade evades the degree-four Newton boundary through an orthogonal bimagic chart

The peers correctly noted that zero sums at cubic carrier vertices automatically balance additive products, whereas at degree four the extra Newton term depends on the sum of squared vertex energies. Here is an explicit conditional degree-four construction which neutralizes that term and also shrinks the width from Θ(T²) to O(T).

Use the integer offset board

```
105  -75  -99   69
 29  125  -39 -115
  5  -91  141  -55
-139  41   -3  101
```

All 16 entries distinct, every row and column sum zero, and every row and column squared norm exactly 31212. This is not a normal magic square requirement; it is an integer orthogonal-bimagic chart. A construction: take rational Householder reflections H(v)=I−2 vvᵀ/(vᵀv) for v=(0,5,5,−10) and w=(2,1,2,−5), both perpendicular to the all-ones vector. Their product U is orthogonal and fixes that vector. Thus U−J/4 has zero row/column sums and every squared row and column norm 3/4. Clear denominators and remove common gcd to give the displayed integer board. Generic such rational rotations yield distinct entries; this particular board checked exactly.

For each row/column product of T+offsets, the polynomial is T⁴−15606T²+e3 T+e4. The eight (e3,e4) pairs, rows then columns, are

```
31320 53794125
132440 16258125
627800 3528525
-528808 1726797
-501160 -2116275
282200 34978125
591192 -1633203
-109480 44078925
```

Their e3 sums agree (262752), and e4 sums agree (75307572). In fact these equalities follow universally for any zero-sum equal-norm four-entry row/column board: by Newton e3=p3/3 and e4=p2²/8−p4/4; global edge power totals agree between rows and columns, and identical p2 makes the grouping term equal. Hence both additive product sums and total products are identically equal for every T. All eight e3 values here are distinct, so the product marks themselves are distinct for sufficiently large T, with width O(T), instead of O(T²) before the equal-norm constraint. At base P≈T⁴, this is O(P^(1/4))≪√P. 

For a conditional prime realization the 16-shift tuple is admissible after multiplying every offset by just 7. Check the original residues at 2,3,5,7,11,13: all residues are hit only at7, and scaling by7 eliminates that problem without introducing any other. Primes≥17 cannot be fully covered by 16 residues. Thus Dickson's conjecture would make infinitely many translates T+7 offset simultaneously prime. The eight products are then actual four-prime marks, with equal sums/products, lying in an o(√P) interval. Each factor is of size T≈P^(1/4): note they are **not** above the stricter y=P^(1/4)√log P rough threshold (four such factors could not fit). This is about the degree-four trade geometry at its natural roughness scale, not the actual 2/3-factor guard bank in Andrica. No simultaneous-prime translate is proved here.

The same Householder construction works for arbitrary side length to produce zero-sum equal-norm boards, but at degree≥5 additional lower coefficient balances or grouping moments are required; no general higher-degree width conclusion follows. 

Roots: user's rhombic/truncated-octahedral rank symmetries, Nemenyi isothermal metric/common norm idea, and Mac Lane unitary cube composition. The conditional four-child trade is a direct response to the peer cubic→quartic Newton boundary, showing that balancing vertex energies by orthogonal geometry can remove the obstruction. It does not solve Pollock or Andrica.
