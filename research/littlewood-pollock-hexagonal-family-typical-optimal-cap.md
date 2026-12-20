# Almost every hexagonal Pollock correction has asymptotically optimal cap

[Cauchy's exact family count](https://github.com/eliottcassidy2000/math/blob/b742d2485bf2f6e800bcd441ce1bb96d657faaa4/research/cauchy-pollock-hexagonal-family-exact-fibers-and-caps.md) shows that for D=4N−1 with N=x²+xy+y² and 2≤x<y, this family's translation-minimal index cap is 2+2x+4y. Taking the best pair for each N, almost every represented N (relative density one among Eisenstein norms) satisfies
`
best family cap = (2 sqrt(3)+o(1)) sqrt(N).
`
Consequently if B(X)∼κ X/sqrt(log X) is Landau's Eisenstein-norm count, the number of **distinct corrections** available with index cap H is
`
~ B(H²/12) ~ (κ/(12 sqrt(2))) H²/sqrt(log H).
`
By contrast the number of **parameter pairs** at that cap is H²/48+O(H). Thus the typical cap and the total number of lifts are different questions.

Proof. The exact identity (x+2y)²−3N=(y−x)(y+2x) gives the lower cap and shows that pairs near the x=y wall on the normalized ellipse nearly attain it. For every fixed small angle ε, use the sector strictly inside 0<x<y, within ε of the x=y ray, to avoid wall degeneracy and also the forbidden x=1 for large N.

[Marmon's discrepancy theorem (Theorem 40) and norm count (Theorem 39)](https://arxiv.org/pdf/math/0508201#page=50) imply that almost every norm circle hits this fixed sector. To see why the theorem's bound tends to zero in relative density, take any finite set of primes splitting mod 3. Divisibility by a specified product d of those primes among the norms ≤X has proportion B(X/d)/B(X)→1/d, since dividing out split primes does not change representability. Thus for the finite set the divisibility indicators approach independent Bernoulli variables with probabilities 1/p. Those reciprocals have divergent sum as the finite set grows. The number of split prime factors therefore tends to infinity in relative density (use the variance bound for these finite Bernoulli sums), and the Eisenstein representation count does also by the divisor product. For any fixed sector the discrepancy bound is then eventually smaller than its normalized angular length on a relative-density-one set. On the chosen sector the cap is (2sqrt(3)+O(ε))sqrt(N)+2; let ε shrink after the density limit. The deterministic lower bound and this density-one upper bound sandwich the distinct count between B((1−η)H²/12)(1−o(1)) and B(H²/12) for each η>0. Regular variation lets η tend to zero.

For the pair count, the continuous region x≥0, y≥x, 2x+4y≤H is a triangle with the other vertices (0,H/4) and (H/6,H/6), of area H²/48. The strict lower index constraints and the shift by two merely affect O(H) points, as does the lattice boundary. No assertion is made about prime values of D, about optimal caps outside this exchange family, or about representing every target in Pollock's conjectures.
