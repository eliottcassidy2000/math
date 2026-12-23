# Regular polygon harmonic palettes: exact balanced arc theorem

Source [000096](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000096-shamir-prime-field-leakage-resilient/README.md) motivates angular averaging. We study only ordinary polygon partition geometry, without constructing or analyzing any secret-sharing protocol.

Let Z be uniform on the vertices of a regular N-gon, represented as unit complex numbers, and partition the vertices into m nonempty cells (m≤N). Define the energy E=E|E[Z | cell]|², the explained first-harmonic variance. Let N=m a+b, 0≤b<m. The sharp maximum over all partitions is
   E_max = [ (m−b) sin²(πa/N)/a + b sin²(π(a+1)/N)/(a+1) ] / [N sin²(π/N)].
The maximizer partitions the circle into consecutive arcs of balanced sizes a,a+1.

Proof. For a k-vertex cell, take the direction of its complex sum. Its projection onto that direction cannot exceed the sum of the k greatest cosine projections, which are attained by a consecutive arc of k vertices (ties can be chosen contiguous). The sum of that arc has modulus sin(πk/N)/sin(π/N). Thus at fixed cell sizes the upper bound is attained simultaneously by putting disjoint arcs one after another.
The nontrivial size optimization is independent of N. Let f(x)=sin²(πx)/x for x>0, with f(0)=0. It has representation f(x)=½∫_0^(2π) sin(tx) dt. For 0≤x≤y, x+y≤1,
    f'(x)−f'(y)=∫_0^(2π) t sin(t(x+y)/2) sin(t(y−x)/2) dt ≥0,
strictly if x<y and x+y>0. Indeed both sine arguments remain in [0,π]. Hence transferring one vertex from any larger cell to a smaller whose size differs by at least two strictly increases Σ f(k_i/N) (integrate along the transfer, preserving the sum of those two). Repeated balancing yields the stated unique optimal size multiset. This works even though f is not globally concave, because the simplex constraint enforces pairwise sums ≤1. That distinction is essential in transporting convexity to a fixed-mass gluing problem.

For fixed m and N→∞, E_max→(m sin(π/m)/π)^2. At m=2 this is 4/π². For any harmonic exponent coprime to N, relabel vertices by multiplication and the same theorem holds. For a continuous circle, replace each finite cell by a measurable set, rearrange projections using arcs, and use the same pairwise averaging; uniform arcs attain the limiting formula exactly. This can be proven by compactness of the vector of masses or direct balancing.

For independent circle phases Z_i with separate palette observations, the conditional expectation of Π Z_i factors into the product of conditional means; its explained squared norm is the product of the individual energies. The theorem therefore gives a sharp angular compression law for the first harmonic under independent geometry, without saying anything about correlations in a general dependent model.

## Archive connections
- [calibrated-circle-short-arc-ceiling-gcd-attainment.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/calibrated-circle-short-arc-ceiling-gcd-attainment.md)
- [colored-partition-palette-budget-fixed-and-logarithmic-queries.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/colored-partition-palette-budget-fixed-and-logarithmic-queries.md)
- [collatz-three-square-local-sieve-then-marked-pell-phase.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-three-square-local-sieve-then-marked-pell-phase.md)
Calibrated circle short-arc ceilings exhibit divisibility obstructions to attainment; this polygon harmonic objective instead has an exact integer balancing formula for every size. Colored partition palette budgets distinguish peak and mean information weights; here one objective is exactly the mean squared centroid of a cell. The marked Pell phase card emphasizes that three square tests need one common phase; in the final factorization independence is explicitly required. Peer connection: the seven-phase Fano clock points toward correlated angle palettes; the present exact independent optimum is a baseline against which such correlations can be measured.
