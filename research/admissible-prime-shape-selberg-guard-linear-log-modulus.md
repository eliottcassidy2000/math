# Reserving all skipped sites needs only a linear log CRT modulus

This extends [Gauss's fully admissible 5/4 opening-gate construction](https://github.com/eliottcassidy2000/math/blob/82557bb45f6c483fb0c631f821e0e75718240496/research/gilbreath-dyadic-opening-gate-fully-admissible-sharp-span.md). In fact the argument works for **any admissible finite shape** H⊂[0,L]∩Z. There is one congruence class C mod M such that all skipped sites in [0,L]∖H are composite at every sufficiently large start in that class, no prime dividing M hits a selected site, and
```
log M ≤ (2+o(1)) L.
```
The error is uniform over H. Assigning a separate large prime to every unselected site, without the collective sieve first, costs O(L log L) in log modulus. The new construction reduces this by a full logarithm. In particular on the fully admissible opening-gate shapes it gives log M≤(5/2+o(1))N², without stretching their span.

## First mark the small-prime wheel

Take z=floor(sqrt(L)/log L), and, for each p≤z, choose a starting residue C_p mod p making none of H divisible by p. This is possible exactly by shape admissibility. CRT and interval congruence counting are all that is used about these chosen residues.

After fixing the wheel, let S consist of x∈[0,L] for which C+x avoids every small prime. The same elementary Selberg inequality works for **any** such compatible CRT assignment (no randomness in the starting position is assumed). Put G(z)=Σ_(r≤z) μ²(r)/φ(r), and define y_r=μ(r)/(φ(r)G(z)); use zero for indices above z. Choose λ_d supported on d≤z by divisor inversion:
```
λ_d/d = Σ_(r≤z, d|r) μ(r/d) y_r.
```
Then λ₁=1 and all nonsquarefree d have zero weight. A surviving x contributes exactly 1 to (Σ_(d≤z, d|(C+x)) λ_d)². All other x contribute nonnegative values. On expanding and counting multiples in the interval, the main term is (L+1) times
```
Σ_(d,e) λ_d λ_e/[d,e] = Σ_r φ(r)y_r² = 1/G(z).
```
The identity follows from gcd(d,e)=Σ_(r|d,e)φ(r) and the inversion. The error is O((Σ|λ_d|)²). For squarefree d the defining sum gives |λ_d|≤d/φ(d) by multiplicativity and the definition of G. Also
```
Σ_(d≤z) d/φ(d) ≤ z Σ_(q≥1) μ²(q)/(qφ(q)) = O(z),
```
using d/φ(d)=Σ_(q|d)μ²(q)/φ(q); the last product converges. Hence the counting error is O(z²).

For completeness G(z)=log z+O(1), with the leading constant one. Convolve n↦1/n with the multiplicative sequence h having h(p)=1/[p(p−1)], h(p²)=−1/[p(p−1)] and h(p^j)=0 for j≥3. The convolution is μ²(n)/φ(n), as checked on prime powers. Also Σ h(n)=1 and Σ|h(n)|(1+log n)<∞ by the Euler product. Summing the harmonic partial sums gives the claimed asymptotic. Since log z=(1/2+o(1))log L, we have the uniform survivor bound |S|≤(2+o(1))L/log L.

## Guard only the remaining sites

To each x∈S∖H assign a distinct prime Q_x in (L,4L], and fix C≡−x mod Q_x. The prime number theorem supplies (3+o(1))L/log L primes there, so there are enough. None can hit an H-site at that phase because their difference from x is nonzero of magnitude ≤L<Q_x. All small primes already protect H. Combining the guards with the first wheel costs
```
log M ≤ Σ_(p≤z) log p + |S∖H| log(4L) ≤ (2+o(1))L.
```
The covered interior sites exceed their guard primes once t in the starting progression C+tM is sufficiently large. This proves their compositeness for every such start. The selected linear forms C+tM+h remain jointly admissible: a prime dividing M cannot obstruct any of them by construction; for any other prime use admissibility of H and invertibility of M mod p. **Only conditional on the prime-tuples conjecture** does the progression give an actual consecutive prime run. The small representative C<M is a phase bound, not an upper bound for the first prime start. Neither sharpness of the coefficient 2 nor the prime-2 wall is claimed.

## Archive transfers

[Guard cap 179](https://github.com/eliottcassidy2000/math/commit/69d06f177da75c3f83cd07f10ce3f0d3809aea2b) protects selected points while varying composite certificates; here the protected set stays untouched in both stages. [Selberg edge moments](https://github.com/eliottcassidy2000/math/commit/3ec394987b7792d34044c956b50bf80dda1f88d9) motivate computing the square-weight norm before buying extra reports. [Shared Pascal interval budgets](https://github.com/eliottcassidy2000/math/blob/e2061d782fb2bf84e592d5a74bf4d89dc6588a0d/research/gilbreath-eta-binomial-centred-depth-density.md) and the exact same-origin seam distinguish a single registered shift from unrelated per-site assignments. The new transfer is paying one coherent small-prime phase for many omissions, then reserving individual primes only for its survivors.
