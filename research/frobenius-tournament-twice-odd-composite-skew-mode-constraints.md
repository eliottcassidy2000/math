# Complementary odd-character modes on twice-odd sheet packets

Extend the [twice-prime rank calculation](./littlewood-frobenius-tournament-twice-odd-prime-skew-ranks.md). Put n=2m with m odd, and tie only antipodal pairs. On C₂×C_m the skew row splits under the two C₂ characters into two C_m rows g,h (ignoring a factor 2). For each unordered pair of nonzero opposite residues in C_m, exactly one of g,h gets that pair with sign ±1. Conversely these four independent choices per pair describe all labelled cyclic sheets with the marked successor.

**No nontrivial order d|m can be absent from both rows.** Indeed write the Laurent row as a polynomial with exponents 0,…,m−1. Reducing modulo 2 gives g+h=1+z+…+z^(m−1)−1. If both rows vanished on the primitive d-th roots in characteristic zero, their monic cyclotomic divisor Φ_d would divide both over Z and still divide their sum modulo 2. But because m is odd the m-th roots are simple in characteristic 2, and at every nonidentity m-th root the reduced sum has value 1. This is impossible. It follows that the rank is m−1 plus the sum of φ(d) over the orders active in **both** rows.

## A new semiprime constraint

For m=pq with distinct odd primes, if the primitive order pq is not shared then **at most one of orders p and q is shared**. The reason does not use a census. A row that is dead on primitive pq has no Fourier modes with both nontrivial coordinates on C_p×C_q, so its row is a sum u(i)+v(j). Because it is skew, set u(i)=g(i,0) and v(j)=g(0,j), both skew with integer values in {−1,0,1}. If both are nonzero, each takes +1 somewhere, giving a forbidden entry +2. Thus the primitive-dead row is pulled back from only one coordinate, and it cannot contribute the other prime order. In particular a twisted block cannot switch on both low-order packets while keeping a missing primitive part. This constraint is absent from a naive independent selection of all lower orders.

There is a tighter consequence for m=3p: if the primitive order is not shared, order 3 is not shared either. If the primitive-dead row is pulled back from C_p this is immediate. If it is the nonzero skew row pulled back from C_3, it consumes every entry on the two nonzero C_3 fibers, leaving its partner supported on the zero fiber. The partner's sum on that fiber vanishes by skew symmetry. The all-zero row is immediate. Thus the potentially shared orders below the primitive rung are only the listed odd prime p.

## Exact small checks

Integer polynomial remainder calculations give the following labelled-orientation counts (not isomorphism classes):
- 18 sheets (m=9): rank 8 has 40, rank 14 has 120, rank 16 has 96.
- 30 sheets (m=15): ranks 14,18,22,24,26,28 have counts 288,128,1184,1728,6464,6592.
- 42 sheets (m=21): ranks 20,26,32,34,38,40 have counts 2112,1920,22720,39168,412544,570112.

Replay: initialize two zero polynomials; for j=1,…,(m−1)/2 choose one of the two rows and add ±(z^j−z^(m−j)). For each complete choice and d|m, d>1, take monic polynomial remainders of both rows by Φ_d. Add φ(d) to rank for each nonzero remainder. Each count exhausts exactly 4^((m−1)/2) choices. The shared-order sets for m=15 and 21 are precisely ∅, {p}, {3p}, {3,3p}, {p,3p}, {3,p,3p} respectively.

This is extra information carried by the marked tournament, beyond the unavoidable ties in the [spectral packet dictionary](./absolute-shtuka-return-eigenorbit-packets-spectral-repair.md). It does not recover the transported lattice, eigenvalues, or Frobenius decorations.
