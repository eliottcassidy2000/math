# Exact Galois-orbit sample budget for a marked hold derivative

This sharpens the finite frequency bounds in [the first derivative inverse](https://github.com/eliottcassidy2000/math/commit/4d8e83a903d71d94a629e0b9f0bf173b12062ea7), [Euler's paired sample bound](https://github.com/eliottcassidy2000/abstract-structures/commit/753114e18966cd77f170d7a7c1042986d5552e9d), and [Kaczynski's conductor inversion](https://github.com/eliottcassidy2000/math/commit/c4747ae348f8eb0f7844d7b385463d736d674178). Different observation models give different budgets.

Fix a known odd D divisible by every occupied reduced conductor, and regard an exact normalized log-derivative value L(s) as an algebraic element of Q(zeta_D)^+ in its fixed embedding. A query is one such value at an integer normalized frequency. There is no bound on visible mass. Then the exact worst-case query count to recover the entire reduced signature is
```
tau(D)−1,
```
one representative from each nonzero Galois orbit of frequencies. This holds even for adaptive querying, and the lower bound uses physical odd regular-block profiles with a shared known growing filter. The case D=1 has empty signature and needs no queries.

**Upper bound.** For a in U_D the field automorphism sigma_a gives sigma_a L(s)=L(as). The orbits of these multipliers on residues mod D are exactly gcd(s,D), and L(0)=0. Read L(g) for each proper divisor g of D. Their known conjugates recover the whole sequence, and the primitive-block inverse recovers the signature. Exact algebraic conjugation, not access to many noisy measurements, is assumed.

**Lower bound.** Restrict to uniform weight across all signed-unit phases at each k|D, k>1. There are tau(D)−1 freely variable conductor weights. By Galois covariance each L(s) in this restricted family is rational, so each exact query yields one rational linear equation in those variables. This family is physically realizable on a full-rank positive integer lattice: for every (k,u), choose the odd representative t of signed class u and let G be the lcm of all these t. A fixed size kG/t then has gcd(kG/t,G)=G/t and reduces to the required k and phase t on inverse-phase-one subsequences. The sizes are all distinct because k/t are reduced rational numbers. At conductor k, any common multiple of kG is attainable equally on its phases by suitable multiplicities. Thus rational kernel vectors can be scaled to genuine signed physical differences with the same G, and a large uniform baseline makes all perturbed weights positive.

For adaptivity, there are only finitely many query sequences of length at most tau(D)−2 modulo D. For each possible sequence choose one nonzero integer lattice direction in its rational kernel. Take a positive baseline large enough to allow all of these finite perturbations. On its actual adaptive branch, the perturbation corresponding to that branch gives identical answers and hence follows the same branch, while changing the signature. This proves the lower bound also for adaptive deterministic algorithms (and algorithms required to succeed on every random tape). It does not assert a lower bound if one has a small a priori mass cap, other observers, or only wants to separate already-known no-hold aliases.

## The rational part has its own closed inverse

For totals W_k=sum_u w_(k,u), average L(s) over all Galois conjugates. Put d=k/gcd(k,s) and let psi be Dedekind's psi function, psi(d)=d product_(q|d)(1+1/q). Then
```
mean_sigma L(s) = (1/2) sum_k W_k [psi(k/gcd(k,s))−1].
```
Indeed reduction onto units mod d is uniform. The sum of g_d over all residues is d²/2 (the zero-frequency coefficient from the csc-square periodization); subtracting by divisors gives sum over units equal to d²/2 times product_(q|d)(1−q^(-2)). Division by phi(d) gives psi(d)/2. This includes d=1. Thus the averaged samples determine all conductor masses without retaining nonrational aspects of the reads.

For an exact integral determinant, take the rows g|D and columns k|D of A_(g,k)=psi(k/gcd(k,g)), including the trivial row and column. This is a tensor product over prime powers p^a||D of matrices indexed 0≤c,b≤a with entries psi(p^max(0,b−c)). Subtract row c+1 from row c for c<a simultaneously (use the original rows); each difference vanishes through column b=c and its next entry is p. The bottom row is all ones. Hence the local determinant has magnitude p^a. The tensor determinant has magnitude product_(p^a||D) p^(a tau(D)/(a+1)). Subtract the all-ones column k=1 from every other column and expand along the row g=D to see that the smaller matrix psi(k/gcd(k,g))−1, with k>1 and g<D, has the same determinant magnitude. This supplies a scalar conductor-mass decoder and explains why the trivial Galois sector alone can saturate the sample budget.

These are counts of exact algebraic readouts, not a finite-noise or raw probability stability claim.
