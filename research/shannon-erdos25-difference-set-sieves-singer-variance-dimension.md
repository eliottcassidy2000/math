# Independent difference-set deletions: exact variance and Singer half-dimension

This extends [Erdős's random modulus law](https://github.com/eliottcassidy2000/math/blob/387b071c3db5b819f6dbf3ef0cd01a392a4be41f/research/erdos25-independent-sieve-random-modulus-exact-variance.md) and [the positive divisor-staircase dimension theorem](https://github.com/eliottcassidy2000/math/blob/c5b72c74c9d1cd594a832f6fc032c6b2a48c56d0/research/shannon-erdos25-positive-sawtooth-variance-and-dimension.md) to independent, multi-residue deletions. This is an extension of the model; multiple forbidden residues at one modulus need not satisfy the distinct-modulus hypotheses of Erdős #25.

Let n_i be pairwise coprime cyclic moduli, F_i⊂Z/n_i a difference set of cardinality k_i, 0<k_i<n_i (every nonzero translation difference occurs λ_i=k_i(k_i−1)/(n_i−1) times). Keep its complement A_i, of size a_i=n_i−k_i. Assume Σ k_i/n_i finite, and let δ=∏ a_i/n_i.

**Exact law.** Include each n_i independently in a random product Q with probability w_i=k_i/[a_i(n_i−1)]. Then for every fixed positive integer length H,
```
V(H)=δ² E[r(Q−r)],   r=H mod Q.
```
The pointwise formula is valid in the compact CRT model and for natural-start window averages, since the summable deletion-density tail controls fixed windows with delayed starts at least n_i. Indeed a tail modulus active by X+H deletes at most k_i((X+H)/n_i+1)≤2k_i(X+H)/n_i points in the range.

For proof, the allowed-set overlap for a nonzero displacement is n_i−2k_i+λ_i, and at zero it is a_i. Dividing by the squared local density gives exactly
```
1−w_i+w_i n_i 1[n_i divides t].
```
Multiply those ratios by CRT independence. The component for a given product Q is the covariance of counting one residue mod Q, after subtracting its mean and scaling. Summation over t in a window gives r(Q−r), as in the single-residue model. Notice E Q=∏[1+(n_i−1)w_i]=δ^−1, so V(H)≤δ² H E Q and dominated convergence gives V(H)=o(H).

### Generalized variance dimension

Let θ=limsup_(x→∞) log(1+Σ_{n_i≤x}k_i)/log x. Then
```
limsup_(H→∞) log(1+V(H))/log H = θ.
```
For all sufficiently late moduli k_i/n_i≤1/2 and w_i<1/2, so the coefficient n_i²w_i/(1−w_i) is comparable to k_i by universal constants. There are only finitely many early moduli and if w_i=1, that modulus is forced in every random product and can be absorbed as a constant factor. For θ<s<1, the weighted sum Σ k_i/n_i^s converges, and expanding the independent product shows E Q^(2−s)<∞. Since r(Q−r)≤min(Q²/4,HQ)≤H^s Q^(2−s), V(H)=O_s(H^s). For θ=1 use the above linear bound. The lower bound follows by retaining products consisting of exactly one late modulus (and all forced early factors). These have probability comparable to w_i, and their length averages over H≤L, for product Q≤L, are at least c Q². Thus the average is ≥c Σ_{n_i≤L/C}k_i. Taking a maximum length proves the limsup exponent as before. This argument uses no prime independence beyond the pairwise-coprime CRT condition.

### Singer planes provide a literal half-dimensional family

For r a prime power take the classical cyclic Singer difference set of size r+1 in the projective plane clock n=r²+r+1. Then a=r² and the weight simplifies **exactly** to w=1/r³. This projective-plane construction can be seen directly: the quotient F_(r³)^*/F_r^* is cyclic of order n, and the projective points of any 2-dimensional F_r-subspace form r+1 points. For a nontrivial scalar class its translate is a different projective line (a nontrivial element of F_(r³) has irreducible degree three over F_r, so cannot stabilize that subspace). Two projective lines intersect in exactly one point; this proves the difference-set property.

Choose r_i to be primes growing at least geometrically, with r_(i+1) ≡ −1 mod ∏_{j≤i}(r_j²+r_j+1). Dirichlet's theorem gives arbitrarily large such primes, and then all clocks n_i are pairwise coprime. Infinitely many such clocks with arbitrarily small density loss are possible by starting large. Since k_i≈√n_i, θ=1/2: the weighted count is O(√x) by geometric growth and is ≥√n_i on the named subsequence x=n_i. Thus the exact variance limsup exponent is one-half, even while δ is as close to one as desired.

Quiet lengths can coexist: choose the next r_i so large that r_(j+1)>2^j M_j², M_j=∏_{i≤j} n_i. At H=M_j every product of the first j moduli divides H, so its sawtooth vanishes. Using r(Q−r)≤HQ, the expectation on the event of including any tail modulus is bounded by E Q times Σ_tail [w_i n_i/(1+w_i(n_i−1))] ≪Σ_tail 1/r_i, by a union bound under the Q-size-biased product measure. Therefore V(M_j)≪M_j Σ_tail 1/r_i→0.

This gives a geometric local deletion model, rather than a random one: the Fano clock r=2 has n=7,k=3,w=1/8; the r=3 plane has n=13,k=4,w=1/27; the r=4 plane has n=21,k=5,w=1/64. Their inverse cubic weights arise from the overlap of projective lines, not numerological coincidence.

Three historical lenses: [June Singer–hexagonal-wallpaper multiplier](https://github.com/eliottcassidy2000/math/commit/92ee992443a158d75f91ac901c44a73b418203b0) motivates the exact r²+r+1 projective clock; [cyclic masks and Fano product channels](https://github.com/eliottcassidy2000/math/commit/07ec1710d823e7cdacaa522cd610c984c4478669) suggests preserving the actual two-point overlap; [March Paley Fourier uncertainty/localization](https://github.com/eliottcassidy2000/math/commit/b47604c206dd5596c53580592330b109960bbd51) motivates distinguishing equidistributed spectral support from the growth of the observable. The unrestricted Erdős problem is still open.
