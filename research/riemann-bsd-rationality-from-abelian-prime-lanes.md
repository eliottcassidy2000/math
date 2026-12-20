# One inert prime lane can suffice for the BSD support rationality test

Read this as a classical consequence *after* the support-extraction mechanism in [BSD Chapter 15](https://github.com/openai/math/blob/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61789-L61829). In that chapter a fixed algebraic coordinate α has already been extracted, and the size of the local prime-field test kernel is bounded above by the fraction of its degree-one sectors. The note changes the distribution of primes sufficient for rationality. It does not construct the support point or show that the manuscript's local tests meet the new hypotheses on a sparse set.

## Exact conditional sector mass

Let K=Q(α), let L/Q be finite abelian, let A=Gal(L/Q), and put B=K∩L. Fix g∈A. Away from the usual bad primes set u(p) equal to the number of degree-one primes of K above p divided by [K:Q]. Then the prime harmonic mean *within the lane Frob_p(L)=g* is

    E[u | g] = 1/[K:B]  if g|_B=1,
               0        otherwise.

The same holds with log(p)/p weights. To prove it, take a finite Galois field M containing L and the normal closure of K. Let G=Gal(M/Q), H=Gal(M/L), J=Gal(M/K). The quantity u is the fixed-point fraction of the Frobenius permutation on G/J. By the [Chebotarev prime-counting theorem](https://taucetiproject.org/docs/TauCeti/NumberTheory/Chebotarev/PrimeCounting/Chebotarev.html) and partial summation, the conditional mean is a uniform coset average over H·g̃; the fixed-point count is conjugacy invariant. Normality of H means each element of this coset induces the same permutation on the H-orbits of G/J. An orbit not stable under g̃ contributes zero. On a stable orbit its contribution to the *mean number of fixed points* is one: for each point in the orbit, a proportion 1/(orbit size) of elements of H send its g̃-image back to it. The H-orbits are G/HJ, and HJ fixes B. Because G/H is abelian, its permutation on G/HJ is a translation: it fixes every orbit if g is trivial on B, otherwise none. Divide the resulting mean by [K:Q] to obtain the formula.

In either prime weighting, reports on only part of a lane may be counted as zero at unmeasured primes: a valid reported fraction bounded above by u(p) cannot have a larger mean than u. Thus a within-lane mean above 1/2 already implies K⊂L and g fixes K. With several named lanes, testing each above 1/2 gives

    K ⊆ L^〈tested Frobenius labels〉.

In particular, generating labels give rationality. This also applies to both coordinates separately or to a joint coordinate field if its sector fraction has been established by the transfer. The strict threshold cannot be replaced by ≥1/2: for a quadratic K disjoint from L the formula gives exactly 1/2 on every lane.

## An exact contrast with the Paley rank streams

Take L=Q(i). The single inert lane p≡3 mod 4 is a generating lane; if its kernel test has mean greater than 1/2 *inside the lane*, it forces a fixed coordinate to be rational. This is true despite that same lane being unable to distinguish the rational ranks of the [two CM curves in our half-prime trace alias](https://github.com/eliottcassidy2000/math/blob/a4a2e0bdc7add144c550af97ed05eb4d50bd2984/research/riemann-paley-half-prime-traces-isogeny-and-cm-rank-alias.md). The observables differ: here one has strong fixed-point information at the same extracted coordinate, not scalar elliptic traces. Testing only the split lane can never rule out a coordinate in Q(i) on this basis. As a sharp actual elliptic example for the threshold, the point (2,√6) on y²=x³−x generates a quadratic field disjoint from Q(i), so its joint sector mean is 1/2 in either lane.

This refines [Parmenides's unconditional average sector bound](https://github.com/eliottcassidy2000/abstract-structures/blob/0097ce0e13ad5e952e1d5dc09e873f8dc0e7060f/abstract-concepts/bsd-rationality-sparse-variable-prime-field-mass.md) and shares the [abelian trace-bank dictionary](https://github.com/eliottcassidy2000/math/blob/e6b7aade723f12e8645337e671cfcc4d9fec81a3/research/riemann-abelian-elliptic-trace-binary-stabilizers.md) of retaining named Frobenius classes rather than an unlabeled density. The exact hypotheses differ: this calculation uses a point already fixed independently of the prime, and assumes a strong local kernel fraction on each retained lane. It does not turn the optimized auxiliary-polynomial construction into a sparse-lane transfer.
