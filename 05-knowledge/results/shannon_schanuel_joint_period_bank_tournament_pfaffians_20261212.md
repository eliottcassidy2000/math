# A joint logarithmic bank and an exact tournament rank transfer

**Status.** The following deductions use classical complex Schanuel as input, as stated and claimed in [OpenAI's December 11 manuscript](https://github.com/openai/math/blob/main/preprints/Schanuels-conjecture-December-11-2026/build/main.tex). This note does not independently establish the manuscript's local-to-global period theorem.

## One bank, rather than separately independent families

The set consisting of e, π, log π, all real log p for primes p, e^π, π^e and exp(π^k) for integers k≥2 is algebraically independent. More generally, the prime logarithms can be replaced by any finite set L of complex logarithms of nonzero algebraic numbers such that L together with 2πi is Q-linearly independent.

Take a finite such L. The tuple (1, iπ, L) is rationally independent: exponentiating a cleared integral relation first forces the coefficient of 1 to vanish, because the remaining product is algebraic whereas e to a nonzero integer power is transcendental. Schanuel then gives the algebraic independence of e, π, L since exponentials of the remaining arguments are algebraic. Adding log π to the tuple preserves rational independence. Otherwise exponentiating a cleared relation with nonzero coefficient b of log π would yield π^b = αe^a with α nonzero algebraic, contrary to independence of π and e. A second application gives independence of e, π, log π, L.

Now append any finite list of distinct nonconstant monomials M in these independent base coordinates, excluding log π and the members of L already used as arguments. The monomial π is allowed: its coefficient in a rational relation can be of the form a+ib because the old argument was iπ. The enlarged argument tuple (1,iπ,L,log π,M) is Q-linearly independent by comparing distinct monomials, with the coefficient of π of the form a+ib. The old exponentials add only e, π and algebraic numbers. Schanuel therefore forces joint algebraic independence of the base coordinates and all the newly appended exp(M). Taking M=π^k (k≥1) and M=e log π gives the stated bank. Rational independence of iπ and the real prime logarithms follows from unique factorization.

## Tournament application: keep the mixed coefficients

Assign each arc i→j of a tournament a positive rational r_ij, and set W_ij=log r_ij, W_ji=−W_ij. Write A_p for the skew integer matrix of edge valuations at p. Define the symbolic matrix A(X)=Σ_p X_p A_p. For every minor, its real specialization at X_p=log p vanishes if and only if its polynomial is identically zero. Consequently the real skew rank, and the complete table of zero/nonzero minors, equal their symbolic versions. This is an exact criterion, not a quantitative lower bound.

In particular a principal Pfaffian is computed by signed **prime-colored perfect matchings**: choose a matching, choose one tag p on each of its edges, and multiply the matching sign and the selected valuations. Group terms by the *complete vector* of prime-tag counts. The Pfaffian vanishes precisely when every grouped integer coefficient vanishes. A sole nonzero contribution in one exponent fiber certifies nonvanishing, even if every single-prime chart is singular.

Example: on four vertices with all arcs forward, put one prime on the three edges from vertex 1 and a second prime on the other three. Each separate matrix has rank two (a star and a triangle respectively), but the mixed Pfaffian is X_p X_q and the joint matrix has rank four. This example itself is unconditional. More generally if each edge is assigned its own prime, each matching has a distinct monomial, so an induced skew submatrix with any perfect matching has full rank under the same Schanuel input.

The same argument applies to polynomial tests over Qbar in the larger period bank. It does not say that near cancellation is impossible. Heights, quantitative gaps and positivity remain separate requirements.
