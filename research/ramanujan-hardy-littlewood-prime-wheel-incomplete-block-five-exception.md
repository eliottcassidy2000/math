# Two leftover slots: the balanced full-color exception at p=5

Continue the [complete-block odd-prime second-wheel theorem](https://github.com/eliottcassidy2000/math/blob/3a5f64118f9adc91e5629b4196bcedc5d4fc070d/research/ramanujan-hardy-littlewood-prime-color-second-wheel-exact-valuation.md) and the [ternary incomplete-block proof](https://github.com/eliottcassidy2000/math/blob/67c51e7f1f2b95e791fecb645455861c9d4ea69f/research/hardy-littlewood-ternary-wheel-all-word-lengths.md). Fix a histogram in base b≡1 mod an odd prime p, plus any fixed suffix. Let a_i count colors i mod p and T=Σ i a_i mod p. Balance means equality of the p counts above the forced b−1 residue. As before we may work with color words, since finer histograms multiply each count by the same factor.

* At length pR+1, balance holds **iff a_T=0**.
* At length pR+2, if any color is absent, balance holds **iff the histogram contains no pair of digits with color sum T** (a repeated color requires two copies).
* At the first two-slot overrun, length p+2, if all colors occur then balance holds **iff p=5 and the color counts are a cyclic rotation of (3,1,1,1,1)**. The five counts are each 168. In particular the ternary never-balance rule at length 2 mod 3 does not generalize to a larger prime, even when all colors are present.

## Exact remainder formula

Let C(c) denote the complete-bank Fourier coefficient, i.e. the coefficient of x^c in P^R with P the [cyclic group determinant](https://arxiv.org/abs/math/0301048). Set C=0 for a negative coordinate. The complete-block proof gives C(c)≠0 exactly for nonnegative c of the correct total with Σ i c_i=0 mod p. A fixed suffix only changes the indexing of the lifted residues.

At length pR+1 the residual position has index 0; the one possible surviving term is C(a−e_T). At length pR+2 the residual positions are 0 and 1, and the nontrivial Fourier value is
     
    Σ_(j mod p) ζ^j C(a−e_j−e_(T−j)).
     
For integral coefficients and prime p, this is zero exactly when all the displayed coefficients are equal, because the minimal polynomial of ζ is 1+x+⋯+x^(p−1). If a color is missing, its coefficient is zero; consequently every coefficient must vanish, and admissible pairs are exactly the nonzero terms by the complete-block criterion. The same gives a necessary and sufficient finite test at any two-slot overrun; exact balancing with every term nonzero is not classified here beyond the first overrun.

## Why five is the first-overrun exception

At length p+2 with all colors present, a common nonzero coefficient requires at least two copies of the midpoint T/2. Two separate doubled colors cannot work: their midpoint equals neither one, so that coefficient is zero while their own pairing gives a nonzero term. Thus the only candidate is a tripled color. Rotate it to 0, so T=0.

The coefficient at j=0 is the coefficient of P for one copy of every color. At j≠0 it is the coefficient for three zero colors and one of each color except 0,j,−j. All these latter coefficients agree by multiplicative relabeling. For p≥7 the normalized coefficients divided by p are respectively −1 and −1/6 modulo p by the prime-wheel valuation proof. They differ unless p=5. At p=3 the first coefficient is −3 and the off-axis coefficient is the pure coefficient 1, again unequal.

At p=5 the first coefficient is exactly −5: use the trace-log coefficient for the four distinct nonzero colors, namely −5·3!, and add the two-block term (−5)^2 from the unique splitting into the opposite pairs. Here the log coefficient of each opposite pair is −5; equivalently it follows from the quadratic trace. The resulting sum is −30+25=−5. The other coefficient is the single opposite-pair coefficient −5. All five Fourier coefficients in the polynomial in ζ are therefore equal, so the actual residue counts are balanced. There are 7!/3!=840 color words, hence 168 per residue.

Direct signed permutation checks of the determinant powers gave no other nonzero-coefficient balance for p=3,R≤8, p=5,R≤4, or p=7,R≤2. Only the first-overrun assertion is universal in the full-color case. This complements the [radix carry and tournament orbit archive](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md): the incomplete-packet marks change the signed Fourier contributions, and exact cancellation can occur even when no allowed residual marking is missing. There is still no prime-weighted estimate here.

AI-assisted research.
