# Full splitting improves the logarithmic moment-curve cover barrier

Fix r>=4 and a large prime p. Let C(t)=(t,...,t^r) over F_p and S be the sum of r copies of C. Put delta=1/r!, q=1-delta, and write H(x)=-x log x-(1-x)log(1-x) for binary entropy in natural logarithms. Any menu of translations of S that covers F_p^r has size at least
\[
 \frac{\frac12\log p-O_r(\log\log p)}
 {H(4\delta)-\log(1-\delta)}.
\]
The translations can be in arbitrary directions and depend on p. At r=4 the coefficient is about 1.014 times log p, compared with (2 log 2)^(-1)=0.7213 for the quadratic-discriminant test. As r grows, this lower-bound coefficient is asymptotic to r!/[8 log(r!)]. This is a barrier for one common moment curve, not a solution to Erdős #1192.

## Uniform intersection estimates for all root permutations

Use Newton's identities to write the monic polynomial P_s with root power sums s. A point belongs to S iff this polynomial splits. For any j distinct translations, let I_j count their common points. The uniform estimate we need is
\[
 I_j=\delta^j p^r+O_r(jp^{r-1/2}+j^2p^{r-1})
 \qquad (1\le j\ll p).
\]
In particular there is no exponential conductor cost as a function of j after dividing the ordered-root count by the fibre degree.

Here is a proof. Slice by fixing the first r-1 power sums and varying the last one. Each translated polynomial has the form A_i(Y)-c_i t, up to a constant absorbed into A_i, with c_i nonzero. Its discriminant as a polynomial in t has degree r-1 with constant nonzero leading coefficient. By [Littlewood's distinct-discriminant argument](https://github.com/eliottcassidy2000/math/commit/3010446ad64f3d54ba1a5048a52d035f4a0e48a7), the translated discriminants are distinct, absolutely irreducible in all r coordinates. Hence each is square-free over the fraction field of the first r-1 coordinates (its t-degree is below p), and pairwise resultants there are nonzero. A polynomial zero bound removes O_r(j^2 p^(r-2)) slices, after which the j discriminant polynomials have simple and disjoint roots.

On a good slice each cover t=A_i(Y)/c_i is geometrically transitive (the rational map has degree r). All finite branch inertia are transpositions, since the critical points and their values are simple and distinct. These finite inertia groups normally generate the monodromy: the quotient after killing them would be a cover branched only at infinity and tame, which is trivial by Riemann–Hurwitz. Thus the geometric group is S_r. Disjoint finite branch loci now give S_r^j for the composite ordered-root cover: finite inertia supplies a transposition in just one factor, and conjugation in that factor generates all of it.

The connected cover of the line with the branch points removed has degree D=(r!)^j. Its smooth projective model has genus O_r(jD) by the tame Riemann–Hurwitz formula (p>r ensures D prime to p); O_r(jD) points suffice to restore the removed fibres. The [Weil bound for curves](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) gives p+O_r(jD sqrt(p)) ordered lifts. Off the branch points each completely split tuple has exactly D rational lifts, and every other tuple has none. Divide by D, add the omitted branch points trivially, and sum over slices; even treating all bad slices trivially proves the estimate.

## Lower-bound sieve on the translation events

For a menu of m shifts choose an odd J=4 delta m+O(1). Bonferroni bounds the uncovered count from below by its order-J alternating intersection sum. In the independent model the full sum would give q^m p^r. The truncation error in that model is at most binom(m,J+1) delta^(J+1) p^r. Its exponential rate is
\[
 H(4\delta)+4\delta\log\delta\leq 4\delta(1-\log 4)<\log q,
\]
using delta<=1/24. Thus that error is exponentially smaller than the main term as m tends to infinity.

There are at most O_r(exp(m H(4 delta))) subsets of orders up to J (the bounded rounding of J changes this only by a constant depending on r). Applying the uniform intersection estimate to those terms contributes O_r(m^2 exp(m H(4 delta)) p^(r-1/2)). This is smaller than q^m p^r in the range stated in the theorem, taking the log-log constant sufficiently large. Hence such menus leave genuine holes; by extending any shorter menu to the tested size, the result also excludes every shorter cover.

The logarithmic barrier gains by using that complete splitting is rare. A sign-only witness uses half-density at every event; truncated full splitting requires reading only a small fraction of the events before its Bonferroni bias already resolves the sign. For comparison the elementary greedy upper bound is ceiling((r log p+1)/(-log(1-|S|/p^r))), with |S|=binom(p+r-1,r), so a logarithmic menu does always suffice, just at a larger constant.
