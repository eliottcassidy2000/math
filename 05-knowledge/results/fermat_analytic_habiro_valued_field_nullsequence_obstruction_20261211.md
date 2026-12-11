# Why ordinary nonarchimedean field tests cannot see the analytic Habiro chart

**Proved for the nullsequence presentation in Scholze's Lecture XIII.** The two displayed analytic Habiro conditions cannot hold simultaneously in any ordinary rank-one nonarchimedean valued field with a contracting parameter u. In equal characteristic p the incompatibility holds for arbitrary rank as well, if the nullsequences are interpreted in the valuation topology. Each *finite list* of inverse conditions nevertheless has an ordinary equal-characteristic model satisfying every forward condition. Over a fixed finite extension of F_p((u)) we compute the precise threshold for those weaker tests.

This is an obstruction to a proposed valued-field evaluator, not a claim that the analytic ring is zero, that it is uncovered as a Gestalt, or that the Tate line vanishes. [Scholze, Lecture XIII(iv), Proposition 13.4 and Remark 13.5](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116) states both the nonzero mod-p ring and the surjective comparison in the indicated categorical sense. The lecture presents the analytic ring roughly by the following two families, which are the only assumptions used here. This is also not an obstruction to specialization of the *algebraic* Habiro ring at a root of unity.

## Two demands on the same sequence

In a valued field K write P_N=∏_{i=1}^N(1−q^i), fix v(u)>0, and require all q and 1−q^i to be invertible. The two nullsequence demands read, at rank one,
```
(A) v(P_N) − kN v(u) → +∞             for every positive integer k;
(B) floor(εN) v(u) − v(1−q^N) → +∞   for every real ε>0.
```
Using floors for powers of u is enough; any bounded change in rounding is harmless at rank one and the arbitrary-rank proof below only uses a necessary eventual positivity on an integer subsequence.

If v(q)≠0, all factors have valuation 0 or all have negative valuation, so (A) fails. If v(q)=0 and its residue is not a root of unity, then again all factors have valuation zero. The only remaining case has residue order r<∞. Put s=v(1−q^r)>0. Factors with i not divisible by r have valuation zero.

## Equal characteristic: the sharp real-valued obstruction

In characteristic p the order r is prime to p. For i=rj, Frobenius and the geometric sum give
```
v(1−q^(rj)) = p^ord_p(j) s.
```
Indeed the quotient by 1−q^r at a prime-to-p exponent is a unit, since its residue is that exponent. In rank one this implies
```
v(P_N) = (s/r)(1−1/p) N log_p N + O(N)
```
(with the field parameters and q fixed). To see this use p^ord_p(j)=1+(p−1)Σ_{a=1}^{ord_p(j)} p^(a−1) and sum by divisibility. Each index a up to log_p(N/r) gives the same main term, and the sum of the errors from the floors is O(N). This always passes (A). But the limsup of v(1−q^N)/N is exactly s/r, attained on N=rp^a. A specified condition (B) holds **if and only if** ε>s/(r v(u)); at equality the floored values along that subsequence are nonpositive. Thus demanding every ε>0 is impossible.

For higher rank, even eventual positivity in all the conditions (B), along N=rp^a, forces Ls<v(u) for every integer L≥1: use ε=1/(2Lr), multiply the valuation inequality by 2L and cancel p^a by order. Every v(P_N) is a finite integer multiple of s and is therefore strictly below v(u). This contradicts even eventual positivity in (A) at k=1.

## Rank-one mixed characteristic

If K has characteristic 0 and residue characteristic 0, the same geometric sum shows v(1−q^(rj))=s for all j; hence v(P_N)=O(N), contradicting (A). For residue characteristic p>0, write s_a=v(1−q^(rp^a)). The binomial expansion gives s_(a+1)≥min(p s_a, s_a+v(p)). Because the values are real and s_0>0, s_a eventually exceeds v(p)/(p−1). Thereafter the linear binomial term is uniquely minimal, so s_(a+1)=s_a+v(p), hence s_a=O(a+1). Prime-to-p powers again preserve the valuation by the geometric sum. The total for j≤N/r is at most (N/r) Σ_{a≥0} s_a/p^a=O(N). Thus (A) fails alone in mixed characteristic.

## The finite compatibility gap

Take K=F_p((t)), u=t^e and q=1+t. This passes (A) for every k and passes exactly those inverse tests with ε>1/e. Any finite list of positive ε therefore passes for all sufficiently large e. These witnesses are separate finite tests, not a single field point of the chart.

More precisely, let K be any fixed finite extension of F_p((u)) with residue cardinality Q, ramification index e, and v normalized by v(u)=e. If (A) is satisfied then s≥1 and r≤Q−1, so the best possible threshold for individual inverse tests is
```
ε > 1 / [e(Q−1)] .
```
It is attained as a threshold by q=ζ(1+π), with a uniformizer π and the equal-characteristic Teichmüller lift ζ of an element of order Q−1. At equality (B) still fails. Thus improving the test in this class requires growing ramification, growing residue order, or going beyond an ordinary field evaluator. The same explicit p-power subsequence both produces the large forward valuation and forces the reverse obstruction.

The practical consequence for the ongoing Tate-line question is negative but precise: a classical F_p((q−1))-type norm with a single contracting u cannot settle survival on the full analytic chart by this evaluation route. A categorical comparison or another object preserving the analytic convergence data is needed. Neither the finite approximants nor this point-evaluation obstruction computes any Tate map.
