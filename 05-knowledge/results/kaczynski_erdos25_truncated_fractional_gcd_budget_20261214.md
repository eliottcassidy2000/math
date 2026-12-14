# Truncated gcd budgets for the conditional Erdős #25 second moment

Extend [Hadamard's conditional fractional ownership theorem](https://github.com/eliottcassidy2000/math/commit/c3df7a21715148f2fca8aa4d7406b4f07a80e42a). The exact gcd kernel pays for large compatible overlaps. Its low-gcd portion can instead be absorbed in the second moment, without buying a separate mark for each small label. This is a sufficient criterion, not unrestricted Erdős #25.

## The truncated certificate

Fix a surviving prefix class of period P. Let β be its conditional Haar tail union mass, c_i the disjoint assigned arithmetic masses used in the earlier theorem, and A=Σ_i c_i. Work with the projected compatibility graph and projected gcd labels d. Choose D≥0; require x_(i,d)+x_(j,d)≥1 only for compatible edges of label d>D. Minimize the maximum vertex budget
```
B_D = min_x max_i Σ_(d>D) (1−D/d) x_(i,d).
```
All variables are nonnegative. On finite graphs this is the original LP with label weights 1−D/d. It therefore has the usual edge-mass dual: replace the denominator's vertex maximum over labels of the incident edge mass by the maximum of that mass divided by 1−D/d.

At harmonic cutoff X write L=1+P/H_X. The previous bounded-progression estimate gives d Σ_(adjacent j of label d) c_j ≤ L and the diagonal contributes at most LA. For each compatible edge decompose d into min(d,D)+(d−D)_+. The first part, summed over ordered pairs, is at most D A². Charge the second part fractionally to its ends. It is at most 2L B_D A, because (d−D)_+ appears only through (1−D/d) times the original charge d. Thus one gets the exact useful inequality
```
A² ≤ β [L(1+2B_D) A + D A²].
```
In particular, if Dβ<1, then
```
A ≤ min(1, L(1+2B_D) β/(1−Dβ)).
```
The ambient arithmetic mass bound 1 can be replaced by 1+o_X(1) if conditional masses use the unconditional normalization times P, which is immaterial for fixed P. If β=0 there can be no rule in this class. The same proof holds for the sparse-modulus natural average with its original L=1+P/ρ_X and with the discarded moduli handled as in Hadamard's argument.

This permits separate D_z and B_z in each surviving class. Take a uniform finite-graph bound for B_z, or optimize cutoff by cutoff and use the limsup of the class-average. The sufficient global condition is that the class average of min(1,(1+2B_z)β_z/(1−D_zβ_z)) tends to zero, counting the expression as 1 when D_zβ_z≥1. Use D=0 whenever it pays. In particular one may discard *all* gcd labels up to c/β_z for a fixed c<1 without charging them individually. The proof fixes a prefix before sending X to infinity and uses finite-prefix approximation from below, exactly as in the cited criterion. Exceptional rare classes can also be paid at their full mass rather than at arbitrarily large budget.

## The gap is unbounded on genuine congruence boards

For a prime power q take the projective plane of order q. Assign a distinct ordinary prime to each point, and let D be the largest of these ordinary primes. Each line receives the product of its point primes times one additional private prime, its congruence being residue zero. Then two distinct line rules have gcd precisely the prime of their intersection point. For every point the q+1 lines through it form a clique of one label. Their fractional cover costs at least (q+1)/2 in total for that label. Counting point-line incidences and averaging over lines gives B_0≥(q+1)/2, already ignoring a padding rule.

Choose the private primes large enough that the sum of the line-cylinder masses is at most 1/(100 D). Add a single zero-residue padding rule with a fresh prime modulus between 2D and 4D, and keep that prime out of the private bank. Then 1/(4D)≤β≤0.51/D and B_D=0. The new coefficient is bounded by a constant times β, while the old untruncated coefficient is at least (q+2)β. This is a comparison of arithmetic transfer estimates on legal boards; these finite examples are not themselves hard cases of the density problem.

## Cross-archive inputs

Read this alongside [the realized-gcd core cover](https://github.com/eliottcassidy2000/abstract-structures/commit/ecf6002485ecfc7589a303582d74f07be786d2cb). Three archive draws: the [Schur matching census for wild ramification breaks](https://github.com/eliottcassidy2000/math/commit/5edfbefcd30a34b74f2801ce4086b352956c963b) suggests retaining only the residual cost after eliminating the common component; the [k-nacci fugacity cancellation](https://github.com/eliottcassidy2000/math/commit/d28ff6eb46fbefa0121c327b143fda7a7577931d) is a model for solving the bound only with a positive remaining denominator; the [998001 carry lift](https://github.com/eliottcassidy2000/math/commit/06decbb056fc2cff265ba0a9caa1ac9efd5671c1) suggests marking only the surplus over the base register. No equivalence with those problems is claimed.
