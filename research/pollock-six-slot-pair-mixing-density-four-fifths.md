# Pair control improves the six-slot thinning threshold

The [sharp six-slot, three-moment construction](https://github.com/eliottcassidy2000/math/blob/6687daa04347575d234a64ad3ed7f1b7de5d8213/research/pollock-six-slot-three-moments-sharp-uniform-crt-law.md) does more than give uniform marginals. It yields a lower bound on the joint probability that any two named indices miss the bank. Combining this with an integer-valued count improves the sufficient density from >5/6 to **>4/5**, with a least-prime cutoff depending on the gap. This is simultaneous for all five cubic families, all three targets, arbitrary powers and arbitrary numbers of primes. As before, the distinct positive indices may need different period blocks.

## Second moments tensorize without an error per prime

Use the exact positive six-slot law in the cited construction. Write P for the constant projection on uniform index space and K for its corrected joint density operator for two different named slots. Over F_p, ||K−P|| on normalized L² is O(p^−1/2). Indeed the ordered quartic fiber argument gives the uniform row-sum bound in absolute value for the uncorrected density, and the reweighting changes it by O(p^−1/2) in that same norm because the correction is uniformly O(p^−1/2) and uncorrected row sums are bounded. Symmetry gives the matching column bound, so Schur's estimate applies. The corrected K fixes constants exactly.

At p^a, decompose L² by whether a function is constant on each mod-p fiber. The law of the existing Hensel lifts gives full independent uniform lifts of *two* designated inputs if the other four have at least three distinct residues. Otherwise the conditional operator can have norm up to one, but the total mass of these bad configurations is O(1/p) in every pinned row. To see this, pin x and choose the second marked coordinate y. The remaining four use at most two labels a,b. For each multiplicity r in {0,1,2,3,4}, the first two moments impose y+r a+(4−r)b=S−x and y²+r a²+(4−r)b²=Q−x². With all three labels used in the expression, eliminate y; the resulting polynomial in a,b is a nonzero quadratic (the coefficient of a² is r(r+1)), so there are O(p) solutions. If a label is unused the remaining equations give O(1) solutions, directly from the nonzero quadratic in one variable. Counting positions costs a bounded factor only. The normalized mass under fixed x is O(p)/p² and the bounded positive reweighting preserves the estimate. A bad tuple still admits uniform individual lifts, by the original one-pinned rank property. Hence the total difference from the pair kernel which independently lifts both observed coordinates is O(1/p) by Schur: the two nonnegative kernels being subtracted have the same lost row and column masses. The nontrivial L² norm therefore remains O(p^−1/2) uniformly in a.

For the CRT product the nontrivial L² norm is bounded by the **maximum**, not the sum, of the local norms. The product Hilbert space splits into constant/mean-zero tensor blocks, each nontrivial block carrying at least one local contraction; every other factor has norm at most one. Extra uniform lifts to the bank period can be independent for the different slots and leave this unchanged.

## Use the fact that the number of misses is an integer

Write b for the density of the complement of the bank, and let W count misses among the six slots. Let epsilon bound the centered pair norm. Uniform marginals give E W=6b, and the pair lower bound is
```
E binom(W,2) >= 15 (b² − epsilon b(1−b)).
```
If W≥1 always, then pointwise binom(W,2)≤3(W−1), since W≤6. Thus necessarily
```
15 (b² − epsilon b(1−b)) <= 18b−3.
```
At b=1/5, the difference between left and right is zero at epsilon=0, so this alone only gives any fixed density >4/5. The endpoint is not claimed. Indeed 15b²−18b+3=3(1−b)(1−5b), and the lower bound exceeds the necessary upper bound as soon as 1−5b>5 epsilon b. Equivalently any fixed least-prime bound giving epsilon suffices for b<1/[5(1+epsilon)].

The gain is analogous to retaining a two-port read of the comparison tensor rather than counting six one-port reports. It is an exact congruence-bank theorem, not a height estimate or a claim of sharpness for the actual arithmetic bank.
