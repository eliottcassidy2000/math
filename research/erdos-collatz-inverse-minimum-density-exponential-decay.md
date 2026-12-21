# Canonical Collatz inverse-minimum densities tend to zero exponentially

**Proved.** The fixed-depth canonical representative densities D_d from [the exact recursion](https://github.com/eliottcassidy2000/math/blob/dfb42f158746c4c2cd87a297efcc7b85ad6fce51/research/erdos-collatz-multidepth-inverse-minimum-reciprocal-density.md) decay exponentially. In particular the logarithmic coefficient in the near-critical repetition criterion can be made smaller than any positive constant. This neither makes the coefficient zero with a uniform bound nor rules out nontrivial cycles.

For a positive odd endpoint coprime to three, choose the smallest positive odd coprime-to-three predecessor at depth d. On each of the 2·3^d permitted odd endpoint classes modulo 2·3^(d+1), its eventual chart uses a minimal halving total A and has spacing 6·2^A. (At equal totals choose the smaller intercept.) For given (d,A), the number of valuation words is C(A−1,d−1). Each word can serve no more than two endpoint classes: solving the affine equation forces a single endpoint class modulo 3^d, and among its three next lifts exactly one gives a predecessor divisible by three. The other two lift uniquely to odd endpoints. This is an upper bound on the number of **winning** classes, since several competing words may serve the same class.

For a real cutoff c>1, split the density sum by A≤cd:
```
D_d ≤ (1/3) Σ_{A≤cd} C(A−1,d−1)2^(−A)
       + (1/3) 3^d 2^(−cd).
```
The first sum is the lower tail of a sum of d geometric(1/2) variables on {1,2,…}. For any 0<z<1, it is bounded by [(z/(2−z)) z^(−c)]^d by the generating function and Markov's inequality. Take c=5/3 and z=4/5. The two exponential bases cubed are respectively 3125/3456 and 27/32, both strictly below one. Thus in particular
```
D_d ≤ (2/3) (3125/3456)^(d/3).
```

An optimization within this bound chooses c between log₂3 and 2, z=2(c−1)/c, and balances the exponential bases where
```
c log₂ c − (c−1)log₂(c−1) = log₂3.
```
The root c≈1.641794 gives a common base ≈0.961373. This is only an optimized upper bound, not claimed as the exact decay rate. The first-principles split avoids treating the one-step minimum as the whole inverse minimum or treating choices of different inverse steps as independent. The geometric distribution enters as a counting identity for possible words, not as a law of actual Collatz paths.

## Consequence for the actual parity tape

Let x_T be the shortcut orbit and m_T its count of odd inputs up to time T. On an infinite nonrepeating positive orbit, the fixed-depth reciprocal estimate gives, for each d,
```
log(x_T/x_0) ≤ m_T log 3 − T log 2 + (D_d/3)log(T+1) + O_d(1).
```
Since x_T≥1 and D_d→0, taking first T→∞ with d fixed and then d→∞ gives
```
limsup_{T→∞} (T−m_T log₂3)/log₂ T ≤ 0.
```
So **any positive orbit with a positive logarithmic deficit along an unbounded subsequence must repeat**, however small the positive coefficient. There is no claim that an arbitrary orbit develops such a deficit, or that deficits of smaller order than log T suffice. The [public inverse-fiber gate](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) remains open.

## Variable depth: a quantified power saving for odd visits below X

The same balance gives a shell exponent **log₂(3)/c≈0.96538** in the variable-depth method proposed by Nemenyi and [independently written by Littlewood](https://github.com/eliottcassidy2000/math/blob/5f7b27240c3d9ad83cb7289740793c67c9980e8d/research/littlewood-principia-collatz-odd-merge-harmonic-margin.md#growing-lookahead-removes-the-logarithmic-correction-altogether). Here c≈1.641794 is the entropy root above. The quantitative gain comes from paying the finite rounding cost by the *number of low-budget words*, not the number of all dyadic slots.

Fix X≥2 and d=floor(log₂(X)/c), increasing d to one for bounded X. In any nonrepeating prefix, discard its last d odd inputs, which may have incomplete lookahead. For the rest, take the same d-step lookahead for every odd input x≤X and name its total halving count A. If A>cd, its distinct odd endpoint obeys
```
F^d(x) ≤ X 3^d 2^(−cd) + (3/2)^d.
```
Indeed the multiplier is 3^d/2^A, and the affine intercept is at most (3/2)^d−1 by the all-ones upper bound on the successive halving maps. Thus there are O(X^{log₂(3)/c}) such inputs. If A≤cd, a specified exact word lies in a unique odd class modulo 2^(A+1) (by successive affine congruences), hence contributes at most X·2^(−A)+1 starts below X. Sum the main terms by the geometric tail above: O(X·2^(-(c−log₂3)d)). The one-per-word rounding term is at most C(floor(cd),d), which is O(2^(d log₂3)) by the entropy binomial bound and the defining equation for c. Both are O(X^{log₂(3)/c}), as are the discarded d inputs. Constants are absolute.

This gives O(X^{0.96538…}) visited odd inputs below X, uniformly in the starting point and the length of a nonrepeating prefix. Integrating by dyadic bands bounds the whole reciprocal correction by an absolute constant. For an infinite nonrepeating positive orbit, x_T tends to infinity by distinctness. The exact product therefore implies T−m_T log₂3 tends to minus infinity. Equivalently a bounded-below deficit on an unbounded subsequence forces a repeat. This strengthens the fixed-depth consequence; it still does not force such a subsequence on an arbitrary orbit or determine the eventual cycle.
