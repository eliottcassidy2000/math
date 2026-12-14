# A prescribed periodic fold word has an exact stop-or-linear reset clock

The [matched seam uncertainty set](https://github.com/eliottcassidy2000/abstract-structures/commit/68d3aa20da2ceb4329323fbdf82e0caf42173752) is a step-two interval \(I_d=\{d\bmod2,d\bmod2+2,\ldots,d\}\). [Hadamard's backward interval test](https://github.com/eliottcassidy2000/math/commit/1b70d540953bf1093d83df9dc5941e3c9c5b13b1) prices one fixed suffix; the [adjacent-driver example](https://github.com/eliottcassidy2000/abstract-structures/blob/b7db29dfaa00f51bc18e8ba5a9f52a173b498c48/abstract-concepts/gilbreath-periodic-adjacent-driver-exact-pair-reset.md) gives a particular periodic clock. Arbitrary repeated words have a sharp dichotomy, and a surviving gap has a bounded, explicit witness.

## Periodic dichotomy

Fix a nonnegative driver word and let \(W>0\) be its total charge, \(F\) its composition of absolute-difference folds. If \(W\) is odd, double the word and replace \(F,W\) accordingly. Thus \(F\) preserves each parity. On parity \(p\in\{0,1\}\) let \(J\) be the interval of that parity in \([0,W]\), and let \(X_n\) be the maximum \(d\equiv p\bmod2\) for which \(F^n\) is constant on \(I_d\).

Each fold takes step-two intervals to step-two intervals and is nonexpanding. The whole interval \([0,W]\) traps every fold; above \(W\) a whole period is simply \(F(h)=h-W\), since all attempted subtractions are nonnegative. The successive intervals \(A_n=F^n(J)\) are nested. In at most \(|J|-1\) strict steps they stabilize; let \(N\) be the first stable index. Then:
* If \(A_N\) has at least two heights, **\(X_n=X_N\) for every \(n\ge N\)**. Every resettable initial interval lies below the top of \(J\), and the restriction of \(F\) to \(A_N\) is a bijection, so no future merge in \(J\) is possible.
* If \(A_N=\{y\}\), **\(X_n=X_N+(n-N)W\) for \(n\ge N\)**. The height \(y\) is fixed. Once \(J\) merges, every extra block of heights above it makes a full first-period translation by \(W\). Both directions are exact: all translated heights corresponding to the old interval merge, and the translated first excluded height still fails. At parity zero the translated point corresponding to height 0 lies right on the trap boundary, already covered by \(J\).

The iterates on the stable interval are even simpler. A surjective nonexpanding map of a finite lattice interval must take its extreme inputs to its extreme outputs (in either order), and equality in the diameter bound then forces identity or endpoint reversal throughout. This uses only the diameter bound, not a general interval-dynamics theorem.

**Exact bounded persistence certificate.** The nonsingleton case is equivalent to the existence of adjacent parity heights in \(J\) whose midpoint returns after two periods while staying at distance at least one from every driver at its encounter. For necessity take any adjacent pair in \(A_N\). Its gap is two throughout both periods, since a fold cannot increase a gap and its final gap is two again; the folds therefore never cross the open interval between the heights. On those segments the midpoint follows the same affine branch and returns. Conversely the stated midpoint condition propagates its two neighboring heights identically or in reversed order, so they never merge. A one-period fixed midpoint suffices, but the doubled test does not require orienting the stable interval or assuming its midpoint is on the opposing parity rail.

For example \((1,3)\) on the even rail has charge four, reaches a singleton trap after two periods, and resets exactly through \(4n-2\) after \(n\ge2\) periods. The reversed word \((3,1)\) interchanges 0 and 2 forever, and \(X_n=0\): same charge and period length, opposite verdict.

## Exact one-word criterion at its full charge

There is a different, one-pass extremal test not requiring periodic repetition. On the parity of \(W=\sum_i e_i\), one word resets the entire \(I_W\) if and only if
\[
                       e_i\ \le\ 1+\sum_{k>i}e_k
                       \qquad\text{for each }i.
\]
The height \(W\) follows successive subtractions to zero, so zero must be the common terminal value. Pull its component backwards, retaining the interval containing the marked top height (the remaining charge at that step). The two inverse pieces of \([L,U]\) are \([e-U,e-L]\) and \([e+L,e+U]\), clipped to the nonnegative parity rail. They meet or are consecutive exactly when \(L\le1\), unless the left piece is empty at the nonnegative boundary, in which case it contributes nothing. As long as the inherited lower endpoint is at most one, the new lower endpoint is \(\max(p_i,e-U)\) on the input rail of parity \(p_i\). The upper remains \(e+U\), hence equals the entire processed suffix charge. The new lower endpoint stays at most one exactly when \(e\le U+1\). Once the lower endpoint exceeds one only the right inverse component follows the marked top, so it can never return to the bottom. This proves the test. It is the reversed subset-sum completeness inequality, now for an actual folded trajectory, not a count of arbitrarily assignable signs.

In particular a length-\(r\) word resetting its full charge can have charge at most \(2^r-1\). The reversed powers of two attain it, and reducing the leading largest power by one attains the largest even value \(2^r-2\). Words failing the one-pass test can still synchronize under repetition, as \((1,3)\) shows. Neither assertion fabricates a periodically repeating physical driver in a prime-gap difference array.
