# A full-rank unshifted forecast table for the cap-two Gilbreath clock

The [dyadic clock card](https://github.com/eliottcassidy2000/abstract-structures/commit/28cbf937a93880d4e86cf165e3ef1a29ba878775) prices hidden-state realizations by taking translates in the length of the zero run. Here a different rank test works **without using any translated forecast**. Use one point probability at each consecutive lag (not just dyadic lags). The resulting phase/lag matrix has full rank at every length, even after arbitrary nondegenerate independent binary reporting noise at each lag. The determinant obstruction extends from rational bias to all but a countable set of biases, with any exceptional nonzero bias necessarily an algebraic unit.

## The table

Condition on n initial left-edge zeros. Write \(q=\mathbb P(X=2\mid X\ {\rm even})\), \(v=1-2q\), and \(p=\mathbb P(X\ {\rm odd})\). As in the [marked Pascal formula](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8), at lag s the height-two forecast is
\[
 h_s(n)=(1-p)^{s+1}(1-v^{K(n,s)})/2,
 \quad K(n,s)=\#\{j\le s: j\text{ is a binary submask of }n+s\}.
\]
Assume all three input letters have positive mass and \(v\ne0\). For rational v, and in fact whenever v is not an algebraic unit, for every \(k\ge1\) the k columns \(h_0,\ldots,h_{k-1}\) are linearly independent across the phases \(0\le n<P\), where P is the least power of two at least k. In particular the **square unshifted table** at every dyadic k has rank k. The same proof works using the odd-event forecast and \(v=1-2p\), when that bias is nonzero and not an algebraic unit.

## Anti-periodic blocks with a unique lowest and highest determinant term

Use \(F_s(n)=v^{K(n,s)}\). For \(H\) a power of two, the columns with \(s<H\) are H-periodic. For \(s=H+t\) and \(0\le n,t<H\) use only the difference at phases \(n,n+H\). Set \(u=(n+t)\bmod H\),
\[
 A(u)=2^{\operatorname{popcount}(u)},\quad
 B_t(u)=\#\{0\le j\le t:j\text{ is a submask of }u\}.
\]
With \(\varepsilon_{n,t}=1\) if \(n+t<H\) and \(-1\) otherwise, this difference matrix has entries
\[
 D_H(n,t)=\varepsilon_{n,t}\,v^{A(u)}(v^{B_t(u)}-1).
\]
Indeed the low submasks are always allowed, and the submasks with their H-bit set can appear only in one of the paired phases, with remainder at most t.

* Lowest powers: \(A(u)=1\) only at \(u=0\), where \(B_t(0)=1\). These entries form a permutation, and all other entries have valuation at least two. The lowest term in \(\det D_H\) is therefore \(\pm v^H\).
* Highest powers: \(u=H-1\) gives \(A=H,\ B=t+1\). In every other row of column t the degree is at most \(H\), because \(A\le H/2\) and \(B\le A\). The unique column leaders again form a permutation. The highest term is \(\pm v^{\sum_{t=0}^{H-1}(H+t+1)}\).

Hence \(v^{-H}\det D_H\) is an integer polynomial with leading and constant coefficient both units. Every root of this polynomial is an algebraic integer with algebraic-integer reciprocal. In particular no nonzero rational of absolute value less than one is a root, by the rational root theorem. This supplies a literal determinant witness without eigenvalues of the hidden zero-transition matrix. Transcendental biases are also covered. At a specified finite horizon any remaining exceptions can be tested by the finite list of polynomials (the theorem does not assert actual failures at their roots).

For induction, subtract opposite phases in any relation among the first \(2H\) columns. The lower lags disappear; the invertible block forces all coefficients on the higher lags to vanish. Repeat until the sole constant column \(h_0>0\). The result for partial horizons follows by taking a column subset of the next dyadic table. Affine rescaling \(1-F_s\) changes each anti-periodic block by a nonzero column scalar and leaves the base constant nonzero. A noisy binary report with false-positive rate a and false-negative rate b similarly changes \(h_s\) to \(a+(1-a-b)h_s\). Each higher lag can have its own rates, provided \(a+b\ne1\). Use the exact normalization column \(1\) instead of the lag-zero report if that report is degenerate or identically zero (deterministic inversion or an ordinary symmetric bit flip does not cause this at lag zero). This is an exact-rank statement, not a uniform conditioning or sample-complexity bound. At rational bias the shifted dyadic bank still uses fewer named lags for the hidden-state lower bound; the new witness is an unshifted matrix of independent single-lag reads.

**Archive transfers and scope.** Use the [Hadamard path census](https://github.com/eliottcassidy2000/math/commit/d566871f63150f95e69c4493160bbc76ee2cc73d) move of splitting invisible and live components, here by opposite phases instead of Walsh degree; the [unit-divisor audit](https://github.com/eliottcassidy2000/math/commit/339f7e08a4f8ed70c9ec41385daf9acf829e750b) suggests keeping the exact gate, here all-even ancestry; and the [Collatz coordinate transfer](https://github.com/eliottcassidy2000/math/commit/958f5c2d7f3318a3029d96bfb5638db980016b34) suggests changing charts before imposing a dynamical interpretation. The [Rule 30 support/entropy result](https://github.com/eliottcassidy2000/math/commit/e4dd79fd0c0ab33212a357305e0906c6648b541f) warns that small prediction entropy and large exact probability rank are different observables. This calculation is for model iid inputs, not the prime-3 gap tape.
