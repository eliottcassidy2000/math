# Erdős #40: a bounded-cap splice after any finite prefix

This is a constructive follow-up to the [sampling and automatic-language barriers](SAMPLING-AND-DIGITS.md). It gives a uniform way to extend *any* prefix of a capped representation sequence, including the Sidon case related to [Erdős #158](https://www.erdosproblems.com/158). It does not reach the density in [Erdős #40](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/40.lean).

## Splice theorem

Fix \(k\ge2\), and use unordered sums with repetition allowed. Let \(A\subset[1,N]\) have \(m\) elements and be \(B_2[k-1]\). If \(q>k+1\) is an odd prime, \(q^2\ge N\), and \(m\le \tfrac14 q^{1-1/k}\), then one can append at least \(q/2\) points in \([4q^2,6q^2)\) so that the whole union is still \(B_2[k-1]\). The choice can be made deterministically by conditional expectations, retaining the stated cap even after the previous prefix has been chosen adversarially.

**New–new sums.** Let \(d\) be the smallest even integer at least \(k\), and put
\[
 B_f=\{4q^2+x+2q[f(x)]_q:x=0,\ldots,q-1\},\qquad
 f(X)=X^d+a_{d-1}X^{d-1}+\cdots+a_0\quad\text{over }\mathbb F_q .
\]
Here the bracket chooses a representative in \([0,q)\). In a new–new sum the low digits \(x+x'\) never carry in base \(2q\). Thus a fixed integer sum gives fixed field coordinates \((u,v)\), so its representations come from \(f(x)+f(u-x)=v\). This polynomial has degree \(d\), leading coefficient 2, and is symmetric under \(x\mapsto u-x\). Each non-fixed root orbit has two roots; a root at \(x=u/2\) has even multiplicity because the polynomial expressed around \(u/2\) has only even powers. Hence the unordered cap is \(d/2\le k-1\), counting the diagonal. This is exactly where keeping the mixed response helps: for two quadratic graphs of coefficients \(a,b\) the same two-input equation is quadratic when \(a+b\ne0\), but can be constant when \(a+b=0\). Opposite quadratic coefficients, for the centered sum of the two unshifted graphs, really give \(q\) ordered cross representations. Internal Sidon counts alone do not certify a splice.

**Old–new sums.** Choose the \(d\) lower coefficients independently uniformly. For a fixed integer sum \(s\), choose \(k\) distinct old labels and require their \(k\) reflected integers \(s-a\) all to belong to \(B_f\). Values outside the board have probability zero. If two required points have the same input digit \(x\), they are distinct, so the event is impossible. Otherwise the \(k\) requirements on \(f\) are independent uniform field values, by the Vandermonde matrix on its first \(k\) free coefficients. The probability is exactly \(q^{-k}\). There are at most \(3q^2+1\) possible cross sums. Thus the expected total number of bad \(k\)-configurations is at most
\[
 (3q^2+1)\binom{m}{k}q^{-k}\le q/2
\]
under the stated size bound. There is a polynomial with at most this many configurations. One may choose coefficients in sequence, at each stage selecting a value for which the conditional expectation does not increase. That expectation is explicit: each remaining system of evaluations is affine linear over the field, with probability zero if inconsistent and \(q^{-r}\) at rank \(r\) otherwise. Delete one new point from each of the original bad configurations. This removes all of them and cannot introduce another. The old–old, old–new, and new–new sum ranges are disjoint since \(N\le q^2\), completing the proof.

This proof does not assume independent sampling of the new block. The shared low-degree polynomial constrains all new–new sums simultaneously, while providing exactly enough independence for a specified old–new obstruction. Replacing the polynomial by freely chosen digits would lose the former constraint.

## What this yields at infinite height, and the exact gap

One can iterate from a singleton, taking each prime \(q_j\) within a fixed constant factor of the least permitted size, by Bertrand's postulate. After each splice the new prefix has \(\Theta_k(q_j)\) elements and diameter \(O(q_j^2)\). Taking \(q_{j+1}\asymp_k q_j^{k/(k-1)}\) meets both size requirements (enlarge the fixed constants initially). For every intervening \(X\), the preceding complete block gives
\[
 A(X)\gg_k X^{(k-1)/(2k)}.
\]
For example, on \(6q_j^2\le X<6q_{j+1}^2\) retain \(q_j/2\) points and use the upper bound on \(q_{j+1}\). The argument proves the bound for all \(X\) large, not just at placement peaks.

This exponent is \(g/(2g+2)\) for \(g=k-1\), weaker for \(g\ge2\) than [Pliego's \(g/(2g+1)\)](https://arxiv.org/html/2405.04154v1). What the splice buys is an explicit prefix-extension guarantee and an exact coordinate for its cost. At the desired scale \(m\asymp q/\log^C q\), the expected number of bad configurations is of order at most \(q^2/\log^{Ck}q\), a bound too large for deleting one point each. Aging the previous block or increasing a fixed \(k\) does not overcome that power gap. The next viable questions are whether the old prefix can itself be chosen so the bad configurations cluster on fewer than \(q\) new points, or whether successive blocks can keep the same polynomial chart after a change of scale. The theorem does not imply that either strategy succeeds.
