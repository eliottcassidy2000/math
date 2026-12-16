# Polynomial-moment Sudoku ghosts at every odd prime

This extends [Euler’s order-nine 64-shadow construction](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md) and is distinct from the [mod-nine ghost in the solver’s squared offset](https://github.com/eliottcassidy2000/math/blob/4d5712fc3233b0dfd333ade23fc54adcf170d3ee/research/sudoku-offset-digit-banks-and-mod-nine-ghosts.md). A polynomial moment test here is **additive**, \(\sum f(\text{digit})\bmod p^k\); it does not refer to an arbitrary symmetric polynomial of the whole list. The formal Sudoku algorithm does not replace its requests with these moments.

## Exact number of valid-looking column multisets mod p²

Use the p² symbols \(a+pb\), \(0\le a,b<p\), with p an odd prime. For a column of p² cells, all additive polynomial moments mod \(p^2\) agree with a valid column iff, for each low digit a,
\[
 C_a=p,\qquad \sum_{\text{symbols in class }a} b\equiv0\pmod p.
\]
Taylor expansion gives \(f(a+pb)\equiv f(a)+pb f'(a)\). Conversely values and first derivatives can be prescribed separately modulo \(p^2\) at the p distinct low digits: the ideals \((X-a)^2\) are pairwise comaximal (differences of the a's are units). Hence the moments read \(C_a\bmod p^2\) and the indicated b-sum modulo p, and the size bound forces \(C_a=p\).

The number of multisets of p high digits with sum zero mod p is exactly
\[
 A_p=\frac{\binom{2p-1}{p-1}+p-1}{p}.
\]
Use the roots-of-unity filter on the coefficient of \(t^p\) in \(\prod_{b=0}^{p-1}(1-tz^b)^{-1}\). At \(z=1\) the coefficient is the usual multiset count. At each nontrivial p-th root the product is \((1-t^p)^{-1}\), giving one. Thus the full ambiguity is \(A_p^p\). At p=3 this gives \(4^3=64\); at p=5 it is \(26^5\). One explicit distinctness bit per class can certify validity, but reconstructing the hidden multiset needs at least log₂ A_p additional bits per class.

## An exact full-board family and the fraction of real completions inside it

Use row indices \((R,i)\) and column indices \((C,j)\) in \(\mathbb F_p^2\), with R the band and C the stack. In that cell put the low digit \(a=i+C\) and high digit \(b=\lambda_{R,C}j+\eta_{R,C}\), where each \(\lambda_{R,C}\ne0\). Each row and each p-by-p box is valid, because each high-digit map is a permutation. Every column passes every mod-p² additive polynomial test iff for every stack C
\[
 \sum_R\lambda_{R,C}=\sum_R\eta_{R,C}=0.
\]
Indeed fixing the column and low digit leaves exactly one row per band, so its high-digit sum is that affine function of j.

Consequently the number of boards in this family passing the tests is
\[
 \left[p^{p-2}\bigl((p-1)^p-(p-1)\bigr)\right]^p.
\]
For each stack the intercept choices number \(p^{p-1}\); the root-of-unity filter for p nonzero slopes with sum zero gives \(((p-1)^p-(p-1))/p\). A true column family instead requires the p affine maps in each stack to have pairwise disjoint graphs. Over a field any different slopes intersect at a named input j, while equal slopes and distinct intercepts never intersect. Thus the number of genuine Sudoku squares within this family is exactly \(\bigl[(p-1)p!\bigr]^p\). The labeled affine maps are read from the array, so these counts do not divide by an unstated symmetry. The fraction tends to zero as p grows, by Stirling. This is a whole-board obstruction, not just a multiset picked without row and box compatibility.

## Deeper prime-power ghosts and the binary/tournament cue

At mod \(p^k\), the same comaximal-jet argument gives the exact additive interface:
\[
 \sum_{\text{class }a} b^j \pmod{p^{k-j}},\qquad 0\le j<k.
\]
Use \((X-a)^k\) and the coefficient of \((X-a)^j\), not division by \(j!\) in an arbitrary residue ring. In particular, if \(r\ge1\) with \(2^r\le p\), perturb a single low-digit class of the valid multiset by adding \((-1)^{\operatorname{popcount}(b)}\) to the multiplicity of each \(0\le b<2^r\). Multiplicities remain 0 or 2 there, and the multiset is not valid. Its first r second-digit moments of orders \(0,\ldots,r-1\) agree exactly: this is the alternating r-cube cancellation with step lengths \(1,2,4,\ldots,2^{r-1}\). At order r its discrepancy is, up to sign, \(r!\,2^{r(r-1)/2}\), a p-adic unit since \(r<p\). Hence every moment test agrees modulo \(p^r\), but one disagrees modulo \(p^{r+1}\). This last construction is a column obstruction and does not assert that all those deeper ghosts can be assembled into a row/box-valid board.

The four-vertex tournament cue appears already at the two-bit face: the alternating \((+,-,-,+)\) stencil has vanishing constant and linear reads but a surviving mixed response. The Boolean cube and Sudoku's bit operator preserve that reasoning only with its named coordinates. The [old Rule-30 across-fold seam](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) is another example where one joint read is essential. In the actual Sudoku solver the exact offset marker is a positivity constraint over the integers, not an appeal to these lossy modular shadows.

## A precision bracket beyond the explicit cube

There is a stronger nonconstructive lower bound. Give each subset of \(\{0,\ldots,p-1\}\) the signature of its moments \(\sum b^j\bmod p^{k-j}\), for \(0\le j<k\). There are at most \(p^{k(k+1)/2}\) possible signatures and \(2^p\) subsets. Thus if \(p^{k(k+1)/2}<2^p\), two different subsets share a signature. Add the difference of their indicator vectors to the all-ones multiplicities in one low-digit class. The new multiplicities are still 0, 1 or 2, sum to p, and give a nontrivial ghost at precision \(p^k\). This supplies ambiguity up to \(k\) on the order of \(\sqrt{p/\log p}\), stronger than the explicit Boolean cube for large p.

Conversely precision \(p^{p-1}\) forces a valid multiset for every p≥5. After the class count p is fixed, reduce the first p−2 high-digit moments modulo p. The nullspace of the truncated Vandermonde (degrees 0 through p−2 on all points of \(\mathbb F_p\)) is the span of the all-ones vector. Thus the p high-digit multiplicities are either all one or there are p copies of a single b. The first moment, now tested mod \(p^{p-2}\), forces this b to be \((p-1)/2\). At that repeated center the second-moment deficit is \(p(p^2-1)/12\), of valuation exactly one. The second-moment modulus \(p^{p-3}\) is a higher power, so it rejects. At p=3, precision \(3^3\) suffices directly by the full mod-three Vandermonde, and mod 9 fails as above. These upper bounds are not asserted to be sharp for larger p.
