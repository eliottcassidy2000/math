# Third-order Gilbreath apex support: the first mixed dyadic obstruction

Extends [exact second-order apex support](https://github.com/eliottcassidy2000/math/commit/d26228131c247bea1d1b21e1a9f17b7ce115651d). Keep the initial prime-gap orientations fixed and in addition require every comparison in the next absolute-difference row to have the same fixed orientation (strictly monotone positive gaps). Allow arbitrary comparison signs at later rows. There are N gaps, N≥3. This makes the source coefficient polynomial divisible by (1−z)^3, rather than only (1−z)^2.

**Theorem.** The exact minimum number of nonzero source coefficients is:
- 2^popcount(N) if N has at least three binary ones.
- 4 if N is a power of two (necessarily N≥4).
- 4 if N=3·2^a (two adjacent binary ones).
- 6 if N=2^a+2^b with b≥a+2 (two nonadjacent binary ones).

Every minimum is attained by a strictly realized positive integer gap tape satisfying the fixed monotonicity. No guarantee for actual consecutive-prime tapes.

## Arbitrary fixed difference depth

More generally, if the initial r−1 difference layers have fixed orientation and at least one further layer or the final one is permitted its sign, the source polynomial lies in (1−z)^r. In the formal backward expansion there are r−1 fixed terminal difference maps preceded by one difference with a free input diagonal. For integer r≤N, the minimum is at least max(r+1,2^popcount(N)) by the Vandermonde moment identities and Lucas parity. When popcount(N)≥r this lower bound is attained exactly.

To see the construction, choose r dyadic summands of N. Compile the product of their geometric sums R_A using the signed dyadic sum blocks from the earlier proof, then compile the remaining dyadic difference blocks. The final free input diagonal corrects the named output signs before the r unit differences. Multiplication by D^r turns the r geometric sums into the r dyadic differences. This attains ∏ D_A over the selected dyadic decomposition. The construction also allows splitting dyadic summands into two equal halves before choosing r of them.

For r=3 this immediately attains the parity bound when popcount(N)≥3. For N a power of two split N into N/4,N/4,N/2, so the resulting polynomial is (1−z^A)^2(1−z^(2A)) = 1−2z^A+2z^(3A)−z^(4A) with four terms. For N=3A take three equal summands A, producing four terms. Vandermonde proves four is optimal in both cases.

If N=A+B, A=2^a,B=2^b with b≥a+2, split B into B/2+B/2. The three factors D_A D_(B/2)^2 have six distinct nonzero terms, since A<B/2. We show four or five terms are impossible.

## A genuine five-term obstruction

Every apex polynomial has extreme coefficients ±1, and its reduction mod2 has support {0,A,B,A+B} by Lucas. Normalize the constant coefficient to 1 and put C=A+B, last coefficient δ∈{−1,1}. A four-term possibility is
    1+x z^A+y z^B+δ z^C.
A root of order at least three at z=1 imposes zero moments of degrees 0,1,2. Apply the moment identity to the quadratic (t−A)(t−B). It yields AB(1+δ)=0, so δ=−1. The two other moment equations give x=−C/(B−A), y=C/(B−A). For B≥4A their magnitudes lie strictly between 1 and 2, impossible for integers.

A five-term possibility has one extra even coefficient c≠0 at a distinct index j∈[0,C]. The same moment identity gives
    AB(1+δ)+c(j−A)(j−B)=0.
Now δ must be +1, and (j−A)(j−B) must divide 2AB, a power of two. Both absolute differences are powers of two.

If j<A or j>B, the positive powers differ by B−A=A(2^(b−a)−1). Their smaller power must be A by its two-adic valuation, and the larger B. This forces j=0 or C, forbidden.

If A<j<B, the two powers sum to B−A. Its binary popcount is b−a, so with two powers this is possible only b−a=2, B=4A. The possible j=2A or 3A give c=4. Divide all moments by the appropriate powers of A. The sum identity gives x+y=−6, while the first moment gives x+4y=−13 or −17. Neither is integral. Hence five terms are impossible. Six is sharp.

Strict realization follows from top-down integration of signed differences with large constants; the first absolute-difference signs are fixed in this procedure just as required. Keep the oriented prime-gap layer fixed throughout.

## Structural connections

This is a concrete degree-2→3 microcosm of the user's fixed-versus-split symmetry: the second-order parity theorem has only a dyadic two-endpoint exception; the third-order version distinguishes adjacent and nonadjacent two-bit supports. It is not a general theorem for the Gilbreath prime-3 wall.

- [Three nonlinear homogeneous Keller layers](https://github.com/eliottcassidy2000/math/commit/cf4c2f80c4ef2fce967d5c26ee9b0f3ea1fef174): the peer planar-Jacobian theorem separates a three-term moment support from nontrivial cross-layer compatibility. Here actual moment equations, not raw parity, force the new gap at six terms.
- [July Pythagorean two-cube slope atlas](https://github.com/eliottcassidy2000/math/commit/98a989104c55c43fd8af3605e078ad8d45e61917): exact sparse Diophantine configurations depend on local slope arithmetic; our two dyadic endpoints give an explicit integer-ratio obstruction.
- [August low-degree Vandermonde moments and Pell-prefix phase](https://github.com/eliottcassidy2000/math/commit/bdbffd8cc6bc139cfe0bb06be6623e5887e13463): distinguish a moment constraint from a mere support count.
- [Shifted Fermat cap patterns](https://github.com/eliottcassidy2000/math/commit/ad5a75b24125d379633c2f393be462634d03b1f9) motivates testing a product at each exact marked position rather than averaging it.

The general fixed-depth sparse moment problem for r≥4 and small popcount remains open. The unrestricted Gilbreath and π targets are unchanged.
