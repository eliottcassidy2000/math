# Why appending zero turns 12 into a new clock

## Documented threads

- [120 as several different recursions](https://github.com/eliottcassidy2000/math/commit/dc69051467c871dbc418913201fa5207f1237941): S5 rank chambers; icosians and \(H_4/E_8\); ramified golden projective clocks; affine-\(E_8\) McKay dimensions with sum 30 and squared sum 120; square-sum block lattice of covolume 120. That note already proves the golden projective periods over \(5^k\); the signed-vector result below retains more information.
- [Converse-sensitive packets and 50-address Moore obstruction](https://github.com/eliottcassidy2000/math/commit/f23753920c3d62bf87e86366916400d1fc8e256e): the 120 symmetry pictures are not interchangeable. The quotient obstruction is not a solution of degree 57.
- [12 as a divisor/tiling handoff](https://github.com/eliottcassidy2000/math/commit/ac422026b0f2212743fc8bac34ecfeaed70419ef): the 12-vertex square-sum graph has three path components of sizes 3,4,5; the 13th and 14th vertices join pieces and 15 first closes a cycle. There are 12 five-vertex tournament classes, counted by a different quotient. The [Ramanujan record chain](https://github.com/eliottcassidy2000/math/commit/d9a0668a89789c4a5ff201a60d7c9be4f235a312) includes \(5040\to60\to12\to6\to4\to3\) under divisor count, and \(\tau(n)^2\le3n\) is sharp only at 12.
- [1089 as two different multipliers](https://github.com/eliottcassidy2000/math/commit/fed9e1cb7e3f39657c0221003afc3825e9bf31e8), [binary digit reversal for a local-limit row](https://github.com/eliottcassidy2000/math/commit/5c46b7b5a6d9e99fc6e72acde715766011fd7bc7), and [two-apex drift words 12 and 120](https://github.com/eliottcassidy2000/math/commit/1a7bbde9dce8f249e29a85e148f8a4d8ede0eda1). The last treats strings as compositions of moves; appending a zero need not mean scaling a path count by ten.
- \(120=5!=\binom{16}{2}=\binom{10}{3}\) is simultaneously a permutation count, a triangular arc count and the eighth tetrahedral number. These are three different counting mechanisms, not identified objects.

## The true decimal clock at 12

Write \(Q=\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)\), and \(\Pi(n)\) for its order mod \(n\). CRT takes the lcm of the clocks. The local orders at \(2^a,3,5^k\) are \(3\cdot2^{a-1},8,4\cdot5^k\) (the 5-part also follows below). In particular
\[
\Pi(12\cdot10^k)=3\cdot2^{\max(3,k+1)}5^k,\quad k\ge0,
\]
where for \(k=0\) there is no 5-part. The periods start \(24,120,600,6000,60000,\ldots\). The first decimal shift creates a fixed point of the Pisano operator; later shifts eventually scale the *period* by ten but never again fix that modulus on this rail. The known [Fulton–Morris theorem](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/16/2/96941/on-arithmetical-functions-related-to-the-fibonacci-numbers) says the fixed moduli greater than one are \(24\cdot5^j\). Thus 12 is the smallest positive integer at which appending zero lands on one, and **all** inputs that do so are \(12\cdot5^j,\ j\ge0\). Each input has twice its own modulus as its Pisano period when \(j=0\); for \(j\ge1\) its period is also twice its modulus, by CRT.

## A 12-state golden clock inside the 120 symmetry

The group \(\mathrm{SL}_2(\mathbf F_5)\) has 120 elements. It is transitive on the 12 nonzero vectors modulo identification \(v\sim -v\). A signed-pair stabilizer has order ten. The Fibonacci matrix \(Q\) itself has determinant minus one, so acts on the same 12 states but lies outside that group; \(Q^2\) belongs to the group. Over \(\mathbf F_5\), \(Q\) has repeated eigenvalue 3 and one eigenline. It makes a 2-cycle on the two sign pairs on that line, and a 10-cycle on the remaining pairs. \(Q^2\) consequently displays \(1+1+5+5\). This is not an identification of a cyclic time group of size 120 with the binary icosahedral group.

There is an exact extension, with two signed primitive orbit lengths modulo every \(5^k\): \(2\cdot5^{k-1}\) above the eigenline, \(2\cdot5^k\) off it. A vector is primitive locally if its reduction modulo 5 is nonzero. For a proof put \(M=Q+2I\), so \(Q^2=-I+M,\ M^2=5(Q+I)\), and
\[
Q^{2\cdot5^j}\equiv-I+5^jM\pmod{5^{j+1}} .
\]
The binomial remainder vanishes since for \(l\ge2\), \(\lfloor l/2\rfloor>v_5(l)\), and \(v_5\binom{5^j}{l}\ge j-v_5(l)\). No primitive mod-5 vector can return with sign after an odd number of steps: such a return would make \(\pm1\) an eigenvalue of that power, whereas its repeated eigenvalue is \(3^{\mathrm{odd}}\). All candidate signed periods divide \(2\cdot5^k\). Use the prior projective formula: periods above the line and off it are respectively \(5^{k-1}\) and \(5^k\), so all signed periods must be multiples of those numbers and even. The displayed congruence gives the matching returns. In each case the first signed return is negative, so ordinary periods double.

Modulo \(10^k\) use primitive pairs (nonzero vector mod each of 2 and 5) and identify only simultaneous sign. At \(k=1\) the cycle signature is \(6+30\). For \(k\ge2\), no primitive vector mod 4 has a negative return: a return time must be a multiple of three by reduction mod 2, and \((Q^3+I)/2\) is invertible mod 2, while \(Q^6=I\bmod4\). The required sign in the simultaneous quotient is thus positive. All primitive mod-\(2^k\) vectors have ordinary period \(3\cdot2^{k-1}\): \(Q^3-I=2Q,\ Q^6-I=4Q^3\), and repeated squaring thereafter retains an invertible leading matrix mod 2. CRT gives precisely the two sizes
\[
L_k=3\cdot2^{\max(k-1,2)}5^{k-1},\qquad5L_k.
\]
The populations are \(6\cdot100^{k-1}\) and \(30\cdot100^{k-1}\) respectively, so there are exactly the **same number of short and long cycles**. At \(k=2\) these are ten cycles each of lengths 60 and 300, not one huge orbit. In the unsigned-*unidentified* mod-10 primitive vectors the signature is \(12+60\), and antipodal quotient halves both. This gives an exact second appearance of twelve via the time coordinate.

## What decimal tricks can transfer

**Appending a block.** In any base \(B\), prepending more history on a residue register is \(x\mapsto B^\ell x+d\), where \(\ell\) is the incoming block length and \(0\le d<B^\ell\). Repeating a fixed decimal block kills initial differences at primes 2 and 5 after exactly \(\max(\lceil a/\ell\rceil,\lceil b/\ell\rceil)\) recurrences in the worst case on \(2^a5^b\); on a coprime-to-10 modulus it is a permutation. This follows immediately by multiplying every input difference by \(10^\ell\). This is the exact sense in which a decimal carry register forgets some information and preserves the rest. Collatz loses odd-primary information only on specified branches, unlike this uniform multiplication.

**Reverse and add.** For three padded base-\(B\) digits with unequal endpoints, reverse and subtract the smaller from the larger. The difference is \((B^2-1)d\) where \(1\le d<B\), with digits \(d-1,B-1,B-d\). Adding its padded reverse gives \((B-1)(B+1)^2\). Thus 1089 is the \(9\) and \(11\) checksum moduli combined as \(9\cdot11^2\), and the same identity groups decimal digits into blocks by taking \(B=10^\ell\). Both checksums come from evaluating a digit polynomial at 1 or minus 1, preserving digit sum mod 9 or alternating sum mod 11. They are not a transfer of the old physical metagraph switch. For mathematical prior work see [Behrends](https://page.mi.fu-berlin.de/bhrnds/publ_papers/1089.pdf).

**Digit powers.** If \(C_{B,r}(n)\) sums the \(r\)-th powers of the base-\(B\) digits, \(r\ge2\), the largest modulus preserved by every input is
\[
\gcd_{n\ge0}(C_{B,r}(n)-n)=\prod_{\substack{p\mid B-1\\p-1\mid r-1}}p.
\]
The input \(n=B\) forces any such modulus to divide \(B-1\); single digits then require \(d^r=d\) modulo it. At a candidate prime all residues are tested and the nonzero group is cyclic, giving the exponent condition. Its square cannot divide the invariant, since the digit \(p\) supplies valuation exactly one. Conversely the stated primes all work by the digit-sum identity. In decimal, every odd exponent at least three has largest invariant modulus **3**, and even powers preserve no nontrivial universal modulus. Thus the old decimal cube basins preserve three colors for an exact reason, but mod 9 alone cannot determine the ultimate basin.
