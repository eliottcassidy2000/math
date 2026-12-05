# The odd-leg square anchor and the prime boundary at boards 2, 4, 8

This develops the [chessboard leg swap](../chess_transpose_39_right_triangle_20261205/README.md), the [summand/multiplicand graph comparison](../summand_multiplicand_growth_20261111/README.md), the [fixed-odd-leg fibres](../consecutive_pythagorean_leg_square_splice_20261204/README.md), and the [Fermat/Moore packet](../fermat_pythagorean_moore_packets_20261204/README.md). The new boundary is an exact statement about *how many triangles* share the board's odd leg, followed by a constraint on their primes.

## 1. The central summand pair of a multiplicative square

At an odd integer \(t>1\), its square has no fixed point in the additive parent-pair involution. The nearest pair to the deleted/equal-parent diagonal is exactly
\[
 e=\frac{t^2-1}{2},\quad c=\frac{t^2+1}{2}.
\]
Their center is \(t^2/2\) and their difference is 1, so \(c^2-e^2=(c-e)(c+e)=t^2\). This is the \((9,40,41)\) construction, with midpoint \(40.5\). In the multiplicand fibre of the **same** target \(t^2\), \((t,t)\) is instead the fixed pair. The positive strict-product chart can delete this pair as a square, while the strict-summand chart keeps its two neighbors. This makes precise which diagonal is being used. The old prime-power encoding \(a\mapsto p^a\) carries the summand double to the multiplicand square, but that encoding is not itself the triangle map.

More generally the triangle is a joint pair of graph readings: choose \((u^2,v^2)\) in the multiplicand fibre of \(t^2\) with \(uv=t\), and take the half-difference and half-sum. Then
\[
 c-e=u^2,\quad c+e=v^2,\qquad
 (t,e,c)=\left(uv,\frac{v^2-u^2}{2},\frac{v^2+u^2}{2}\right).
\]
It is primitive exactly for coprime positive odd \(u<v\). For a primitive triangle the two odd factors \(c-e,c+e\) are coprime with square product, hence squares, so this recovers all solutions. The odd-leg rail with \(c-e=1\) is the special *unit* split \((1,t)\). It uses a multiplicand parent that is deliberately excluded in a nonunit product graph, another reason not to identify the graph restrictions. For prime-power \(t\), including \(t=9\), the unit split is the only one: one may not put copies of the same prime on both sides of a primitive split.

## 2. Exactly why the boards 2, 4, 8 are the boundary

For \(d=2^r\), let \(t=d^2-1\). The two named coprime splits of \(t\) are
\[
 (d-1,d+1)\quad\text{(board, leg swap)},\qquad
 (1,d^2-1)\quad\text{(nearest square summands)}.
\]
They produce the following:

| side \(d\) | nonunit flanks when distinct from the unit split | board triple | unit-split triple |
|---:|---|---|---|
| 2 | \(1,3\) | \(3,4,5\) | \(3,4,5\) |
| 4 | \(3,5\) | \(15,8,17\) | \(15,112,113\) |
| 8 | \(7,9\) | \(63,16,65\) | \(63,1984,1985\) |
| 16 | \(15,17\) | \(255,32,257\) | \(255,32512,32513\) |

**Theorem.** The first three dyadic boards are the only ones whose odd leg admits at most two primitive triangles. Board 2 has one; boards 4 and 8 have two; all later dyadic boards have at least four.

Each prime power of \(t\) goes as one packet to exactly one flank. Thus there are \(2^{\omega(t)-1}\) unordered splits. For \(r\ge2\), the two displayed board flanks are relatively prime and greater than one. The count is two iff both are prime powers. An elementary prime-power argument suffices:

- If \(2^r-1=p^a\) with \(a\) even, then \(p^a+1\equiv2\pmod 8\), impossible for \(r\ge2\). If \(a>1\) is odd, the factorization \(p^a+1=(p+1)(p^{a-1}-\cdots-p+1)\) has a nontrivial odd factor. Hence \(2^r-1\), if a prime power, is prime.
- If \(2^r+1=p^a\) with \(a>1\) odd, \(p^a-1\) again has a nontrivial odd factor. If \(a\) is even, \(p^{a/2}-1,p^{a/2}+1\) are even powers of two differing by 2, so they are 2 and 4. This gives the single extra possibility \(2^3+1=9\).
- If both flanks are prime, \(2^r-1\) forces \(r\) prime while \(2^r+1\) forces \(r\) a power of 2 (factor any nontrivial odd part of the exponent). Thus only \(r=2\) works.

So 8 loses the twin-prime property but not the two-packet property: **\(7,9\) is prime plus prime power**, and the two primitive triangles for 63 are exhaustive. This is a finite boundary proved for all dyadic sides, independent of unknown Fermat primes. The two angle constructions are distinct beyond board 2. Under \(d\mapsto d^2\) the shared odd leg obeys \(t(d^2)=t(d)\,(d^2+1)\): the next leg multiplies the old leg by the board hypotenuse. This is the Fermat product recursion, not ordinary board doubling and not angle doubling.

## 3. The two hypotenuses see different prime clocks

Write
\[
 H=d^2+1=2^{2r}+1,\qquad C=\frac{(d^2-1)^2+1}{2}
     =2^{4r-1}-2^{2r}+1 .
\]
Reduction of \(2C\) modulo \(H\) gives 5. Hence \(\gcd(H,C)=5\) for odd \(r\) and 1 for even \(r\): \(4^r\equiv-1\bmod5\) precisely for odd \(r\). This explains the common factor on the 8-board, where \(H=5\cdot13\) and \(C=5\cdot397\). On the 4-board they are the distinct primes 17 and 113.

The unit-split side has a stronger restriction than either of those sample factorizations. For \(k=4r-1\), put \(C_+=2^k+2^{(k+1)/2}+1\), so the two coprime integer factors satisfy the [Aurifeuillian identity](https://www.cs.purdue.edu/homes/ssw/aurif/mark.pdf)
\[
 C\,C_+=2^{2k}+1=4^k+1.
\]
Every prime divisor \(q\) of \(C\) therefore has \(2^{2k}\equiv-1\bmod q\), so
\[
 \operatorname{ord}_q(2)=4s,\qquad s\mid k,\quad s\ \text{odd}.
\]
Indeed the order divides \(4k\) but not \(2k\). Hence **no prime divisor of any Fermat number other than 5 can ever divide \(C\)**: the order of 2 at a prime divisor of \(F_i\) is \(2^{i+1}\). See [Conrad's notes on Fermat factors](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf). For even \(r\), 5 is excluded too.

There is a prime-exponent test even without looking up any factors. For odd \(k\), the two numbers \(2^k\pm2^{(k+1)/2}+1\) are the norms of \((1+i)^k-1\) and \((1+i)^k+1\), in some order. If \(k=ab\) is composite, \(a,b\ge3\) odd, each expression factors over the Gaussian integers: write it as \(z^b-w^b\) with \(z=(1+i)^a\) and the appropriate sign unit \(w\). Both factors have norm greater than one, since \(|z|>2\), \(|z-w|>1\), and \(|z^b-w^b|/|z-w|\ge (|z|^b-1)/(|z|+1)>1\). Therefore primality of \(C\) forces \(k=4r-1\) prime.

Taken together, **simultaneous primality of \(H,C\)** forces \(r=1\), or \(r=2^j\), \(j\ge1\), with both a Fermat prime \(F_{j+1}\) and the Mersenne prime \(2^{j+2}-1\) in the test. This is necessary, not sufficient: the known Fermat rungs \(r=1,2,4,8\) give \(C=5,113,13\cdot41\cdot61,5581\cdot384773\), respectively. Thus among known prime board hypotenuses only the 2- and 4-boards have prime unit-split companions. The stronger four-prime condition (both flanks and both hypotenuses prime) selects the 4-board outright. Neither result assumes the Fermat prime list is complete.


The prime 41 from \((9,40,41)\) returns as an actual divisor on the dyadic companion rail: \(41\mid C(2^r)\) **iff \(r\equiv4\bmod10\)**. The roots of \(t^2+1=0\bmod41\) are \(t=\pm9\), so this asks whether \(4^r\) equals 10 or 33. The element 4 has order 10, \(4^4\equiv10\), and \(33^{10}\equiv-1\), excluding the second root from this orbit. In particular the next board beyond the two-triangle boundary, \(d=16\), has shared odd leg \(255\equiv9\bmod41\). This gives a concrete arithmetic return of 41 without identifying the two triangles.
