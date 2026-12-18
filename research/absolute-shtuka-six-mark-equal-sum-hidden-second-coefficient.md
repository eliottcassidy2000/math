# Six marks: equal chart sums do not determine integral gluing

The [two-by-two signed-sum test](https://github.com/eliottcassidy2000/math/blob/1c3f65914b53f41e1bfd58e506c1098f8580d215/research/littlewood-shtuka-sharp-four-mark-integral-gluing-precision.md) is exact at its size. Three-by-three charts can hide arbitrarily much even with the chart sums identical and every edge valuation named. For motivation compare the [pair-of-pants card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pants-boundary-gluing/archive-notes.md): the read must preserve composition, not just summarize each boundary.

## Affine-remainder law

Let P,Q be monic degree n>=2 over a DVR with disjoint roots in the fraction field and Q−P=aT+b. The mixed overlap is the cokernel of multiplication by Q in R[T]/P. Set m=min(v(a),v(b)) and L=v(Res(P,Q)). Its exponents are (m,...,m,L−(n−1)m), with n−1 copies of m. All entries are divisible by pi^m. In the power basis the first n−1 columns have b on the diagonal and a just below. For j<=n−1 take rows and columns 0 through j−1 to get minor b^j, or rows 1 through j and columns 0 through j−1 to get a^j. This attains the lower bound jm on the j-th determinantal divisor; the last divisor is the resultant.

In two equal-sum triples, a is the difference of their second elementary symmetric coefficients. Translate one marked left root to zero; v(b) is the sum of the valuations in its cross row. Any left root can be used, in particular a row with minimum sum, and translation does not alter a. Thus a single signed second-coefficient read at this cap determines the Smith type in the equal-sum case. It does not determine the obstruction class of arbitrary chart values.

## Sharp gap in a root-lift fiber

For p>=7 and t>=2, put A=p^t and fix an integer K>2p^t prime to p. Use triples A(0,4K,5K) and A(K+u,2K−u,6K), where u=0 or u=p^r with 1<=r<=t. The real order of the six named points is constant, and after removing A their six reductions are all distinct. Thus all fifteen valuations are t. Both chart sums are exactly 9KA. Direct expansion gives a=A²u(K−u), b=−6K(K+u)(2K−u)A³. Consequently m=min(2t+v_p(u),3t) and the exponents are (m,m,9t−2m).

At address precision N>=t+1 the largest remaining variation in the largest exponent is exactly 2 max(0,2t−N). An observed nonzero digit of u fixes its valuation; otherwise v_p(u)>=N−t. Every exponent in the resulting step-two progression occurs for the same observed residue, by choosing r from N−t to t or taking u=0. Thus actual polynomial root lifts need not realize the entire [arbitrary matrix fiber interval](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f49f655e82ede8207b17a0e8bde533a086ebbb98/notes/truncated-gluing-matrix-exact-smith-fiber.md), even with known determinant.

For p=7,t=3,K=1000 the choices u=7,49,0 share the full four-digit address reading, both sums, and all fifteen valuations. Their Smith triples are (7,7,13), (8,8,11), and (9,9,9). This is an exact local interpolation model, not global shtuka descent.
