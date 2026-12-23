# Exact and optimal offset banks for word-equation square gates

2026-12-23. Circular pass 11/223. Source [000192](https://github.com/anthropics/crypto-notes/tree/main/notes/000192-word-equations-length-undecidable), README and complete squares.tex. Its squaring gate uses four consecutive divisibility conditions plus an independently constructed cubic upper bound. We derive the exact arithmetic gap for every fixed offset bank and prove that consecutive offsets uniquely maximize the worst-case leading gap. The word-horn construction is not reaudited.

Let A={a_1<...<a_k} be distinct integer offsets, k>=2, and take u sufficiently large that u+a_i>0. Define P_A(u)=product_i(u+a_i), L_A(u)=lcm_i(u+a_i), and
D_A=lcm_i product_(j≠i)|a_i-a_j|.

**Exact theorem.** P_A(u)/L_A(u) divides D_A for every u. Equality occurs on an infinite arithmetic progression (in particular at arbitrarily large u). Thus
liminf_(u→∞) L_A(u)/u^k = 1/D_A.
Moreover (k−1)! divides D_A for every A, and equality D_A=(k−1)! holds exactly when the offsets are consecutive.

Proof: fix a prime p and choose i maximizing v_p(u+a_i). For j≠i, the ultrametric inequality gives v_p(u+a_j)<=v_p(a_j−a_i), with equality if v_p(u+a_j)<v_p(u+a_i). Hence the valuation of the product/lcm ratio is at most max_i sum_(j≠i)v_p(a_i−a_j)=v_p(D_A). For each prime dividing D_A, choose i attaining that value, and impose u≡−a_i mod p^M with M strictly greater than every finite valuation among the differences. Then v_p(u+a_i)>=M and all other valuations equal their difference valuations. The Chinese remainder theorem imposes these finitely many choices simultaneously; at primes not dividing D_A the ratio already has zero valuation. This proves exact worst-case denominator and the limit formula.

For factorial divisibility, for each p descend the residue-class trie of A, always taking a largest child among the p classes. At level h at least ceil(k/p^h) offsets remain, by repeated ceiling division. Eventually select one terminal offset a_i. Its total valuation against all other offsets is the sum, over h>=1, of the number of other offsets in its same class modulo p^h. This is at least sum_h (ceil(k/p^h)-1)=sum_h floor((k-1)/p^h)=v_p((k-1)!). Hence the factorial divides D_A. For consecutive offsets the products of distances are exactly i!(k−1−i)! (i zero-based). Each divides (k−1)!, and an endpoint attains it. Conversely if offsets not consecutive then the left-endpoint product is strictly larger than (k−1)! (each distance to the jth point is >=j, at least one >j); as it divides D_A, equality is impossible.

## Application to the source gate

The simultaneous divisibilities u+a_i | v+a_i u are precisely v-u² divisible by L_A(u). Thus outside the correct square, the nearest admissible offsets from it have magnitude exactly L_A(u). For consecutive k=4, D=6 and in fact L(u)=u(u+1)(u+2)(u+3)/(2gcd(u,3)); the source's 6 in its third finite difference is the sharp worst constant, not merely a loose analytic bound.

For any k=3 fixed offsets D_A>=2 and the worst asymptotic gap is <=u³/2; consecutive achieves equality. Thus three fixed offsets alone cannot exclude the first larger value under a guaranteed large cubic cap Cu³ with C>1/2 on all sufficiently large u. For four consecutive offsets the gap is at least u^4/6, making the source's cubic cap effective. This is an optimality result within the fixed-offset-divisibility template; it does not rule out other length constraints or a modified horn.

## Replay
All 255 offset sets in intervals [0,M−1] containing both endpoints, M=2,...,9. 2,007,129 u-values evaluated with exact integer products/gcd/lcm. Each ratio divided D_A, factorial divisibility held, and the maximal ratio was attained whenever the checked window covered the full sufficient CRT period.

## Archive bridges
- [March Vandermonde-sigma residual ratio](https://github.com/eliottcassidy2000/math/commit/e4231d32991d103562ad0d18a5ff39e81190d598): the fixed finite-difference denominator is now exactly a prime-trie invariant rather than just its factorial bound.
- [March Cayley-line arithmetic addresses](https://github.com/eliottcassidy2000/math/commit/9b16836a987cb1df8c0547d7e9fcd99a2a8154a4): separating numerator, denominator and synchronized offset marks is the right carrier for the square test.
- [Helly entropy / scale rank](https://github.com/eliottcassidy2000/math/commit/16f9f48a61ec90aaa7179dbbdd9e55da698564aa): the obstruction's rank here is a nested largest-cell pigeonhole path, with precisely the Legendre factorial valuation at the end.
The maximal denominator is a genuinely jointly attained CRT witness, analogous to simultaneous common-frame gluing, rather than separately feasible prime charts that might fail globally.
