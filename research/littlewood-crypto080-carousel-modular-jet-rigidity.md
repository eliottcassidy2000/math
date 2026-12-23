# Modular carousel Betti decoding: exact odd-prime erasure and binary rigidity

Ordered session 121/223; pinned crypto-notes manifest 000080-shortened-codes-become-random, manifest only. Independent topology and finite-field calculation. Extends the exact low-jet separation law of 079 and the peer's Rule90/150 binary registers.

Let f_r(X)=t+(2r-1)t^(r-1)X^(r-1)(1+X), X=t+O(t²). Work over F_p[t]. A layer r with p | (2r-1) is an exact eraser: f_r(X)=t for every X. For all other r, its smallest nonlinear degree is 2r-2 with coefficient 2r-1. Thus the outer radix can be read immediately, if visible.

## Odd-prime exact difference law
For nonidentical inputs X,Y=t+O(t²), write d=ord_t(X-Y)>=2. For any positive m,
ord_t(X^m-Y^m)=m+p^v_p(m)(d-1),
by Frobenius followed by the ordinary difference factorization with exponent coprime to p.
The two terms X^(r-1)-Y^(r-1) and X^r-Y^r therefore have unequal orders except possibly when (p^v_p(r-1)-1)(d-1)=1. This equality requires p=2, v_2(r-1)=1,d=2. If p is odd and r is not erased, then
ord_t(f_r(X)-f_r(Y)) = d + 2r - 3 + [p divides r-1].
If p divides r-1 the second power wins, otherwise the first wins. In particular every non-erased layer is injective on these formal inputs.

Consequently mod an odd prime p, a whole word is identifiable EXACTLY up to its first erased layer and everything further inside it. The visible prefix contains precisely the radices before the first r with 2r≡1 mod p. Distinct visible prefixes are distinguished by their smallest nonlinear degree followed by injectivity; identical visible prefixes applied to t are identical. The low-jet weighted prefix law of 079 gains one extra delay for every common radix 1 mod p. The resulting erasure is deterministic, not random.

## Binary full-polynomial rigidity
For p=2 no carousel erases: 2r-1=1. The same low-order injection proof works for even r, and for odd r except the specified tie. Nevertheless f_r is injective on nonconstant binary polynomials of the indicated form for odd r as well. If f_r(X)=f_r(Y), degrees force deg X=deg Y=D (both leading coefficients are 1). If X≠Y, write deg(X-Y)=e<D. For odd r, deg(X^r-Y^r)=(r-1)D+e by the leading term of the difference factorization. For even r-1, deg(X^(r-1)-Y^(r-1)) <= (r-2)D+e, strictly smaller. Consequently cancellation at the top is impossible. So the low-end tie is only a local loss of valuation, not a polynomial collision.

Read the outer radix from the least nonlinear degree and use injection inductively. **The entire mod-2 Betti polynomial determines the entire visible odd-carousel word, without the leading coefficient or an extra vertex count.** This is a binary structural invariant of this restricted family, not a classifier for all tournaments.

Three roots: Rule90 overlapping Sierpinski parity versus named gates, the K4 XOR/tiling microcosm, and Gilbreath's distinction between a parity shadow and the actual boundary magnitude. In this family the full binary polynomial really is sufficient, while a general Gilbreath parity tape is not. The odd-prime exception describes exactly where the observer discards the inner topology.
