# Three consecutive starts and their minimum powerful dilation

An exact bridge from [Erdős #367](https://www.erdosproblems.com/367) and [#935](https://www.erdosproblems.com/935) to a bounded-gap variant of [#938](https://www.erdosproblems.com/938). The atlas move is to restore the local obstructions before comparing global measurements.

Write W(m) for the full powerful part, A(m)=m/W(m), P=n(n+1)(n+2), and R=A(n)A(n+1)A(n+2). Let D be the smallest positive integer d such that dn, d(n+1), d(n+2) are all powerful. Then R is squarefree, D=R², and

- W(n)W(n+1)W(n+2)/P = 1/√D;
- W(P)/P = 2^[n even]/√D.

Indeed, valuation exactly one at two sites would require the same odd prime to divide their distance, at most two, or both sites to be 2 mod 4, also impossible. Each prime with valuation one at a site is absent at another, so a common dilator must supply at least two copies of it: one copy is required at the first site but would introduce a singleton at the absent site. The product R² works, and every successful dilator is divisible by it. In P the only possible hidden singleton is 2 when n is even: one even endpoint has valuation one and the other at least two. This proves the parity correction.

Both triple vanishing-ratio assertions are thus equivalent to finiteness, for every fixed d, of *powerful three-term APs with difference d and first term divisible by d*. It suffices to use squares of squarefree d-roots: when D stays bounded one such difference repeats infinitely. In the reverse direction a fixed d bounds D and keeps both ratios ≥1/√d. The condition is not #938 itself, which requires consecutive entries in the ordered powerful list and allows the difference to vary.

Minimal dilation need not preserve that adjacency. At n=11 we have R=11·3·13=429. The open interval (429√11,429√12) has length >1, so the square of an integer strictly between the bounds is a powerful number strictly between the first two terms of the minimal progression. The same obstruction applies whenever R>√(n+1)+√n.

For a fixed gap d, there is an elementary further restriction: once the smallest term is at least d², all three square classes are different. Two terms in one square class have forms b³u²,b³v² with b squarefree and u<v. Their difference is at most 2d and at least b³(2u+1), so the smaller is less than d²/b³. This rules out repeated classes for all sufficiently large entries at fixed gap, but does not control triples of moving distinct classes or settle any of the three problems.
