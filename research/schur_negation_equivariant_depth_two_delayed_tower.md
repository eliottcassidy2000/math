# A one-digit doubling delay restores sign-preserving Schur packing

Let p≡1 mod 3 be an odd prime, h=ord_p(2)=(p−1)/2 odd, and v_p(2^h−1)=2. For every t≥1 put W=1+p(t−1). A Schur packing invariant under negation in the nonzero doubling-orbit classes modulo p^t has exact optimum **2 floor(W/3) triples**. In particular this applies to 3511. The cost versus the unrestricted optimum floor(2W/3) is zero except when W≡2 mod 3, when it is one triple. Immediate growth is the opposite regime: [the sign-quotient obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/44a160e41d13a37813ea0489c89c1679c626ae03) can make the cost grow with depth.

## Two local templates

Use the [sign-quotient dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/69dd70b105a29dce21b6e6eabfefd511690d9d99): a triple of distinct sign classes with a literal signed Schur relation yields two disjoint triples in the original quotient. Every invariant packing arises in pairs this way. There are W sign classes, so the stated upper bound is immediate.

The [archived index-two phase coordinate](https://github.com/eliottcassidy2000/abstract-structures/blob/e3a0606911ec13af8e59903cb9fe0a7828b433f6/matrix-tournament/schur-short-route-index-two-reserve-towers.md) becomes particularly simple after quotienting by negation. At additive order p there is just one sign class. At every higher order p^j, there are p classes, represented in the unit parameter by R_x=1+px, 0≤x<p. Indeed reduction to p² is bijective on orbit classes at all such levels by the order lift, and ⟨−1,2⟩ maps bijectively to the units modulo p at depth two. Thus fixing the leading representative 1 gives exactly one class for every phase x.

First, any three consecutive phases inside one level form a triple by R_x+R_(x+2)=2R_(x+1). Second, any two consecutive phases in an upper level can absorb **any** phase y at the level immediately below it: take the upper representatives
```
A=1+px,     B=1+p(x+1)+p²y.
```
They have distinct phases at depth two and B−A=p(1+py), exactly the embedding of lower phase y into the upper modulus. At level one use y=0. In contrast, a lower term two or more levels down is zero mod p², so any such cross-level relation repeats a sign class upstairs. This is why adjacent phases, rather than an antipodal pair or a long-range strip, matter here.

## Three-layer schedule

In a group of three successive levels, reserve phase 0 on the bottom level, and phases 0,1,2,3 in each of the two upper levels. The other phases can all be tiled internally: the leftover interval lengths are divisible by three because p≡1 mod 3, and the bottom level has either p phases or one. Use the middle pair (0,1) to absorb bottom phase 0. Take the top pairs (0,1) and (2,3) to absorb middle phases 2 and 3, respectively. These three relations use all nine reserves exactly once. Group levels from the bottom in threes; each of the last zero, one or two levels leaves just one internally reserved phase. Thus at most W mod 3 sign classes are left, attaining the upper bound.

At 3511, the classical [Crandall–Dilcher–Pomerance computation](https://www.reed.edu/physics/faculty/crandall/papers/S0025-5718-97-00791-6.pdf) gives the Wieferich context. Direct modular powering checks ord(2)=1755: the powers at exponents 585,351,135 are 756,1578,88 modulo p, while 2^1755 is 1+1781p² mod p³. The indexed unrestricted optimum is [floor(2W/3)](https://github.com/eliottcassidy2000/abstract-structures/blob/e3a0606911ec13af8e59903cb9fe0a7828b433f6/matrix-tournament/schur-short-route-index-two-reserve-towers.md). An exact phase replay checked disjointness, literal adjacent relations and the sign-quotient counts at t=1,…,9: 0,1170,2341,3511,4681,5852,7022,8192,9363. Double these to count the original equivariant triples.
