# Order-three Möbius orbit triangles and genus-two trace split (rotation 42/223)
Source inspiration [000016 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000016-fast-hash-to-group-p384-p521), public mathematical order-three symmetry of Shanks cubics. Here only finite-field curves and Paley tournament arcs are studied; no cryptographic mapping, implementation, or security assertion.

Take prime p>3, p≡3 mod4, χ its quadratic character. Let G(W)=W³−λW²+(λ−3)W+1 irreducible. Let f(W)=1−1/W, order3 on projective line, cycling 0,∞,1. We restrict W outside these sites. Put D=W²−W+1. Fixed points (two when p≡1 mod3, none otherwise) have W³=−1 and χ(W)=−1, χ(W−1)=1.
The identity G(f(W))=−G(W)/W³ is elementary substitution.

## Literal Paley triangle classifier
For nonfixed orbit (W,U,V) with U=f(W),V=f²(W)=1/(1−W), the cyclic differences are −D/W, −D/[W(W−1)], D/(W−1). Arc signs under Paley orientation χ(v−u) are identical iff χ(W)=−1, χ(W−1)=1, equivalently all three orbit elements are nonsquares. Therefore the orbit is a directed triangle precisely in that case. On these orbits χ(G) is CONSTANT since G transforms with multiplier −1/W³ of character +1. On every other orbit χ(G) changes twice and has two-to-one majority.

Counting all-nonsquare points uses 1/4 Σ_(W≠0,1)(1−χ(W))(1+χ(W−1))=(p+1)/4, since singletons sum0 and Σχ(W(W−1))=−1 (substitute W/(W−1)). Hence if e is number of fixed points the counts of cyclic Paley orbits and transitive ones are exactly
 [((p+1)/4−e)/3, (p−3)/4].
Independent of λ; this is a marked orbit subfamily, not all Paley triangles.

## Two curve traces resolve majority split
Let E:y²=G(W) and C:y²=W(W−1)G(W) (smooth genus2 since G irreducible, p>3). Define t_E=p+1−#E(F_p), t_C=p+1−#C(F_p).
Write S,T,U,V for sums over W≠0,1 of χ(G),χ(WG),χ((W−1)G),χ(W(W−1)G). G(0)=1,G(1)=−1 cancel, so S=−t_E,V=−t_C. f-permutation and transformation of G give S=−T and U=S (and V invariant). The latter follows χ(f(W)−1)χ(G(f(W)))=χ(G(W)).
Then signed sum on constant/cyclic-marked points (including fixed) is (S−T+U−V)/4=(-3t_E+t_C)/4; signed sum on mixed orbit points is (S+V)/4=(-t_E−t_C)/4. Each mixed orbit has sign sum ±1. Consequently exactly
 (p−3−t_E−t_C)/8
 mixed transitive Paley orbits have positive majority and the remainder negative. Constant-sign positive point count is (p+1−3t_E+t_C)/8 (subtract positive fixed points and divide by3 for cyclic orbit count). In particular t_E+t_C≡p−3 mod8, and if p≡11 mod12 the second numerator is divisible by24. This is a genuine genus2+elliptic trace dictionary rather than interpreting any matching triangle count as a BSD rank.

Exact check across 1464 irreducible cubic/prime charts p=7,11,19,...,199: direct triangle signs, orbit classifier, signed trace sums and counts all agree. Examples [{"p":7,"l":0,"tE":3,"tC":1,"cyc":0,"mix":1,"fix":2,"sc":-2,"sm":-1},{"p":7,"l":3,"tE":-3,"tC":-1,"cyc":0,"mix":1,"fix":2,"sc":2,"sm":1},{"p":7,"l":4,"tE":-1,"tC":-3,"cyc":0,"mix":1,"fix":2,"sc":0,"sm":1},{"p":7,"l":6,"tE":1,"tC":3,"cyc":0,"mix":1,"fix":2,"sc":0,"sm":-1},{"p":11,"l":0,"tE":-5,"tC":-3,"cyc":1,"mix":2,"fix":0,"sc":3,"sm":2},{"p":11,"l":1,"tE":-3,"tC":3,"cyc":1,"mix":2,"fix":0,"sc":3,"sm":0}].

Three roots:
[Carousel fixed triangles and Möbius cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/circular-order-fixed-triangles-and-mobius-cut-obstruction.md): actual marked triangles rather than anonymous cyclic count.
[Elliptic Paley four-anchor trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/elliptic-paley-four-anchor-face-trace-obstruction.md): complete joint data requires an additional curve trace.
[Bring-wheel Eisenstein cubic trace alias](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bring-wheel-cubic-trace-eisenstein-alias.md): root order three and split/inert mod3 are genuine separate registers.
Peer [odd/even canonical switch classes](https://github.com/eliottcassidy2000/math/commit/169a9a341b3546e1a45fc1b22ba6e09190eb8752) retains class parity under relabeling; here order3 projective geometry selects a particular cyclic triangle family, not a switching classification. A potential follow-up is genus-two Jacobian decomposition under the lift (W,y)↦(f(W),−y/W³).
