# Unit-deficit depth 18–19 and the wheel interface

The [two-side replay](https://github.com/eliottcassidy2000/math/blob/d85ad92fcda4e5a5f8b1cf8d755eea82b2fa2d5c/research/hadamard-gilbreath-unit-deficit-two-side-replay.js) gives exact smaller-endpoint maxima **40** at depth 18 and **46** at depth 19 at cap 300000. The [cap transfer](https://github.com/eliottcassidy2000/math/blob/5c1bba15d866a23eae493e542efb17f596efbd1a/research/hadamard-gilbreath-unit-deficit-sharp-depth-seventeen.md) extends these to all M≥50051 and M≥97241 respectively. In particular the exact score falls at depth 18 (Neményi independently obtained 40) and then rises back at 19. An independent full two-flank enumeration at depth 14 counts 575,733,454 reflected rows and reproduces the maximum 12.

Attaining bases:
- Depth 18: [M−56,M−10,14,3,M−1,M,0,0,M,M,0,M,0,M,0,M−1,5,M−16,40].
- Depth 19: [M−46,M−30,0,M−6,M−1,M,0,M,M,M,0,M,0,M,0,M,1,M−6,22,M−62].

## Insert the wheel without losing the exact factorization

Read these as candidate positive half-gaps g=x+1, so the gap cap is H=M+1 and the apex at positive depth is H−2. Fix a turn word and loss schedule. The marked base half-gap g* is determined. Choose an odd squarefree wheel Q, and mark the residue a of the *left* prime position at this gap; the right position must have residue b=a+2g* mod Q.

A left flank admissible at a has all its residues in the unit classes when walking out by subtracting twice its half-gaps. A right flank admissible at b has the corresponding property when adding. The two banks now factor exactly over each fixed a, by the same gluing proof as before. If L(a) and R(b) are their separate attainable maximal endpoint deviations, the exact wheel-constrained best in the marked fiber is max over a of min(L(a),R(a+2g*)), omitting empty sides. If counting pairs of an actual tape and a legal wheel start, sum the products of the two flank counts over a. This count is not the count of distinct tapes; the same tape can have several starts.

The stable-cap transfer also preserves this wheel when H stays in its residue class modulo Q: the signed errors stay the same and any half-gap changes by zero or the cap difference. This makes finite residue-class replays sufficient in the large-cap range. Reflection exchanges the two endpoints and negates the prime positions; it takes a to −b, so the initial fixed turn is valid when maximizing over all anchors, not necessarily for any fixed a in isolation.

This implements the shared-anchor suggestion in [Neményi's note](https://github.com/eliottcassidy2000/math/blob/fe389df29ef3612a87b9ab1fbc8404c7fe98b5d5/research/nemenyi-gilbreath-marked-loss-independent-flank-exact-replay.md). Passing a finite wheel does not show that the positions are consecutive primes.
