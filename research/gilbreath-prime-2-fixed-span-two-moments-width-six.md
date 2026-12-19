# All-prime Gilbreath ambiguity survives two gap moments at sharp width six

Extend the [first-moment witness](https://github.com/eliottcassidy2000/math/blob/bcaf7f79f1906f85ba50ae94f68180bb14bdd73c/research/gilbreath-prime-2-fixed-span-first-moment-width-six-family.md). The all-prime rows
    A = (2,3,41,131,137,277)
    B = (2,3,43,127,139,277)
pin the first two consecutive primes and the same final prime. They have identical parity triangles and comparison signs including ties. Their full gap moments of orders 0, 1, **and 2** agree, but their apices are 1 and 3. Both skip primes after 3.

The top change is (0,0,2,−4,2,0). Its forward-gap change is (0,2,−6,6,−2), which annihilates polynomials in the gap index of degree ≤2. In order from row 1 onwards:
    A: (1,38,90,6,140); (37,52,84,134); (15,32,50); (17,18); (1)
    B: (1,40,84,12,138); (39,44,72,126); (5,28,54); (23,26); (3).
All parity matches also follow directly from the even changes. The primes here can be verified by trial division through 16.

## An admissible linear extension

In A let x=41+s, y=131+4s, z=137+4s, w=277+8s; in B replace x,y,z by x+2,y−4,z+2 and keep w. All triangle entries in both families stay affine for s≥0 on the same comparison signs. Through rows 1–5 their slope vectors are (0,1,3,0,4), (1,2,3,4), (1,1,1), (0,0), (0); the t=0 sign tables above continue to hold. Thus apices remain 1 and 3 identically. Equivalently the common sign cell gives apex w−2y−4x+z+13.

For s=210u the seven nonconstant linear forms that must be prime have slopes with no prime factors beyond 2,3,5,7. Their constants are nonzero mod these primes, and at every larger prime at most seven residues of u are forbidden. This family is admissible, so infinitely many such all-prime nonconsecutive pairs follow **conditionally** from Dickson's conjecture. The displayed pair needs no conjecture.

## Minimality and a stronger prefix restriction

At width at most five, fixing the first two primes and the final entry leaves at most two adjustable top coordinates. Fixed first and second gap moments, with fixed endpoints, are equivalent by summation by parts to fixed degree-zero and degree-one top moments. On two distinct indices those two moment equations force every change to vanish. Hence width six is sharp for this specification.

If one additionally pins 5, the parity constraint rules out apices 1 and 3 through width nine in a common signed sheet. Width seven leaves three movable entries, at zero-based indices 3,4,5, and the moment kernel is (h,−2h,h) with h even. The signed apex coefficients on these entries have the parities of binom(6,3), binom(6,4), binom(6,5), namely 0,1,0. Thus the apex change is divisible by four. At width eight all binomial coefficients in row seven are odd, so the zero degree-zero top moment makes the apex change divisible by four as well; at width nine all interior coefficients in row eight are even. Width six or smaller with the longer prefix leaves at most two free entries. These statements are only necessary conditions for longer-prefix witnesses at width ten and above.

This uses the [finite-difference moment packet](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [marked Pascal coefficients](https://github.com/eliottcassidy2000/math/blob/99f299fe1b831176465b743a61edd5ff1fc638ec/research/gauss-gilbreath-signed-apex-mod4-coefficient-fiber-and-pin-budget.md) and [same-address guards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md). No claim about genuine consecutive prime differences is made.
