# A first-hit boundary for smaller-source joins on the signed Collatz ascent

Use the shortcut T_sigma(x)=x/2 on even x and (3x+sigma)/2 on odd x, with sigma=+1 or -1. Retain the [one-eighth wedge and cubic address](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) and the [smaller-source receipts](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_bulk_descent_receipts_square_spine_height_code_20261209.md), but replace the tournament carrier by a marked two-branch inverse tree. The [Ferrers row of ternary loss](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md) is the valuation of one shifted coordinate. As with the [Gilbreath staircase](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-NESTED-STAIRCASES.md), the first crossing has a different condition from merely having a plausible endpoint.

## Sharp first side-entry cost

Suppose n≥17 and the first j≥1 sources are odd. Write z=T_sigma^j(n). Follow a legal reverse path from z toward a seed y<n. Call the path a **side entry** if it first differs from the original reverse rail before getting back to n. Equivalently its first inverse-even step is after s<j inverse-odd steps. This excludes receipts obtained by going back through the marked n first.

There is no side entry with fewer than j+4 inverse-odd steps, regardless of the number of inverse-even steps. With exactly j+4 odd steps, a side entry exists **if and only if**
```
sigma=+1: n ≡ 40 (mod 81);
sigma=-1: n ≡ 41 (mod 81).
```
The unique such reverse word is O^(j−1) E E O^5. The witness y=(64n−49 sigma)/81 shares the first successor, T_sigma(n), after the smaller seed takes seven steps (five odd and two even). Thus e.g. n=607 has the smaller seed 479 joining at 911. This happens before the three-odd ascent is over, but it is not forced on every residue class. Seed 41 on the minus rail similarly meets 33 at 61.

**Proof.** Put u=x+sigma. The two reverse operators in this shifted coordinate are O:u→2u/3 and E:u→2u−sigma; O is legal exactly when 3 divides u, with its parity automatic. The original retreat through j marked edges multiplies u by (2/3)^j. At first deviation, u is a multiple of three, so one E moves off the divisible class and forces another E before any further O. If no further O occurs, the path has stopped on an increasing inverse-even tail above n.

At odd count o≤j+4, deleting any extra E and postponing the retained E to the end gives a lower bound for the final shifted coordinate. To justify deletion, the pure O floor along any such modified prefix is at least (2/3)^4(n+sigma)>1; E is increasing relative to the identity there. To justify postponement, O then E is smaller than E then O on the plus rail; on the minus rail, use the lower bound 2u, which commutes with O. Thus at o≤j+3 any detour with two E has final u at least 4(2/3)^3(n+sigma)−3≥n+sigma. With at least three E and o≤j+4 the floor is 8(2/3)^4(n+sigma)−7≥n+sigma. On the minus rail the same floors hold with the constants −3 and −7 omitted, so they also cover n=17. This leaves exactly two consecutive E at o=j+4. At the deviation r=j−s steps from the seed, its input has shifted coordinate 3^r(n+sigma)/2^r. If r≥2, two E leave valuation exactly one (the subtraction is 3 sigma), too short to support the required r+4 O. For r=1 the five O are legal exactly when 81 divides 2(n+sigma)−sigma. Direct evaluation gives the displayed y and it is positive and smaller. The five odd steps from y followed by two even steps actually reach the first successor of n.

## Late joins: the sharp even-run cost in the single-run model

For any prescribed r≤j, consider a detour from the r-th point of the ascent with one consecutive run of e inverse-even steps followed by inverse-odd steps. Assume 3 does not divide n+sigma. After the even run the shifted coordinate is
```
A = 2^e 3^r (n+sigma)/2^r − sigma(2^e−1).
```
If it takes at most r subsequent O, the final height is no smaller than n: deleting all E leaves at least the original height. Thus a viable join needs v3(A)>r. Unless v3(2^e−1)=r, the two terms have unequal valuation and v3(A)≤r. For odd e the valuation of 2^e−1 is zero; for even e it is 1+v3(e/2) (expand powers of 4=1+3). Consequently the minimum e for a late one-run entry at depth r is exactly **2·3^(r−1)**, taking values 2, 6, 18, … .

For sufficiency take this minimal e and let h be the least positive integer such that 2^e (2/3)^h<1. Require A ≡0 mod 3^(r+h). After division by 3^r this is one invertible congruence on n+sigma mod 3^h, whose residue is nonzero mod 3. Combine it with n+sigma≡0 mod 2^j by CRT. The reverse word E^e O^(r+h) then has legal branches, and its final shifted height is
```
2^e (2/3)^h (n+sigma) − sigma(2/3)^(r+h)(2^e−1).
```
It is positive and smaller for all sufficiently large members of the progression. The forward word is O^(r+h) E^e. Except finitely many seeds it first meets the marked rail at that r-th point: if an earlier point of the original prefix occurs, its deterministic continuation reaches the target early. The final halving segment is strictly above the target until its last step. An early occurrence of the target in the odd segment would force (3/2)^d(z+sigma)=2^e z+sigma for one of finitely many d between 1 and r+h, each with nonzero linear coefficient, hence at most finitely many exceptions. Here z denotes the chosen r-th point.

On the plus side, examples (r,e; n,y,meeting) are (1,2; 607,479,911) and (2,6; 298935,221183,672605). The second witness takes thirteen odd and six even steps. On the minus side a depth-two example is (2,6; 1118241,827393,2516041). The minimum e is for one even run only. Multiple even runs may find cheaper or more numerous deep joins.

## Keeping the physical table rail

For the unshortened signed map, label positive magnitudes by table sizes 4n+sigma and let modulus 1 be the shared zero drawing. Every nonzero vertex still has one outgoing edge and owns one distinct size. The odd shortcut receipts contract the mandatory odd-then-even pair of the unshortened graph; lift them back to the physical rail by restoring its intermediate table. The two-rail construction [already proves the exact aligned overlap](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-two-table-rails-exact-overlap-and-delayed-seams.md): neighboring sizes have only a trivial common ring quotient but share the unwrapped wedge cells ab≤(min(m,m')−1)/2. The true plus cycle 1→4→2→1 uses plus sizes 5,17,9; sizes 3,15,7 give its reflected addresses, while the minus rail begins 3→7, 7→3, 11→31, 15→7. One must distinguish reflected labels from assigning the same table twice. The new information to paint on the overlap is the carry A, keeping both the first deviation and its legal continuation.

An independent integer replay checked 9891 triples (sign, seed, ascent prefix) for odd seeds 17≤n<5000, prefixes through seven, all legal reverse paths with at most three E and j+4 O, and obtained the stated classification.

This gives infinite guarded families of exact side joins and a sharp obstruction to an early join at low odd cost. It does not force an eligible crossing for every integer, nor rule out another cycle or escape.
