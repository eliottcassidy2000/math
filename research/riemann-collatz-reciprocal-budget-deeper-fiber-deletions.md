# A deeper fiber saves another 1/1536 in the logarithmic correction

[Shannon's single-fiber sieve](https://github.com/eliottcassidy2000/math/blob/921070423677c9778279745e799caab855c7b8e1/research/shannon-collatz-critical-prefix-one-inverse-fiber.md) improves the coefficient of log T in the nonrepetition bound to 3/32. The [equal-budget inverse transfers](riemann-principia-collatz-equal-budget-endpoint-transfers.md) delete some of its *canonical* representatives. A fixed depth of just three gives the unconditional improvement **143/1536** in place of 3/32.

Write U for accelerated positive Collatz. For every odd input outside 3Z, its exact one-step fiber has chain x→4x+1, and Shannon's set of least positive 3-free odd representatives has density 9/32. In particular any 3-free input whose first valuation is 1 belongs to this set: a smaller one in the same fiber would have valuation at most −1, since admissible valuations over a given odd successor form one parity class.

Two explicit deletion classes of these representatives are:

- x≡483 mod 512 and x≡1 mod 3. The word (1,7) sends x to the same positive odd endpoint as (7,1) on x−14. Direct certification: at x=483, the endpoint is 17, the rival is 469, both words have total valuation 8, and the affine congruence extends these exact words to their period-512 progressions. The imposed mod-three condition makes both x and x−14 3-free. The density of the deleted class is 1/1536.
- x≡51 mod 256 and x≡1 mod 3. The word (1,3,3) and the rival (2,4,1) send x and x−2 to the same odd endpoint. The base example is 51 and 49 reaching 11; total valuation is 7 so the exact-word seed period is 256. Both are 3-free; the deletion density is 1/768.

The classes are disjoint since they prescribe distinct second valuations. The least positive 3-free odd preimage at depth 3 of any endpoint must first be canonical at depth 1, because replacing the first preimage by a smaller 3-free one preserves the remaining steps. It cannot be in either deleted class: the depth-two collision is still a collision at depth three. Thus its representative set lies in a periodic set of density at most 9/32−1/512.

In any nonrepeating shortcut prefix with T steps, after ignoring the initial odd input and the last three odd inputs, all remaining odd inputs are 3-free and have distinct third odd successors within the prefix. Replace each by its least positive 3-free odd depth-three representative, increasing reciprocal weights without introducing repetitions. The sum of the m largest reciprocal weights of the containing periodic set is at most (9/32−1/512) log m+O(1). Since each actual odd additive term contributes log(1+1/(3x))≤1/(3x), the resulting exact implication is

    log(x_T/x_0) ≤ m log 3 − T log 2 + (143/1536) log T + O(1).

A deficit beating the logarithmic term by an unbounded margin forces repetition, not necessarily arrival at 1. This uses the full named third successor, not a claim about independent one-step siblings.

**Extension.** The r≥3 larger words (1,3,1 repeated r−3 times,3) of the equal-budget pair have disjoint seed classes (first differing late valuation). Requiring x≡1 mod 3 again makes the smaller x−2 available. Class r has density 1/(3·2^(r+5)); taking additional finite classes and increasing the fixed depth accordingly gives any correction coefficient strictly above (9/32−1/1536−1/384)/3 = **427/4608**, with an O(1) constant depending on the chosen finite depth. This is an infimum for this explicit construction, not a claim of sharpness for actual orbits or that the endpoint coefficient has uniform O(1).

## Merging the even lift doubles the deleted classes

The exact-word calculation above is conservative. Following Nemenyi's depth-three deletion, one can require the last valuation only to be *at least* its displayed value. Both rails then reach the same integer after the nominal last halvings; if it is even, they have the same additional halvings until odd. Earlier valuations remain exact. Dropping the final oddness requirement halves the period.

Thus the depth-three class is really x≡307 mod 384; the two-step class is x≡739 mod 768. The latter uses x≡483 mod 256 and x≡1 mod 3, and retains its x−14 rival. Their second valuations are still different, so the improved correction at fixed depth three is **71/768**, from removing density 1/384+1/768. Extending over r≥3, the class densities are now 1/(3·2^(r+4)) and sum to 1/192. Together with the depth-two class, any correction coefficient strictly above **211/2304** is obtained with fixed depth and an O(1) depending on that depth.
