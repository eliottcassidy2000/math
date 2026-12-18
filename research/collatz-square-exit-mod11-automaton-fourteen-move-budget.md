# Fourteen ordinary Collatz moves per square-sum mark

This sharpens the [deferred thirteen-move budget](https://github.com/eliottcassidy2000/math/commit/e3718cf13bde89929935459f5b9ea8567b3472c3). On a positive ordinary Collatz cycle with k odd steps, h halvings, and m marked square-sum odd edges, one has

    k+h ≥ 14m.

On [Banthia's stated inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), fewer than 18.465% of the odd sites of such a cycle can carry the square mark. This is a shape constraint, not a period-only exclusion.

## A three-state calculation on the cheap runs

Notation: a gap word records the halving exponents up to, but not including, the next marked site. Euler's separation says a gap has at least four odd steps and costs at least twelve ordinary moves. The previous thirteen-move budget showed that a length-12 gap must start at exponent 2 and end at a mark of exponent at least 20, so its successor costs at least 27.

Combining the same modulus 4096 with mod 9 and 81 gives:
- The only cost-13 words are (2,1,2,2,1), (6,1,1,1), and F=(4,1,1,1,1). For the first, the terminal marked exponent is at least 18. For either other word it is 4 or at least 22.
- Every cost-14 word starts at exponent 2.
- A cost-15 word starting at exponent 4 must be G=(4,1,1,1,1,1), and ends at exponent 4 or at least 22.

Keep the square-root-squared coordinate t² modulo 11 at marked exponent 4. Its values are in Q={0,1,3,4,5,9}. A 4-to-4 F transition obeys 256 u²=243 t²+1332 and therefore acts as f(z)=4z+4 mod 11; G obeys 512 u²=729 t²+4284 and acts as g(z)=6z+10 mod 11. Along f, the only chain of three square states is 0→4→9 and no chain of four exists. A cost-13 edge with initial exponent 6 and terminal exponent 4 enters a state in {3,5,9}, by 7 u²−10 t²=2 mod 11. From those entry states, at most one f-step can remain in Q, via 3→5. Also g(9)=9 whereas g(5)=7 is not square mod 11.

Consequently a maximal run of 13-gaps has length at most three:
- Length one: its next segment costs ≥15, since that segment starts at exponent 4 or ≥18 (not 2).
- Length three: its following mark cannot have exponent 4, by the f-chain or entry test above. It has exponent ≥22, hence the following segment costs ≥29.
- Length two: a following segment costing ≥16 already pays both deficit moves. Otherwise the follower must cost 15 and start at 4, so it uses G. If it ends at exponent ≥22 the next segment is expensive. If it ends at 4, the entrance from exponent 6 is impossible (g(5)=7); otherwise the two F-gaps have forced the chain 0→4→9, and G leaves it at 9. The next segment can either cost ≥15 or be one lonely 13-gap that ends at exponent ≥22, because another f-step is impossible and cost 14 cannot start at 4.

Charge costs against 14. Pair every 12-gap with its ≥27 follower (surplus ≥11). No 13-run can end immediately before a 12-gap because its next exponent is not 2. Charge a run of one or three to the follower as above. For a run of two with a 15 follower, additionally use the next ≥15 segment, or its solitary 13 plus ≥29 follower. These extra segments cannot be the follower of another run: the segment immediately before the extra group costs 15. They also cannot be the successor in a paired 12 block. Neither an all-13 cycle nor a single 12 loop survives these checks. All unassigned costs are ≥14, proving the budget.

## Exact modular scope

For the cheap-word census use the co-root function from [the thirteen-move note](https://github.com/eliottcassidy2000/math/commit/e3718cf13bde89929935459f5b9ea8567b3472c3). For ordinary costs 12,...,15, enumerate g odd steps from 4 to 7, even initial a≥2 and positive intervening exponents summing to cost−g−a, with the last intervening exponent odd. Check modulus 4096 on even roots and modulus 9 on roots divisible by 3, as is necessary in a cycle. Representatives c=2,4,6,8,10,12,14,16 suffice for that pair of moduli: above exponent 12 the dyadic power is zero, while the three even classes modulo 6 are all represented. The surviving lists, in chronological order, are

    12: 2123
    13: 6111, 21221, 41111
    14: 2125, 21123, 21231
    15: 8111, 21223, 21241, 212211, 411111

For the quoted terminal restrictions, check each relevant word with even c from 2 through 20 at moduli 4096 and 81. The allowed c lists in that range for 21221, 6111, 41111, 411111 are respectively empty, {4}, {4}, {4}. This is a finite test of necessary conditions, and none of the argument needs excluded words to be prime-generating or surviving words to be realized. The exact mod-11 transport is what lets a cheap segment charge a nonadjacent expense without losing the port identity.
