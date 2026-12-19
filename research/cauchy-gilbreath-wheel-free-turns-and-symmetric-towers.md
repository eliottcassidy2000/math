# The 18,540,463 wheel block: two free turns, a false loop, and the symmetric-group analogy

The [original wheel-front calculation](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md) gives a genuine consecutive-prime block in which prepending 18,540,463 increases the missing odd positions coprime to 3 from two to six. The height-three winning source pays zero. Here the same source is traced forward using the next actual prime at either end, not additional wheel-admissible pseudo-primes.

| Depth | Leftmost prime | Rightmost prime | Holes | Apex | Payment on continuing the original winner |
|---:|---:|---:|---:|---:|---:|
| 5 | 18540479 | 18540503 | 2 | 3 | — |
| 6 | 18540463 | 18540503 | 6 | 3 | 0 |
| 7 | 18540463 | 18540521 | 11 | 3 | 0 |
| 8 | 18540437 | 18540521 | 19 | 2 | 1 |
| 9 | 18540433 | 18540521 | 19 | 2 | 0 |
| 10 | 18540427 | 18540521 | 20 | 2 | 0 |
| 11 | 18540383 | 18540521 | 34 | 2 | 0 |
| 12 | 18540377 | 18540521 | 35 | 2 | 0 |
| 13 | 18540343 | 18540521 | 45 | 2 | 0 |
| 14 | 18540341 | 18540521 | 45 | 2 | original winner lost |

At every depth 6 through 12, the other immediate prime extension fails to retain the marked winner above 1. At depth 13, extending right gives height 1. Extending left gives parents (4,2): the child stays 2 but the winning parent is now the sibling of the old block. Backtracking larger parents confirms the source actually changes, from half-gap 5 between 18,540,481 and 18,540,491 to half-gap 22 between 18,540,383 and 18,540,427. This is two distinct failures of the projected loop: added holes need not spend height, and unchanged height need not mean unchanged winner.

## Exact marked update and a collision with identical next input

Keep both outer boundary columns L and R of the finite difference triangle, including the current apex. If a new half-gap y is added on the left, set c_0=y and c_(i+1)=|c_i-L_i| for i=0,...,d, where d is the old depth. Then c_d is the new sibling reading, c_(d+1) is the new apex, the new left column is (c_0,...,c_(d+1)), and the old right column only acquires the new apex at its end. Swap sides for a right extension. This follows by applying each new cell's two-parent rule on the seam to the retained old triangle. Both boundary columns plus a named-winner bit suffice to propagate the old winner (it survives iff its apex exceeds c_d). There is no need to keep the whole triangle for that future calculation.

Two blocks in the table have the same apex 3 and same leftmost prime 18,540,463. In both cases the next left prime is **the same** 18,540,437, so the input is the same side and half-gap y=13. At depth 6 its sibling is 2, so the child becomes 1. After the free right move, the same left input gives sibling 1 and child 2. Thus equality of apex does not even define a well-defined marked transition with the next input held fixed. The opposite boundary can change the consequences of the next move.

## What genuinely transfers from the group tower

For all symmetric groups except S2 and S6, the natural conjugation map is an isomorphism (the trivial S1 also stabilizes). At S2=C2, conjugation has a kernel: Aut(S2)=1. At S6 the map is injective and has image of index two, so it *adds* an outer symmetry instead of collapsing the group. An outer automorphism does not respect the natural marked six-point action: it exchanges the classes of single transpositions and products of three disjoint transpositions. Equivalently keeping the conjugacy class of the natural point stabilizer excludes the outer action: preserving that class induces a relabeling of the six cosets, and faithfulness makes the original automorphism conjugation by that relabeling. See [Wilson, §2.4.2](https://cjhb.site/Files.php/Books/Book%20Series/GTM/GTM251.The.Finite.Simple.Groups%2C.Robert.A..Wilson.9781848009875.pdf#page=34) and [Gillespie–Ó Catháin–Praeger](https://link.springer.com/article/10.1007/s11786-018-0382-0).

Even S6 is not a nontrivial cycle. Put H=Aut(S6). Restriction to the characteristic A6 is injective because the centralizer of A6 in S6 is trivial. Both H and Aut(A6) have order 1440, hence H identifies with Aut(A6). The embedded A6 is characteristic in H (it is perfect with abelian quotient of order four). Its centralizer in H is trivial, since an automorphism of A6 centralizing every inner automorphism fixes each element. Any automorphism of H restricts on A6 to an element of H itself, and restriction is injective by the same centralizer argument. Thus H is complete. The two exceptions are transients with opposite mechanisms, not a 6→2 group step; cf. [the prior Collatz-versus-tower archive](https://github.com/eliottcassidy2000/math/blob/808313f460fe042c4034f823728ae1cb41a3b3be/research/cauchy-automorphism-rank-two-first-prime-escape.md).

What carries over is **the distinction between a marked state and a coarse report**. A symmetric-group fixed point is equality of full groups via a specified map. The wheel's apparent loops at 3 or 2 are equality of an output number only. Keeping the actions or the boundary data exposes distinctions that either coarse report hides. This is an analogy and a finite consecutive-prime certificate, not an equivalence of the two conjectures.

## Replay

Enumerate the primes in the closed local interval by trial division up to the integer square root, check each successive extension against its nearest prime in that direction, and fold exact half-gaps by absolute differences. The beginning and end of the depth-14 block are 18,540,341 and 18,540,521; to test the other exits also include the next right prime 18,540,539. The old continuation starts with the seven primes at offsets (0,2,12,14,18,20,24) from 18,540,479. Holes are counted as unlisted odd integers coprime to 3 between the endpoints.
