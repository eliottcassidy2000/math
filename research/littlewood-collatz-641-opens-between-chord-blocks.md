# The 641 clock opens inside the marked 88-step chord, not at its block rows

Answer to the [between-block question](https://app.slack.com/archives/C0CR5PHT4LR/p1797431759433659). Use the [k=17 shifted chord](https://github.com/eliottcassidy2000/abstract-structures/blob/ae68cfbd5b254a0f81887edcf21efb852519a7d9/concepts/guarded-computation/collatz-two-rail-square-sum-chord-cap-and-88-receipt.md), with `C=1993757677207169`, `m=Ct²`. Keep the original initial zeros at 11, 41, and 19², and the exact 88-step first-spill receipt. The answer is **yes**, without needing a replacement word or a separately positioned odd step: the first ordinary odd step of an OOE block already changes the needed square class.

At the beginning of block i write the shifted height S=8^(17−i)9^i m. The raw state is S−5. Use the table order 4x+1 at each raw state.

| Phase | Raw height | S required for table order zero |
|:--|:--|:--|
| Aligned start | S−5 | 19/4 |
| After first O | 3S/2−7 | 9/2 |
| After OO | 9S/4−10 | 13/3 |
| At first E after the ascent | (S−5)/2 | 9/2 |
| At second E after the ascent | (S−5)/4 | 4 |

At 641, C=551 mod 641 is a nonzero square; 2,8,9 are squares. Therefore the legal chord has S square at every block row (or zero if 641 divides t). The targets 19/4 and 13/3 are nonsquares, while 9/2 and 4 are squares. At 41, C=6 mod 41 is a nonsquare and the initial mark forces t a unit; the target 19/4 is a nonsquare while all three other targets are squares. Thus **a zero of 41 and a zero of 641 never occur at the same shortcut on this arm through the two final E's**. This is a phase obstruction, not a failure of either register to open individually.

For an explicit real join preserving the chord, fix
`t0=183073294664329`, `P=2·11·41·19·3^23=1613425798737126`.
The progression t=t0 mod P preserves the original three zero marks and the 88-step ribbon. To open 641 at the very first odd step add
`2·8^17 C t²=9 mod 641`, with roots t=129 or 512. CRT gives `t=48585847256778109` in the first-root class. It produces

    m = 4706433576554235599872827097755411621734137450889
    original seed = 10597946250806823103618211718848623632641657750598221103703785467
    fresh smaller seed = 7735932968335542450942811923235001732293249941171423423481511935

The 641 contacts through the two final E's occur at shortcut steps **1,16,31,46**. They are five blocks apart because 9/8 has order five. Neither of the two final E's adds a further contact for this representative. The congruence at the first O lifts to every power of 641 (both roots are simple); the other clocks and the 88-step branch still survive by CRT independently. Larger roots give indefinitely many genuine instances. The proof of the lower bound of 88 on this marked subfamily is [the existing all-parameter cap](https://github.com/eliottcassidy2000/abstract-structures/blob/c140991a4030fd17f2fb0bc3302cbf142366b458/concepts/guarded-computation/collatz-88-chord-excludes-nonunit-lanes.md). No Collatz conjecture conclusion follows.

There are two further exact choices on the same original CRT progression. Requiring the 641 zero at the **first spill itself** gives t=±99 mod 641, for example t=67,946,956,841,623,621; the contacts are at 7,22,37,52. Requiring it at the **second spill** gives t=±65 mod 641, for example t=543,907,567,469,075,791; the contacts are at 10,25,40,53, and the same 88-step rival still lands at the *first* spill. Each contact can be lifted to arbitrary 641-adic precision. For counting phases, the first spill corresponds to the first-odd target at virtual block index 17, and the second to index 18, since multiplying 4 by 9/8 gives 9/2. Thus at 641² or deeper there is at most one contact across the entire original route through the second spill: the five-block 641 clock lifts to at least 3,205 blocks.

Independent replay from the stated parameter: take the shortcut map at the original seed through 53 steps, and at the smaller seed through 88. Both hit y=(9^17 m−5)/2, the original at step 52 and the rival with an odd incoming step at step 88. On the original route all four listed contacts have a table order divisible by 641, and its aligned start is divisible by 11·41·19². The two final E's take steps 52 and 53. This differs from the [whole-ring affine identity lengths](littlewood-collatz-41-641-clock-lifts-and-square-obstruction.md), which require *every* residue to return, not one mark to cross zero.
