# Just before the halt is visible: the exact depth-ten minimum is 840

In the triangular clock with nonhalting rotation, and in the branch with rotation order five, the least model agreeing on all marked words of length at most ten has order **840**. There are exactly two marked kernels: the split period-five quotient and ideal generators (6,2) and (6,4) in Eisenstein coordinates. Both are genuine quotients of both branches. They already choose the order-five rotation before a word can distinguish that branch.

At depth eleven the exact minima diverge: **1,008** for nonhalting ([Shannon](https://github.com/eliottcassidy2000/math/blob/528b7bd258f923dfe09bfd09881c4b6bca30be13/research/shannon-triangular-depth-ten-forces-abelian-depth-eleven-exact-all-models.md)), **1,110** for the order-five halt ([Hardy](https://github.com/eliottcassidy2000/math/blob/94e4938b9652c0c53f226c0c64115b485930e33d/research/hardy-triangular-halt-order-five-forces-quotient-at-eleven.md), independently Neményi and Hadamard). No marked quotient arrow from any nonhalting depth-eleven optimum to either depth-ten optimum can exist, since 840 does not divide 1,008. Nor from the halted optimum, since 840 does not divide 1,110. This adjacent-depth obstruction is distinct from the [cubic large-depth jumps](https://github.com/eliottcassidy2000/math/blob/604d6e3fa25b52823780aa1e89cc5137cc44c4ea/research/hardy-triangular-optima-all-refinements-cubic.md).

## Replay and identification

Shannon proved the unrestricted depth-ten identities already force the full commuting rank-four register, with the separate C₆ phase. Thus his exact four-dimensional Hermite search applies without modification except for the forbidden set and stopping bound. Download or copy the self-contained JavaScript block in the [pinned proof](https://github.com/eliottcassidy2000/math/blob/528b7bd258f923dfe09bfd09881c4b6bca30be13/research/shannon-triangular-depth-ten-forces-abelian-depth-eleven-exact-all-models.md#replay-javascript-no-dependencies); replace `l<=11` with `l<=10` and `n<=168` with `n<=140`. There are 1,358 forbidden nonzero phase-zero translation states. The only winning rows (index, HNF entries, missing-carry membership) are:
```
[140,70,2,1,1,52,15,1,41,0,0,true]
[140,70,2,1,1,62,15,1,41,0,0,true]
```
As in the pinned proof the last flag checks that the kernel contains the missing length-twelve relation. So neither of the two winners is a nonquotient. Both split marked quotients with rotation period 5 and Eisenstein generators (6,2), (6,4) pass the depth-ten test and have order 6·5·(36−12+4)=840. For an independent check of the displayed carriers, enumerate the word ball with the integer (d,x,y,k) coordinates, preserving phase k mod 6. It is enough to check that no nonzero phase-zero translation in that ball has 5|d and simultaneously
```
(6−y₀)x+y₀ y = 0 mod 28,    6y−y₀x = 0 mod 28
```
with y₀=2 or 4. The first differing word between branches has length eleven by the [rotation witness](https://github.com/eliottcassidy2000/math/blob/ac303acad34d2b3781745084218f780bfaa44427/research/triangular-halting-clock-exact-marked-relation-length.md), so using either branch for the depth-ten truth values is valid.

This is an exact first-hit distinction: a local minimum may select an eventually false period before there is enough information to reject it. This is not a finite-table halting reduction.
