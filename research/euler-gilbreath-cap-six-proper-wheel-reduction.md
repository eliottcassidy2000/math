# The fixed cap-six Euler shadow separates three proper subwheels

Use [the fixed-shadow mod-210 theorem](https://github.com/eliottcassidy2000/math/blob/cf4b7a65ebd8db692d0268d9bc04dc21a45c5bc0/research/gauss-gilbreath-cap-six-depth20-shadow-mod210.md). Dropping the prime 3 really can break its depth-20 conclusion: a positive cap-six lift that passes every named position mod 70 needs depth **21**. This is a synthetic witness, not a prime window. The search also found depth-20 witnesses modulo 30 and 42, but does not establish upper bounds on those two wheels.

The three proper subwheels have exactly 160,556,160 (mod 30), 3,475,809,792 (mod 42), and 7,904,024,850,538 (mod 70) start-residue/word pairs with the fixed parity shadow. These counts use a residue transfer matrix: start with one at each allowed residue, and for each prescribed parity add one transition for every permitted half-gap g to the residue x+2g. Sum the last state vector. A backwards version of the same transfer gives completion counts for sampling retained words; neither count uses a prime-height cutoff. After the sampling step all witness checks are exact.

Rows below give wheel, first binary depth, and (start, half-gaps). The mod-70 tape meets height two at depth 20 and first becomes binary at 21. It fails mod 3, as it must by the mod-210 theorem. The mod-70 distinction identifies an indispensable wheel filter if both 5 and 7 are kept; it does not yet identify the weakest complete wheel.
```json
[[30,20,[29,[1,5,1,3,5,1,5,4,2,3,4,3,3,2,4,3,2,4,5,4,5,1,5,1,5,4,5,1,5,4,2,4,5,6,3,6,1,2,1]]],[42,20,[1,[5,1,3,3,3,3,3,6,2,1,6,5,3,6,6,1,6,6,5,4,5,1,5,1,5,4,5,1,5,4,6,6,5,4,3,2,1,6,5]]],[70,21,[69,[1,5,1,5,5,5,5,2,2,3,6,1,1,2,6,1,6,4,1,2,5,1,5,5,5,6,3,5,1,6,6,2,1,6,1,2,1,6,3]]]]
```
