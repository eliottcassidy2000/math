# Late free turns must occupy 1,311 physical depth blocks

The [doubled depth cut](https://github.com/eliottcassidy2000/math/blob/728fe3154dc71eea9aa8d7c46c57c4ca4dc9076f/research/gilbreath-prime2-stride-doubles-terminal-corner-depth-cut.md) forces many late free turns. The [flat endpoint matrix](https://github.com/eliottcassidy2000/math/blob/d1a5f9c58a054ce21517a577a596021492482398/research/gilbreath-prime2-flat-joint-pascal-mask-and-rank-veto.md) suggests a different way to group them: in one physical degree block, the actual route cannot visit many different high origins. This yields a **spread constraint**. Under the same actual-prime anchor and published finite gap cap, free turns must occupy at least **1,311 distinct blocks** of 16,384 consecutive degrees after the doubled cut. A long densely turning segment cannot substitute for those occupied blocks.

## Retain the actual corner origins

Use P=8192, Q=2P, K=2048. By [the cancellation at an odd turn](https://github.com/eliottcassidy2000/math/blob/2751085811834ad3d46eb107cf9738a0c8a1f2b2/research/gilbreath-prime2-pascal-turn-cancellation-deep-terminal-collar.md), represent each free turn at age m by its single ordinary Pascal term with D=m−1 and c=−L_m−1 in the source coordinate. A fixed change of physical column origin only adds the same constant to all c. If the ribbon selector is XOR rather than pure, reduce every D by P for its initial difference. The K stride differences subtract QK in either case. Call the resulting degree E; negative E is killed. Group surviving free corners by the block index d=floor(E/Q).

On such a block the ages m span at most Q consecutive integers. The actual left endpoint L_m is monotone and changes by at most one per step. So c spans at most Q consecutive integers as well, and floor(c/Q) takes at most **two consecutive values**. This uses the marked causal path, not independent choices of addresses for different corners.

## Rank at most two or three per occupied block

Apply the flat high and low Newton transforms. For an ordinary corner the exact entry is binom(c,E−Qt−u) modulo two. Applying the common low filter still used to remove ternary denominators just adds this expression for u,u+1,u+2. Keep columns 0≤u≤P−3, so all three are physical. Write E=Qd+e and c=Qs+a, with 0≤e,a<Q. For each of the three reads, the low subtraction borrows at most one. Lucas therefore gives only these two possible high row vectors:
```
t ↦ binom(s,d−t),     t ↦ binom(s,d−1−t).
```
For a block whose origins have just one high value s, the rank is at most two. If the origins cross a high seam and have s or s+1, Pascal expands both extra row vectors into the span of
```
t ↦ binom(s,d−t−j),    j=0,1,2.
```
This is valid for negative s and for ragged row ranges. Thus a high-origin crossing costs at most one extra direction for the **whole block**, regardless of the number of turns or clusters inside it.

The projected rank is at least 6144. As in the prior collar tariff, nonfree corners and odd-run exterior terms cost at most 3·735+4. Dropping the two low boundary columns loses at most two. So the free-corner matrix on retained columns must supply rank at least 3933. If B is the count of occupied blocks and X≤B counts the blocks with a high-origin crossing, this proves
```
2B+X ≥ 3933,   hence B≥1311.
```
Without such crossings the required number rises to 1967 blocks. The argument works on the selected physical pure or XOR ribbon. It does not claim that the actual primes cannot realize the resulting spread.
