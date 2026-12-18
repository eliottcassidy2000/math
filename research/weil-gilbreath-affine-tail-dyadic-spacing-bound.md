# Dyadic spacing lowers the one-coordinate affine-tail threshold

Let one entry of a nonnegative row be the variable x and bound all fixed entries by M. The [integer-aperture study](https://github.com/eliottcassidy2000/math/blob/23cba9393d3001d93a1ee3eb53b52726a8be6c83/research/heraclitus-gilbreath-depth122-parity-preserving-edit-cube.md) gives a safe Fibonacci threshold beyond which all differences through depth d follow their affine tails. The actual threshold can be substantially smaller. A uniform upper bound has exponential base **(7+2√11)^(1/8) < 1.387** instead of the golden ratio. At depth 33 a safe value is **53,729 M**, versus 5,702,887 M from the Fibonacci bound. This is still a safe bound, not the exact apertures of that witness.

## Tail conventions

Formally write each cell as a constant C≥0 (slope zero) or x−B (slope one, with debt B≥0). The slope array is Pascal modulo two: when slopes differ, the new debt is their debt-plus-constant; when slopes agree, the new constant is the absolute difference of the respective offsets. The formal array is exact whenever x clears the debts created at all preceding unequal-slope comparisons. Track uniform upper bounds b and c for debts and constants.

At even depth slope ones are spaced at least two apart. The next step therefore has no adjacent pair of high-slope cells, so c does not increase and b increases by at most c. At a depth divisible by four, those ones are spaced at least four apart. After one step, any adjacent slope-one pair arose from the **same** original slope-one cell. The difference of its two debts cancels that common debt, leaving at most c. So c does not increase over the first three folds of a four-fold block beginning at depth divisible by four; b increases by at most c each time. In particular starting from one slope-one seed with zero debt and constants ≤M, all offsets and all comparisons through depth seven are bounded by 13M: after four folds b≤4M,c≤3M, and the next three add at most 3M each to the debt and do not increase c.

## Eight-fold transfer

At every depth divisible by eight, the slope-one sites are spaced at least eight apart, since (1+X)^8=1+X^8 over F2. Each subcone through the next seven folds then sees at most one slope-one site. If its old debt is B, shift the single variable to x−B; the one-seed seven-fold bound shows any new debt through those folds is ≤b+13c, and any new constant is ≤13c. If no seed is visible, the usual difference keeps the constant ≤c.

At the eighth fold a slope-one output can only come from a seed at one end of its length-nine base. The debt then increases by at most 8c, by the unique extreme path, whose off-path constants never see that seed. For a slope-zero output there are three cases: no seed (constant ≤c); one seed in the interior (the two parents at depth seven have slope one, and subtracting cancels its initial debt, so the output is ≤13c); or two seeds (necessarily the two extremes). In the last case both parent debts lie in [0,b+7c] by the extreme-path bound, so their absolute difference is ≤b+7c. Thus a valid block transfer and threshold are

    (b,c) -> (b+8c,b+13c),    valid on x≥b+13c.

Use the transfer on each completed block, starting at (0,M). For the final incomplete block use b+13c, or just b+c if only one fold remains. The transfer has dominant eigenvalue 7+2√11, proving the rate; for depth 33 the first 32 folds give (20832M,32897M), hence the displayed threshold.

This reasoning also shows why a simple dM bound is not generally valid. On the depth-12 fixture

    [0,0,0,0,x,1,0,0,0,0,0,1,1]

the tail apex is x−13, but the actual apex at x=12 is 1, not −1. This example uses M=1. The improvement respects the [marked-address rule](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md): the common debt cancels only when the two slopes descend from the same site. It also combines the [local update and global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) and [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinctions. A parity pattern doesn't give the integer constants by itself, and the result does not assert a prime-gap bound.
