# Three aligned carries: a sharp one-unit residue at the first cooling seam

Extend the [two-carry cooling lemma](https://github.com/eliottcassidy2000/math/blob/09e4cae3c19c27232ad2e83effa2803e9c44363f/research/gilbreath-adjacent-hot-carries-exact-reset-budget.md) by a third aligned carry. The updates, in order, are

    u' = |u-b|, v' = |v-u'|, w' = |w-v'|, b in {0,1}.

Assume u starts at U>=2, both v and w are at most U, and if U>=3 and v=U-1 initially, then w<=U-1. (In particular both zero starts are covered.) At the first T with u=1, the second and third pairs of heights satisfy

    (v_T,w_T) is binary in both coordinates, or it is exactly (0,2).

Thus there is at most one uncooled unit above binary at that seam; it may persist indefinitely if the future drive offers no further pulse. The example U=3, v=w=0 and drive 011 gives the three successive states (3,3,3),(2,1,2),(1,0,2). Extend by 1 and then only zeros to make the third height stay at 2 forever. At the first seam the cumulative second drive was 4, so even the apparently generous third-carry test w_0<=1+sum v_i can fail for w_0=0. Unlike the first drive, the second drive is not nonincreasing.

**Invariant.** As long as u>=2, both v,w<=u; at u>=3 additionally v=u-1 forces w<=u-1. It holds by hypothesis. On a hold, v'=u-v. If v'=u-1, the bound on w'=|w-(u-1)| is immediate from w<=u. On a decrement to x=u-1>=2, v'<=x. Since w<=x+1, w' can exceed x only if v'=0 and w=x+1. But v'=0 means the old v=x=u-1, which forbids w=x+1. For the extra condition at x>=3, simply use 0<=w<=x+1: when v'=x-1, the maximum of |w-(x-1)| is max(x-1,2)=x-1. From u=2 to u'=1, v<=2 ensures v'<=1, and w<=2 ensures w'<=2, with equality only if v'=0.

**Exact remaining wait in the bad case.** From (1,0,2), next drive bit 0 makes (1,1,1), cooling immediately. Next bit 1 gives (0,0,2); zeros leave this state fixed until the next 1 gives (1,1,1). The single finite example is therefore an obstruction to a universal third-carry reset from two-level data, not a failure of Gilbreath's conjecture. The theorem uses a known binary drive only.
