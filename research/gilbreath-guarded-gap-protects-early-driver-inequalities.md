# Guarded prime gaps delay both coalescence and any driver deficit

The [guarded-gap construction](https://github.com/eliottcassidy2000/math/blob/1f1f7fc3d9f74363ec2d12400ebe5fd2a727972b/research/gilbreath-lower-odd-terminals-ten-million-unbounded-depth.md) rules out fixed-depth coalescence. It does **not** itself create a driver deficit. In fact its guard protects the early reverse inequalities for the new diagonal. If a deficit later occurs, the last-defect formula forces a quantitatively large witness. This separates the two tests without deciding reverse completeness for actual primes.

## The protected prefix

Use half-gap units. Write b_i for the old even right-diagonal drivers, starting at index 0, and write x_0=h for the new half-gap; x_(i+1)=|x_i−b_i|. The new driver is the list of x_i, excluding the final comparison with the old leading apex. Let R>=1 and suppose b_0,...,b_R <= B and h >= (R+2)B, with B>=1. Then the first R+1 folds only subtract. Set s_i=sum_(t<i)b_t. For j=0,...,R−1,

    1+x_(j+1)+x_(j+2)−x_j = 1+h−s_j−2b_j−b_(j+1) >= 1.

So at each of the first R indices, just the next **two** new drivers already certify the full reverse inequality. No farther values or signs are needed there. The exact local threshold for this two-driver test on the subtracting branch is h >= s_j+2b_j+b_(j+1)−1.

For consecutive primes, the last R+2 odd primes of a CRT-guarded Maynard cluster can be kept inside a fixed interval, so the first R+1 old drivers have a fixed cap B. This is because the relevant cones use only gaps inside that interval and taking absolute differences preserves a common nonnegative height cap. The guard can force h above (R+2)B. Thus arbitrarily long delayed coalescence occurs while arbitrarily many initial new reverse inequalities are certified. This inference is unconditional for those local inequalities, even if one does not assume the full Gilbreath wall.

## If there is a later defect

Let j be the last failing index of the new driver. Put S_new=sum_i x_i and T_j=sum_(i>j)x_i. The [last-defect formula](https://github.com/eliottcassidy2000/math/blob/1477b3809d778b6477d8c965e828d12146fd4a11/research/gilbreath-positive-aperture-exact-test-prime-skip-witness.md) singles out the rightmost bad trial half-gap w=S_new−2T_j−2 in the closed aperture. Because x_j>=T_j+2 and j>=R,

    w >= sum_(i<j)x_i >= R h−B R(R−1)/2.

When the leading apex before the trial is 1, this is a named trial with apex 3. The trial is an integer label, not asserted prime, next prime, or even inside the next true gap. This lower bound is on the *rightmost* bad gap; it does not bound the smallest bad gap.

## Same start, same old sum, same apex, opposite answer in the fold model

For every R>=1 use the two old drivers

    (1 repeated R times, 3,1,1)       (1 repeated R times, 2,2,1).

Both are reverse-complete and have sum R+5. Feed both the half-gap h=R+4. Each new driver starts with the identical descending prefix R+4,R+3,...,5, and its last four entries are respectively (4,1,0,1) and (4,2,0,1). Both end at the same half-height 1. Earlier reverse inequalities hold in both because the next two entries or the remaining suffix already suffice. The left driver fails exactly at index R, whereas the right driver is reverse-complete. In the former the rightmost bad point is exactly R(R+9)/2, the sum of the shared prefix.

These are fold-model drivers, not consecutive-prime examples. They show why the shared subtracting prefix, old driver sum and final apex cannot by themselves decide a late deficit. The additional arithmetic question is what the true earlier prime geometry forces in the new tail.
