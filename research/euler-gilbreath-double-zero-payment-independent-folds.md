# Two independent zero-payment folds on the 18,540,463 wheel

Combine [the left branch test](euler-gilbreath-wheel-fold-s6-marked-return.md) with [the actual two-step prime extension](hadamard-gilbreath-six-hole-outer-chart-and-eleven-hole-run.md). Let A be the half-gap row (1,5,1,2,1,2) from 18,540,479 to 18,540,503. Append an integer right half-gap y≥1 and prepend x≥1. Require both additions, when made separately, to have zero rival payment.

The left solutions are x=2,8 by the earlier formula. For the right payment the successive right boundary values of A are (2,1,0,0,3,3), giving
```
 R(y)=||||y−2|−1|−3|−3|.
```
Its zeros are y=1,3,9: the intermediate ||y−2|−1| must be 0 or 6. This latter six-stage read is the apex of A with y appended.

For each of the six combinations x∈{2,8}, y∈{1,3,9}, the depth-six parents of the double extension are 3 and 0 (the separately extended apexes), so the joint apex is 3. This gives a literal 2×3 product of integer stencil choices, not a new action on six prime positions. The prime labels select exactly one pair at this anchor: x=2 would prepend 18,540,475, divisible by 5 (the full left word is also inadmissible mod 5); y=1 gives 18,540,505 divisible by 5; y=3 gives 18,540,509 divisible by 13. The remaining pair (8,9) is the actual consecutive-prime extension reported in the linked replay. Hence the six zero-cost *integer* branches split into one prime branch and five rejected branches; their cardinality does not supply an automorphism of the wheel.
