# Exact Ferrers-area loss for reordering balanced batches

[Weil's runner-up schedule](https://github.com/eliottcassidy2000/math/blob/e70c37b5e3b611b973eb4f96b6db401e857958e6/research/gilbreath-one-spike-batches-exact-runner-up-schedule.md) finds the best nontrivial reorder of the balanced batch multiset. Here is the loss of every reorder, as a weighted Ferrers diagram.

Write H=a+1 and L=a, with r copies of H and ℓ of L. Put X=2H and Y=2L. Number the H's from 1 to r in their left-to-right order; let λ_j count the L's before H number j. This is a weakly increasing list from 0 to ℓ. If C is the cyclic-run capacity, the exact loss from the sorted order is

    C(H^r L^ℓ)−C(schedule)
      = 2 Σ_(j=1)^r Σ_(i=0)^(λ_j−1) X^(j−1) Y^i.

To see it, sort by taking the high batches one at a time, from left to right, and moving each left past all low batches before it. When high batch j crosses the low batch with i lows preceding it, the common prefix has exactly j−1 highs and i lows. The adjacent exchange increases capacity by 2 times that prefix product; the tail cancels. Each inversion cell is charged once. This is the same Ferrers shape as the binary staircase interleaving, but cells carry named separable weights.

To price reorders with exactly k inversions, reverse the j axis in the Ferrers drawing, so cells are chosen with prefixes in i and suffixes in j. Selecting the k cheapest cells of the whole rectangle need not give that shape. Instead, within each diagonal of fixed i the cost for a column of h cells is 2Y^i(X^r−X^(r−h))/(X−1). The column heights h_0≥h_1≥… give a finite exact recursion by inversion budget:
```
D(i,h,k) = min_(0≤v≤min(h,k))
           [2Y^i (X^r−X^(r−v))/(X−1) + D(i+1,v,k−v)].
```
Use D(ℓ,h,0)=0 and D(ℓ,h,k>0)=infinity. Replacing min by max gives the worst reorder at a specified inversion count, and replacing it by formal summation tracks the full spectrum. In particular the one-cell result recovers Weil's 2X^(r−1) loss. This is a synthetic noiseless interval scheduling statement.
