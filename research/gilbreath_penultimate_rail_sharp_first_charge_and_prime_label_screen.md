# A short prime-label screen for the first penultimate rail subtraction

**PROVED in the nonnegative pinned-wall model; the input colors can be read on the actual prime tape.** Start with the [exact three-rail state test](https://github.com/eliottcassidy2000/math/blob/e1ff9c0783c3402e20f38a6dff96210674efa935/research/gilbreath_three_rail_exact_prequadratic_screen.md). Use its notation: odd k>=11, K=k+1, even E>=2, half-defect r=k+E below binom(k,2), and B-boundary zero flags (b,c,d). The new rail matters for the c=1 colors, where b=d. A positive subtraction means its charge is nonzero, not merely that a recorded comparison chose a redundant minus.

## Sharp first-charge threshold

The penultimate rail can have a positive subtraction only if
```
E >= 2k−4+b+d.
```
This threshold is attained for each permitted c=1 color, for either outside-left flag a, at every k in the stated range. At equality the only positive moves in B are the first penultimate charge at column 3. In particular the bottom-row witness with k=11,b=d=1 sits exactly at E=20, not just somewhere within the three-rail band.

**Proof.** Before the first positive penultimate subtraction its half-defect v is 1. At column j the right input it would subtract has height 2^(j−1)−2, zero at j=2 and positive for j>=3. The node ends at the penultimate leaf of B, so its Pascal multiplicity in the final B half-defect is K−j. The initial leaf cost is b+k+d. All other charges are nonnegative. Thus if the first positive penultimate move is at j, it must pay
```
(K−j)(2^(j−1)−2) <= E−b−d.
```
On the allowed rail j<=J from the exact test, K−j>=4. The change in the left side from j to j+1 is (K−j−2)2^(j−1)+2>0. Its minimum is at j=3 and equals 2(k−2). For equality, keep both exterior tails and all other nodes plus. At column 3 the left penultimate parent is maximal and at least as large as the right one, so the chosen subtraction is legal. It adds exactly 2 to A, where that rail is exterior. The resulting A half-defect is a+kb+3<=k+E. B has precisely the desired cost. If there are any other positive moves contributing to B, that cost would be exceeded. This also gives a candidate upper bound on the first penultimate-move column at any larger E, without running the state table.

## Reading the gate on the prime tape

Use only the odd-prime tail and put h_i=(p_(i+1)−p_i)/2. At any depth t, the parity of the folded half-gap cell is the XOR of h_(i+j) mod 2 for j a bitwise submask of t. In the pinned strip the first off-wall cells are 0 or 2 in the original even differences, hence their half-values are 0 or 1. A named zero flag in that strip is one minus this parity. Thus a window that would need the penultimate move can first check its c=1 color and the displayed threshold using only the three named parity cells for b,c,d.

There is an especially sparse direct prime-label read. Put u_i=(p_i−1)/2 mod 2, so that h_i mod 2=u_(i+1)+u_i. The folded half-gap parity is also the XOR of u_(i+j) over submasks j of t+1. Take whichever of t or t+1 has fewer set bits, using gaps for the former and prime labels for the latter. If t=2^m−1, each flag needs only the two endpoint labels u_i and u_(i+2^m), not the entire intervening half-gap string. This is exactly Rule 90/characteristic-two binomial transport; comparison signs are not used.

This gate is conditional on the already-pinned wall strip and the three-rail regime. It rules out a *specific positive rail charge*, not all overflows when that charge is unnecessary. Above the threshold the color budgets are necessary, not sufficient to conclude which actual prime heights appear. Replay of the three-rail recurrence checked 1,794 panels through k=61 below or at the threshold, with 52 attaining panels. No next-prime tie or unknown wall cell is supplied by the argument.
