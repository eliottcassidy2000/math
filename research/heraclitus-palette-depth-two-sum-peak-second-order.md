# Two palette queries: summed charge has a genuine second-order surcharge

[Euler proved that summed worst-path charge and peak cap agree to leading order](https://github.com/eliottcassidy2000/math/blob/4c0f38ddc284571349a2f2b12a1cc1aee9b13f91/research/euler-palette-fixed-depth-total-generator-charge.md). At depth two the costs separate at the next order. In companion-block units, put x=log N, l=log log N, and β=3/(2π²) for N ordinary palette classes. The exact-oracle optima satisfy
```
sum:  4β N [l² + log(√3) l + o(l)],
peak: 4β N [l² − l log l + (log(√3)−1)l + o(l)].
```
So the summed surcharge is 4βN[l log l+l+o(l)]. In the summed optimum the second query handles capacity asymptotic to 4N l/x², and its charge is a fraction asymptotic to 1/l of the total. The optimal peak-cap downstream capacity is larger, asymptotic to 4N l²/x². All logarithms are natural.

## Reduction to an exact one-dimensional budget

Let w_j be the partition weights in increasing order, including zero, and W(n)=Σ_(j≤n)w_j. For a downstream capacity C, the cheapest first query uses the lightest labels and fills each group up to its capacity. Its charge is
```
R(N,C) = C W(floor(N/C)) + (N mod C) w_(floor(N/C)+1).
```
The downstream charge W(C) is achievable by the same next query capacity at each branch; overpaying on a smaller branch is unnecessary. Conversely, any first query whose largest branch has size C needs at least R(N,C), and its largest branch costs at least W(C). Thus minimize R+W or max(R,W) over integer 1≤C≤N. A bounded number of exceptional repetition types does not affect the displayed orders: give them separate first-query codes beyond the ordinary cutoff. Distinct one-part codes of weight O(l²) suffice and add O(l²) worst-path charge.

## Solve the two optimizations

The [one-query partition expansion](https://github.com/eliottcassidy2000/math/blob/58e63f366871ba68dae3370a2e849179bdf15a4c/research/heraclitus-quartic-palette-partition-budget-asymptotic.md) gives
```
W(n)/(β n) = (log n + log log n + c−1)² + O(log log n),
c=log(2√3).
```
Write A=log(N/C). Either optimum has value O(Nl²) by trying C close to Nl/x². Its root cost then forces A=O(l); its downstream cost forces C/N=O(l²/x²), hence A≥2l−O(log l). On this range, uniformly at candidates with cost O(Nl²), dividing by βN the two costs are
```
root:       (A + log A + c−1)² + o(l),
downstream: x² exp(−A) + o(l).
```
Rounding the number of root labels changes the unnormalized root charge by O(C·l²)=o(Nl), and replacing log C and its lower-order terms by x in the downstream square incurs O(l³/x)=o(l) after normalization.

For the sum, minimize the smooth approximation. It is strictly convex there and the derivative vanishes when x²exp(−A)=2(A+log A+c−1)(1+1/A). This gives A=2l−log l−log 4+o(1); the downstream charge is 4l+o(l) after normalization. The root's square is [2l+c−1−log 2+o(1)]², proving the sum formula. Strict curvature of order l in a fixed neighborhood of the minimizer implies any discrete optimizer has A within o(1), since the uniform value error is o(l). For the peak cost, the increasing root and decreasing downstream meet at x²exp(−A)=(A+log A+c−1)²; now A=2l−2log l−log 4+o(1). The common cap is [2l−log l+c−1−log 2+o(1)]² at the desired accuracy. At any fixed displacement either the root or the downstream increases by at least order l, so the discrete optimizing A is again within o(1). Integer C rounds these continuum choices with o(1) error in A.

Finite integer replay from the weight list gives, for N=1,000, summed 3,149 and peak 1,670 blocks; for N=300,000 it gives summed 1,463,715 and peak 783,744. These finite values converge slowly in l. The calculation concerns exact response labels, not the number of noisy samples or prime adjacency.
