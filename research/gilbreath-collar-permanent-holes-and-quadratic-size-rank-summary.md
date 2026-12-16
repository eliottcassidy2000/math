# An uncapped collar's first hole is permanent

For companion heights c₁,…,c_w in wall-to-exterior order, the safe incoming integers obtained by inverting the folds y↦|y−c_i| form an initial interval **if and only if** every prefix passes the cutoff test c_i≤1+Σ_{j<i}c_j. The final-only version is therefore equivalent to the all-prefix version; a later fold cannot fill an earlier hole. The [original cutoff audit](https://github.com/eliottcassidy2000/math/blob/80973b4cf8ce0b11442a9ec2c939cbeedae85dae/research/gilbreath-cutoff-collar-antidiagonal-prime-audit.md) only needed sufficiency at the final stage. This strengthens the abstract collar test, not its arithmetic range of validity.

## A top gap freezes in the coordinate measured from the far endpoint

Write S_i for the safe set after i inverse folds, starting with S₀={0,1}, and R_i=1+Σ_{j≤i}c_j for its largest element. In the region x≥c_i, the inverse fold is strictly the translate x−c_i. Hence every missing h≤R_(i−1) yields a missing h+c_i at the next stage. In fact the **highest** missing point, once one exists, is translated by c_i, since everything below the symmetry seam is <c_i.

At the first failed cutoff i, the inverse image of [0,R] with R=R_(i−1) is exactly [c_i−R,c_i+R]. The highest missing point is c_i−R−1. The uppermost safe run has length 2R+1 then and at every later stage. Thus knowing the first failed cutoff identifies a persistent obstruction near the top of the final band, not just a warning that an interval method broke.

## Exact counts without materializing the bands

Let A_i(x)=|S_i∩[0,x]|, set it to zero for x<0, and extend it constantly above R_i. For x≥0 reflection below c_i and translation above it give
```
if x<c_i:   A_i(x)=A_(i−1)(c_i)−A_(i−1)(c_i−x−1);
if x≥c_i:   A_i(x)=A_(i−1)(c_i)−A_(i−1)(0)+A_(i−1)(x−c_i).
```
Both branches use one variable child evaluation and two possible constants. Precompute A_(i−1)(c_i) and A_(i−1)(0) successively using the previously stored constants. That costs O(w²) integer operations and O(w) stored integers. Then a rank query takes O(w), and a quantile can be selected by binary search. These are arithmetic-operation counts; the integers have size controlled by 1+Σc_i.

The compression can be exponential relative to listing intervals. Take c₁=3, so S₁=[2,4] and misses zero, then at each step take c_i=2R_(i−1)+2. The shifted and reflected copies are disjoint, separated by the hole at c_i, and zero is still missing. Each step doubles the number of separate safe intervals: there are 2^(w−1) at stage w. The linear-size count summary is exact even on those inputs.

For the known grafted band [0,11] ∪ [15,33], the top run has length 19, so the first failed inverse saw an earlier radius exactly nine. The missing boundary comparison is genuine; none of this proves that the true consecutive-prime antidiagonals avoid it.
