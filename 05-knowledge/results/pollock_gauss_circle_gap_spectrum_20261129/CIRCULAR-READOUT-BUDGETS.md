# Sharp finite readouts for circular tournament flags

This sharpens the [circular flag decoder](CIRCULAR-TOURNAMENT-FLAGS-AND-JACOBIAN.md). Exact angular values, fixed disk counts at one center, and disk counts with moving centers have different optimal budgets.

## 1. Angular divisor theorem

For a full ordinary n-slot ring, the chosen flag angles are θ0+2πj/n+s_jδ, with s_j=±1. Remove the known baseline in harmonic m and divide by the known phase and sin(mδ); this gives P(ζ_n^m) for P=Σ s_j X^j. The offset of the flag construction ensures 0<mδ<π/2 for 1≤m≤n. The minimum number of fixed exact angular harmonics for a full ordinary ring is τ(n).

**Upper bound.** For each d|n use m=n/d (including n for d=1). An exact algebraic evaluation of the rational polynomial at the primitive d-th root determines its remainder modulo Φ_d, and the polynomial Chinese remainder theorem reconstructs P modulo X^n−1. The usual exactly-periodic decomposition by primitive Fourier order is [Ramanujan-subspace theory](https://pmc.ncbi.nlm.nih.gov/articles/PMC6939226/); the next argument shows necessity even for binary orientations.

**Lower bound.** To hide an omitted order d, at each prime power p^a exactly dividing d choose the function δ_0−δ_(p^(a−1)) on Z/p^a. Its Fourier transform is nonzero precisely at primitive frequencies. Multiply the functions over the CRT coordinates, then repeat to length n. For d=1 use the constant sequence. The result has values in {−1,0,1} and is supported in Fourier space only at order d. Twice the function is the difference of two distinct sign sequences. Thus omitting an order produces an actual binary collision, not merely a real kernel.

**Diameter ring.** For n=2^a u with u odd, extend the signs across antipodes by s_(j+n/2)=−s_j. Only orders d|n with d not dividing n/2 can occur. Exactly τ(u) harmonics suffice, and the same missing-order witness is antisymmetric: its power-of-two factor changes sign when shifted by 2^(a−1), while the odd factors stay fixed. There is no small-angle division in this case: for odd m the two antipodal choices are negatives, and for even m their values agree.

The marked nine-site board needs **10 exact shellwise harmonics**, split 1+3+3+3. The marked eight-site board also needs **10**, split 1+4+4+1. In each case the length-one shell has a single free comparison after fixing the spine. These are optimal when each measurement reads one shell; no lower bound is asserted for mixed shells. A single complex exact algebraic reading can convey an increasing amount of information. At prime order p, first-harmonic outputs all lie in a disk of radius p, and 2^p−1 are distinct, so some two are within O(p·2^(−p/2)) by packing. Exact readings are not uniform-precision savings.

## 2. Exactly what the first harmonic forgets at prime powers

Let n=p^a, h=n/p. Its first-harmonic kernel consists of changes constant on the h packets {j,j+h,...,j+(p−1)h}. Indeed Φ_(p^a)=1+X^h+...+X^((p−1)h), and the allowed multiplier has degree <h. Therefore a mixed-sign packet is determined exactly, while a constant packet hides its common sign. A readout with u constant packets has fibre size 2^u, and the number of such readouts is binomial(h,u)(2^p−2)^(h−u). At n=9 the fibre census for sizes 1,2,4,8 is 216,108,18,1. At 19 and 27 the maxima are **2 versus 512**, despite their 18-element unit groups and Pisano period facts living in nearby threads. That distinction comes from the cyclotomic packet sizes, not the size of the unit group.

## 3. The exact graph criterion for fixed disks at one center

Pick one common off-center probe and k fixed thresholds. The thresholds partition the possible distances into k+1 bins. Make a multigraph on the bins: each free arrow is one edge whose endpoints are its two candidate-flag bins. Counts in successive bins are the indegrees when each edge points to the bin of the chosen flag (subtract the known fixed-arrow contributions). The readout is injective on all orientations **iff** the bin graph is a forest. A loop hides one bit; a cycle including a parallel-edge cycle admits opposite cyclic orientations with identical indegrees. A forest decodes by leaf peeling. Thus m free arrows need at least m thresholds. At a generic center, a threshold immediately after the nearer candidate of each arrow, before the next event, attains equality: sorting by the near radii makes the equations triangular with diagonal ±1. For the marked nine-site board this is **28**, against 10 exact shellwise harmonics. This is a fixed common-center theorem, not a multiple-center lower bound.

## 4. Two centers beat the forest bound on the four-vertex atom

Use the square vertices (20,0),(0,20),(−20,0),(0,−20), forward consecutive arcs, and offset ε=1/10 toward the head relative to the half chord. For the three free comparisons choose first/second flag pairs
\[
 ((2,0),(-2,0)),\quad ((0,2),(0,-2)),\quad ((11,-9),(9,-11)).
\]
Let bits x,y,z equal 1 for the second flags. Use disks centered at (−1,−1) and (4,−6), with squared radii 3 and 52. The squared candidate distances by pair are
\[
(10,2),(10,2),(208,200)\quad\text{and}\quad
(40,72),(80,32),(58,50).
\]
After subtracting the known fixed-arc contributions the counts are S=x+y and 1+T=1−x+y+z. Adding S and T gives 2y+z, so parity recovers z, the quotient recovers y, and S−y recovers x. Two probes are optimal even with arbitrary centers: one count has at most four values for three free flags. One common center needs three. The linear readout over the reals nevertheless has kernel generated by (1,−1,2); it misses the difference set {−1,0,1}^3 except at zero. This is the algebraic reason the extra center helps: the row pair produces a carry, and rank deficiency need not create a collision on the tournament cube. It is not a polynomial Jacobian claim.
