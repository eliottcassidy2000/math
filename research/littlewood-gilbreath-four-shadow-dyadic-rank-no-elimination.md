# Dyadic depth collapses the four-shadow rank test to residue counts

Builds on [Euler's exact seven-constraint matrix](https://github.com/eliottcassidy2000/math/blob/5fcaddcaff86033fdec7db0c94b8f56bf6f62970/research/euler-gilbreath-four-shadow-target-rank.md) and [the multiple-shadow diagonal derivative](https://github.com/eliottcassidy2000/math/blob/8a6ea6f1099f10d560c83b7494a568ad392c00d9/research/shannon-gilbreath-multiple-shadow-target-and-moment-cutoffs.md). These are F₂ budgets for unrestricted signed board trades, not saturation claims about primes.

Let a sufficiently large rectangular board have L diagonal indices, numbered 0 through L−1. Fix its four shadows a, b, a+b, a+2b. The invisible marked tape is z²(1+z)³Q(z,z), of dimension N=L−7. Take output depth d≥4 a power of two, d<L. Set L=qd+r, 0≤r<d, and define
```
S = {0,1,(L−2) mod d,(L−1) mod d}.
I = [0,r−1] if q is even; [r,d−1] if q is odd.
t = number of distinct residues modulo 4 in I outside S.
```
The exact missing target rank is
```
L−7−d + |S| + min(3,t).
```
This is computable by checking just four residue classes: count the members of each class in I, and subtract any of the at most four pins that occur there. No elimination in a d-column matrix is required.

### Proof

In characteristic two the depth-d neighbor difference is simply A_i+A_(i+d). Its kernel on a finite tape of length L is exactly a prefix of a d-periodic tape, with independent period coordinates v_j. The four zero endpoints pin precisely S. Divisibility by (1+z)^3 is the vanishing of the three binomial moments of orders 0,1,2. Since 4 divides d, their columns depend only on the period address j mod 4, and repeated occurrences of the coordinate cancel whenever their count is even. The number of occurrences is q+1[j<r], so only I matters. The four active column types are (1,0,0), (1,1,0), (1,0,1), (1,1,1). Any three are independent and all four sum to zero; this gives the min(3,t) term after the endpoint pins. Apply rank-nullity.

For d≥8 and L=qd with q≥2, the lost mode count within the tape is d−4 for even q, but d−7 for odd q. In the odd case all four types are active outside S (for d=8 each occurs twice before pinning, and the four pins have distinct mod-4 types). This three-bit difference is due to repetition parity, not the local slope. At d=4 all pins exhaust one whole period when r=0, so that special case instead loses no modes.

### The same argument for an entire dyadic menu

Add weighted shadows a+s b only for distinct s=1+2^u, u≥0. Write m for their number, h=1+m for the number of forced zero sites at each end, and b=2+Σ_s(s−1). Their marked ambiguity factor is z^h(1+z)^b, and the available tape dimension is L−2h−b (provided the rectangle can accommodate the trade factors in both coordinates; otherwise the module vanishes).

At dyadic depth d≥2^ceil(log₂ b), the periodic pins are the first and last h positions reduced modulo d. The repetition rule I is unchanged. Once pinned variables are removed, one needs only the distinct available addresses modulo B=2^ceil(log₂ b), not the full depth d. The constraint matrix has one column per such address j and b rows indexed by s=0,…,b−1, equal to binom(j,s) mod 2. Lucas gives the rule immediately. If b itself is a power of two, all B column types are independent (Pascal matrix triangular), so again elimination is unnecessary. This is a reduction to a matrix sized by the shadow menu rather than by the depth.

### Direct check

For each pair 8≤L≤256 and d a power of two with 4≤d<L, take generators p=60·2^i for 0≤i<L−7 (the polynomial z²(1+z)³). The d-depth target vector is obtained by XOR-ing p with p shifted left by d, shifting right d, then masking to L−d bits. Binary elimination on these vectors matched the closed formula in all 1,281 pairs.
