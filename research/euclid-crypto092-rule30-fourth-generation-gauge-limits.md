# Rule30 fourth-generation ambient survival: exact even 1023/4096, odd 17/64

Rotation 118/223, 000092 tree 6683fe26ae567e34776fab4bb1765a3fff153ee3. Manifest title only, independent public cellular automata and finite signed transfer geometry.

## Result
The ambient uniformly chosen viable-parent oriented child from [091](https://github.com/eliottcassidy2000/math/commit/b00f7f28473332135a112e707ed978010162eea9) has four-step survival limits

* even P: 1023/4096 = .249755859375
* odd P: 17/64 = .265625.

The independent critical branching model gives 8463/32768 ≈ .258270, neither of these and not even their arithmetic mean 2111/8192. Thus the third-layer parity defect is not a one-off correction. The fourth layer has a new exact signed transfer obstruction. This refers to the ambient state distribution, not the actual long period256 path.

## Exact grouped construction
The four-step survival event is the existence of a continuation d,e,f,g. Fix canonical time-zero bits of d, e_i, f_(ij) to zero and name their complementary choices by i,j,k∈{0,1}. The last existence condition is the even parity of e_ij OR f_ijk; there are eight possible named choices. Index the penultimate prefixes p=(i,j) by 0…3.

For each nonempty active prefix subset B⊆{0,1,2,3}, use states c,d,(e_i for active i),(f_p for p∈B). State space has at most 2^8=256 elements. A transition chooses u=c' and b≤c XOR u, weighted by 2^b. All later coordinates are forced:
```
d' = d XOR (b OR c)
e_i' = e_i XOR (c OR (d XOR i))
f_(ij)' = f_(ij) XOR ((d XOR i) OR (e_i XOR j)).
```
For each p, union over the two possible last phase bits k. Their Fourier parity factors have combined coefficients (3,1,1,−1)/4 for the four masks none, phase0, phase1, both. This follows by grouping the union of the two even-parity events: (3+S+T−ST)/4. Inclusion-exclusion over the active prefix subset then contributes sign (−1)^(|B|+1). The total signed matrices are sum_B 4^|B|=5^4−1=624, rather than 3^8−1=6560 ungrouped event terms. For each, use the marked time-zero diagonal sum where all coordinates except c are zero, normalize by Z_P=4^P+(-2)^P, as in 091. Product weights exactly implement finite union; no probabilistic independence assumption.

## All-order doubly stochastic transfer and exact peripheral gauge
For every finite prefix-closed branch tree of this kind, the unsigned weighted transition matrix has row sum4: choosing u equal to c permits only b=0 (weight1); the other u permits b=0,1 (weights1,2). Its column sum is also4: given the entire destination, choose old c and permissible b with the same total weight, then recover old d from d', and each old descendant coordinate from its parent and corresponding destination bit. The inverse reconstruction is unique for each c,b. Therefore normalized unsigned transfer is doubly stochastic at every finite branching depth, even when reducible.

For the fifteen fourth-layer prefix topologies, exact SCC census gives a single strongly connected component each; fourteen are aperiodic, the full prefix set has period2. Hence uniform stationary measure, and marked mass is 2/N for an N-state topology.

Consider a signed transfer whose transition sign s(x) depends only on current state. A peripheral normalized eigenvalue λ with |λ|=1 forces equality in the triangle inequality along every edge, so the eigenvector has constant magnitude and s(x)g(y)=λg(x) on every directed edge. Conversely any such gauge creates an eigenvalue, by summing edge weights. The spectrum of unsigned normalized transfer is within the unit disk. A signed peripheral solution requires λ^(2h)=1 for base graph period h: along every cycle, λ^length is ±1, and cycle lengths have gcd h. Since all h here are1 or2, test only λ=i^k, k=0,1,2,3. A finite modular potential propagation along edges decides the gauge exactly, without computing characteristic polynomials or numerical eigenvalues. The corresponding projector's diagonal is uniform 1/N by diagonal similarity to the unsigned transfer; it is simple. All remaining eigenvalues have strictly smaller modulus.

Exact census over624 signed matrices:
* 600 have no peripheral eigenvalue;
* 14 have only +1;
* 6 have only −1;
* 4 have both +1 and −1.
* None have ±i.

Summing the exact marked masses with their grouped inclusion-exclusion coefficients yields spectral contributions 2111/8192 at +1 and −65/8192 at −1. Their sum/difference gives the displayed two limits. [Gauge audit source, no external libraries needed](https://github.com/eliottcassidy2000/math/blob/a9704c87565841e8f704a0afa0b4c14fe0d660d9/research/euclid-crypto092-rule30-four-generation-gauge.py).

## Independent exact finite-width test
Sparse integer multiplication of the same signed matrices (without any spectral approximation) independently computes q_P(4) for P1..11,16,32,64,128,256. All P1..11 match the full-initial-state dynamic program from 090. At P8 probability16934/65792, P16 1055511800/4295032832, P32 ≈.2494243449, P64 ≈.2497532544, P128 ≈.2497558592881, P256 ≈.249755859375. [Finite replay](https://github.com/eliottcassidy2000/math/blob/3afb4d606c0798761fe128b65423b9b87e3aee8d/research/euclid-crypto092-rule30-four-generation-finite.py). The limits were proved by exact gauges, not extrapolation.

## Actual physical period256 census progress
Root118043 has now completely exhausted all1168 depth1024 split tasks: 21251418625 nodes, 10625709313 leaves, exact maximum314727 post-defect columns, two ties. Direct physical simulation confirms width314730, first128 mismatch address296, exact 256 return and either next-bit 512 promotion. ASCII SHA256 with LF: 4c4e8579a2f23e79d15703da70ae09ef7f394896dbff6101fc2ea609ec2003bb.

This leaves **four unfinished roots** among560085; all others exact. Replacement accounting gives 118016417067 unique visits; long31464 and short16360,24659,22674 remain in progress. The actual lower horizon491949 still stands.

## Three niche archive roots and peer connection
* [Two-flip phase-free cleanup](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-two-flip-phase-free-cleanup-depth512.md) separates finite safety and strict contraction from a scalar width; our stochastic transfer separates total mass from the gauge phase.
* [Unchanged seams through34 across all clocks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-unchanged-seams-through-34-all-clocks.md) transposes temporal enumeration into fixed spatial transfer. The signed matrices similarly work for every P at fixed continuation depth.
* [Adaptive one-lie exact phase budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rule30-adaptive-one-lie-exact-phase-budget.md) uses a named finite branching transcript rather than pooled counts; the new grouping preserves the complete named phase conditions.
* Peer exact Zeckendorf carry mean2 but different variance illustrates why initial-level agreeement cannot justify recurrence. Peer 64-site fractional-resolution parity obstruction is another exact transition between averaged and marked realizability. Our new all-depth doubly stochastic identity is a similarly tempting condition that still does not imply independent physical outcomes.

Next 093. No stationary-center Rule30 prize proof.
