# One-step mixed returns reverse the width-nine pressure: a finite-height physical descent theorem

The exact [width-nine exit law](https://github.com/eliottcassidy2000/math/commit/80403a7ed16ff3606d51cecfdeb759c86065dfae) separated mixed exponent exits from small width failures. A mixed exit can return immediately: for S=(0,3,5), x=2462+4096k gives after eleven shortcuts the three outputs (2632+4374k,2636+4374k,881+1458k), and after one more (1316+2187k)+(0,2,6) in original order up to permutation. The input grows while the temporary width is macroscopic; on return the multiplier is 2187/4096 <1.

Here we count and concatenate precisely this class of one-step repairs and prove a physical, height-restricted conditional descent estimate. No claim is made for a trajectory that leaves the augmented sector.

## The exact augmented edge bank

Use the eleven shapes in the previous theorem (order 026, 039, 046, 037, 059, 069, 047, 035, 036, 068, 079). A segment is accepted if either:
* an ordinary 11-shortcut seven-odd block continues with three distinct eligible rails, or
* the 11-shortcut block has mixed odd counts, followed immediately by a shortcut which makes all three cumulative odd counts equal and returns to three distinct eligible rails.

The second criterion preserves the exact affine lift. There are 55 segments of the first kind and 116 of the second kind. The 116 repair cylinders have (h,r)=(12,6),(12,7),(12,8) with counts 15,95,6. Each segment specifies one residue modulo 2^h, and at its end x'=a x+b where a=3^r/2^h, with 0≤b≤11. In fact the largest b is 43499/4096=10.619873046875, at shape 046, residue 4085 mod4096, r=8, returning to 026. The positive affine coefficient of the free lift is odd, so after any segment the next residue is again freely selectable, and the finite segment cylinders are uniquely composable. The accepting alternatives have disjoint prefixes: a first-kind edge passes the growing block, and a second-kind edge already has mixed counts at step 11.

For reproducibility: for each of the eleven shapes and c=0,...,2047, evaluate T^11(c+s), recording its odd count r_i and value v_i. For mixed r_i, substitute the free lift x=c+2048(e+2t), e=0,1, then each output is 3^r_i(e+2t)+v_i. Apply one shortcut, giving slope either 3^r_i or 3^(r_i+1) in t and its corresponding constant. Keep exactly the equal-slope, three-distinct, eligible shape rows. Record h=12, residue c+2048e, common r, target shape, and minimum constant; b is minimum constant minus a times residue. This directly proves the edge counts and intercept bound. For comparison, continuing the same first-return search up to six extra steps gives 3163 total edges including the original 55; the following rigorous pressure certificate uses ONLY the one-step repair bank.

## A rational spectral gap proof

For each edge e:i→j let w_e=2^(11−h_e), and define M_s(i,j)=Σ_e w_e a_e^s. Each individual Haar-cylinder mass is w_e/2048. Write A=2M_0 and B=8192M_1; their exact integer matrices in the stated order are:
A:
7 8 2 4 3 0 0 0 1 0 0
8 2 0 2 2 2 1 0 0 0 0
12 6 0 1 4 0 4 3 1 0 0
15 6 0 0 4 0 0 1 0 0 0
5 0 0 1 1 0 6 3 3 4 2
6 3 0 0 0 0 2 4 0 0 0
9 2 0 1 0 0 2 4 3 2 0
7 4 0 0 2 0 0 1 0 0 0
8 8 0 0 5 0 2 2 0 0 0
6 2 0 0 0 0 1 1 0 0 0
8 2 0 0 2 1 2 0 0 0 0
B:
19683 34992 8748 17496 15309 0 0 0 2187 0 0
13122 8748 0 4374 8748 8748 2187 0 0 0 0
34992 26244 0 2187 17496 0 17496 10935 2187 0 0
34263 26244 0 0 21870 0 0 2187 0 0 0
10935 0 0 729 2187 0 26244 6561 9477 17496 8748
14580 10935 0 0 0 0 4374 8748 0 0 0
18225 8748 0 2187 0 0 8748 13122 10935 8748 0
19683 17496 0 0 8748 0 0 6561 0 0 0
17496 34992 0 0 24057 0 8748 8748 0 0 0
10206 8748 0 0 0 0 2187 2187 0 0 0
17496 8748 0 0 4374 2187 4374 0 0 0 0

For v=(848,570,1000,872,721,449,710,453,774,331,503), w=(908,396,1000,780,619,337,599,463,750,209,354), direct integer multiplication gives
    Av−22v=(265,178,325,293,242,152,240,145,247,109,169)>0,
    73728w−Bw=(1704627,732483,1843497,1454301,1167174,607086,1099584,882729,1371141,355302,684585)>0.
Hence M_0 v≥11v and M_1 w≤9w. In particular the ratio of spectral radii is <9/11, reversing the original expanding multiplier 2187/2048. Numerically ρ(M_0)=11.16031836..., ρ(M_1)=8.77253377..., ratio 0.78604691..., but the rational certificate is sufficient. For every initial shape i and length l≥0,
    (M_1^l 1)_i/(M_0^l 1)_i ≤ C(9/11)^l,   C=(1000/209)(1000/331)<15.
This ratio is exactly the conditional expectation of the product of multipliers along l accepted segments in Haar dyadic measure. It follows either by multiplying the displayed vector inequalities or by comparison with the positive vectors. No approximated eigenvectors are needed for the bound.

For any K accepted segments, write the final minimum as x_K=P_K x_0+D_K; D_K is the sum of the intercepts b_e multiplied by subsequent multipliers. Under the conditional Haar law of K segments, the expected product over the final l segments has the same bound 15(9/11)^l: condition on the prefix state and apply the ratio at that state. Consequently
    E[P_K | accepted K]≤15(9/11)^K,
    E[D_K | accepted K]≤11·15 Σ_{l≥0}(9/11)^l<908.
Thus one-step returns not only exist; the augmented conditional law has a uniformly bounded additive contribution and decaying multiplicative contribution. In the Perron/Doob stationary law the mean log₂ multiplier is approximately −0.443896 per segment, in contrast to +0.0947375 for the plain expanding blocks; this numerical drift is supplementary to the exact first-moment bound.

## Physical finite-height consequence

Fix a positive integer X and K≥1 satisfying 2^(12K)≤X/2. Start with any eligible shape and sample the minimum x uniformly among actual integers in [X,2X) that admit K consecutive accepted segments. Such numbers exist, since every legal word has a residue lift and each word cylinder of total length H≤12K has at least X/2^H−1≥1 representatives. A word with total length H has exactly one residue modulo 2^H, by odd-coefficient lifting. Its physical count is X/2^H plus an error bounded by one; it lies between half and three halves of the Haar prediction X·2^(−H). Disjointness of accepted segment cylinders implies that after conditioning on K accepted segments, the physical probability of any word (or expectation of a nonnegative word statistic) is at most three times the corresponding Haar law.

At the final checkpoint, all three values are at most x_K+9. If this maximum is ≥x, then P_K+(D_K+9)/X≥1, since x≥X. Markov's inequality and the two exact bounds prove
    Pr(not all three final rails are below the initial minimum | accepted K, X≤x<2X)
      ≤ 45(9/11)^K + 2751/X .
The right side may exceed one for small K and can be capped at one. In particular for K=floor(log₂(X/2)/12), conditional failure tends to zero at a power rate. This is an actual positive-integer, finite-height simultaneous descent estimate for the augmented width-nine sector, not simply a dyadic symbolic drift calculation. Every initial rail has then undergone physical descent by the common final shortcut time. The bound says nothing about the vastly larger set of inputs that leave this sector before K segments, and does not resolve the unrestricted Collatz conjecture.

## Scope and archive connections

Adding only the 116 immediate-return cylinders is sufficient to reverse the conditional pressure; the longer first-return repertoire may further change the pressure, but no statement here depends on it. The argument uses exact affine residues as in [arbitrary terminal language](https://github.com/eliottcassidy2000/math/commit/8c5a3d7bdb4a0c043d567f23471d533c97a77b19), distinction of Haar from physical height in [bounded shadow return coding](https://github.com/eliottcassidy2000/math/commit/471759588fe183002a583dccd866aa6f69e3e0f4), and the [macroscopic exit dichotomy](https://github.com/eliottcassidy2000/math/commit/80403a7ed16ff3606d51cecfdeb759c86065dfae). The finite-height lift comparison is essential: a cylinder statement alone would not prove the displayed bound for positive integers.
