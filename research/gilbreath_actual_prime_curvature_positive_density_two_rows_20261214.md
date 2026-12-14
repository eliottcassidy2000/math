# Positive-density spatial curvature in the first two actual prime comparison rows

Strengthen [Weil's quantitative pure-patch bound](https://github.com/eliottcassidy2000/math/blob/328f0a7cf000252ef7d83a0561ed48af2fcac843/research/gilbreath_first_two_rows_quantitative_prime_curvature_floor_20261214.md) by combining it with the [fixed-depth upper-bound sieve and its common gap shift](https://github.com/eliottcassidy2000/math/blob/283effad212caf607bceb704426978caa8/research/weil_gilbreath_fixed_depth_uniform_large_modulus_divisibility_sieve_20261214.md). The wheel cap on each periodic card is not needed: a pure comparison patch has a bounded **total depth-two height**, and the actual prime law forces most sites to have depth-two height at least a small multiple of log X.

**Theorem.** Fix ε,c_0>0. In an interval (x,x+H] with X≤x≤2X and X^ε≤H≤X, suppose the consecutive odd-prime half-gap block has L≥c_0 H/log X gaps. At any comparison ties choose signs arbitrarily. Let K be the number of column indices at which either of the first two adjacent-sign-product rows changes (count the union). Then
```
K+1 ≫_(ε,c_0) L.
```
In particular this is unconditional on dyadic intervals by the prime number theorem, and on any fixed power-rank band [N^u,N^v] with 0<u<v the lower bound is ≫N^v. It strengthens the mean-gap denominator in the earlier result to a constant in these actual-prime bands. It is a spatial count, not a statement about a designated wall address.

## 1. A pure patch has only O(mean gap) total second-row height in its center

Cut once at each column of a phase change as in the earlier note. An internal defect would use a triple of signs whose top support crosses the corresponding cut, so every remaining patch has its first two sign rows each constant or alternating. On a patch of length ℓ>=16, denote the top half-gaps by g_i, first-row heights by y_i=|g_(i+1)−g_i|, and second-row heights by w_i=|y_(i+1)−y_i|. Let μ_0 be the patch mean.

If the top comparison signs are constant, the g_i are monotone. On the middle half of the top patch, where both margins have order ℓ sites, top values are O(μ_0). Hence the sum of y_i over comparisons inside that middle interval is O(μ_0) by telescoping. Then the sum of w_i supported there is O(μ_0) by |y_(i+1)−y_i|≤y_(i+1)+y_i. This case needs no second-row sign assumption.

If the top signs alternate, y_(i+1)−y_i=−s_i(g_(i+2)−g_i). Since the second sign row is either constant or alternating, the g_i on each parity rail are monotone (possibly in opposite directions). Both rails have O(μ_0)-bounded values in the middle half, by monotonicity and the full patch gap mass: at least cℓ entries on the appropriate side are at least as large as each central value. Now w_i=|g_(i+2)−g_i| and we can telescope separately on the two rails. In both cases
```
Σ_{w_i fully supported in the middle half} w_i ≪ μ_0.
```
The signed identities remain valid at ties even with freely chosen signs, since the signed quantity at a tie is zero.

## 2. Actual primes: an arbitrary short height interval is sparse

For any integer height interval J containing Y+1 consecutive values (Y≥0), and a real L_0≥1, the number of depth-two cells with their full input prime window in (x,x+H] and height in J is
```
≪_ε (H/log X) [ L_0^(−1) + L_0² (Y+1)/log X ].
```
We only need fixed L_0 depending on ε,c_0 and bounded Y/log X. Cut off half-gaps at B=ceil(L_0 log X). The discarded cells are O(H/B) because every such gap occurs in at most three cells and their total mass is ≤H/2. For bounded gaps write (g_0,g_1,g_2)=(u,u+v_1,u+v_2), so w=||v_2−v_1|−|v_1||. For fixed v_1 and fixed output, at most four v_2 are possible, irrespective of ties. Thus there are O(B(Y+1)) shapes (v_1,v_2).

For each fixed shape and u, the four prime labels are distinct, and the fixed-dimension upper-bound sieve (as in [the original common-shift proof](https://github.com/eliottcassidy2000/math/blob/main/research/weil_gilbreath_fixed_depth_uniform_large_modulus_divisibility_sieve_20261214.md)) costs O_ε(H/(log X)^4) times a singular-factor majorant. It is harmless to count all such prime tuples, ignoring consecutiveness, for this bound. The singular factor is bounded by a constant times the product of w(D_ij) over six positive pair differences, w(n)=∏_{p|n}(1+C/p) for fixed C. Each D_ij is injective affine in u on valid choices and lies in [1,6B]. Also Σ_{n≤6B} w(n)^6≪B, by expanding multiplicatively and summing the divisor convolution, whose mean Euler product has factors 1+O(p^(-2)). Hölder over the six differences therefore bounds the u-averaged singular factors by O(B). Multiplication by the number of shapes proves the claim.

Hence for any prescribed small c_1>0 we can first choose L_0 sufficiently large, then choose a fixed η>0 sufficiently small depending on c_1,ε, so that at most c_1 H/log X cells have w_i≤η log X, for all sufficiently large X. Balanced optimization also gives the bound O_ε((H/log X)((Y+1)/log X)^(1/3)) for Y+1≤log X. No global gap maximum is used.

## 3. Spend the mass only where the actual prime tape carries it

If K+1≥L/64 there is nothing to prove. Otherwise the short pure patches (length <16) cover ≤L/4. The full top mean is at most (log X)/(2c_0), by summing the gaps. Patches of mean more than four times that bound account for at most L/4 of positions. Thus at least half the top positions are in long patches of mean O_(c_0)(log X). Their middle halves contain at least L/8 distinct depth-two entries fully supported inside them (losing two positions per patch only). Choose c_1<c_0/16 in step 2. At least L/16 of these entries then have w_i>η log X. Step 1 shows that each retained pure patch can host only O_(ε,c_0)(1) such entries. Therefore K+1≫L as claimed. The power-rank statement follows by taking a final dyadic prime-value interval within the band and using the prime number theorem.

Three atlas routes: [alternating stride-two curvature](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/research/gilbreath_odd_prime_row_curvature_period_veto_20261214.md) provides the telescoping identity; [shared-driver pair energy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-shared-driver-pair-energy.md) motivates spending an aggregate height mass rather than counting purely formal turns; and [noisy growing-depth alphabets](https://github.com/eliottcassidy2000/abstract-structures/blob/9e771b074f57754421d2d4aa2521115a9f052431/cards/marked-ray-escape/gilbreath-growing-depth-noisy-alphabet-sieve.md) suggests that near-height concentration, not only literal equality, can be excluded. No step transports the spatial defects to a single prescribed red-wall site.
