# Coupled remainder channels give a fractional covering triangle

The [weighted isolated-channel theorem](https://github.com/eliottcassidy2000/math/blob/e31453e66f4fabf5a92abceda5cfb7955829d761/research/erdos-higher-full-minimal-degrees-weighted-isolated-channels.md) separates degrees when each residue feeds just one. With identical but possibly coupled remainder menus at all k≥2 marked sites, the exact *leading* optimization is instead one fractional covering problem, regardless of k.

Let r be odd and let S be the common allowed nonzero remainder set. Introduce one nonnegative variable x_s for each s∈S. It is a normalized log size of the squarefree prime bank in that channel, pooled over **two** sites. Then
```
L(S) = min ∑_(s∈S) (r+s)x_s
       subject to  ∑_(s∈S:p∤s) x_s ≥ 1/(p−1)  for every prime p|r.
```
The exact leading exponent for the k-site coefficient product furnished by the tame pair tests is k L(S)/2. For odd squarefree r, a channel s corresponds to the subset of comparison primes not dividing s; duplicate coverage subsets need only their smallest available s. Without support restrictions, s=1 dominates all channels, giving L=(r+1)/(p_min−1). Thus merely adding more degrees cannot improve the unconditional-support leading exponent within this tame-pair LP.

Indeed the minimal-degree rule leaves just the odd primes. Permuting the sites preserves all pair inequalities and the objective, so average any feasible LP point over those permutations. All sites then agree, and two equal sites give exactly the displayed normalization. Conversely a feasible x_s assigns half of it at every site. For an effective arithmetic inequality the same bound is obtained without assuming actual site equality: sum each degree-p pair test over all pairs and divide by k−1. Each named channel then appears once on the left, and the right side has factor k/2. Multiply by any dual weights η_p≥0 with Σ_(p∤s) η_p≤r+s and sum to obtain
```
∏ A_i ≫ ∏_(p|r) F_p(X)^( k η_p / [2(p−1)] )
```
for bounded discard, removing the polylogarithmic box as in the earlier packing result.

## First fully coupled odd squarefree triple

Take r=385=5·7·11 and S={5,7,11} at every site. Each residue misses one comparison prime and feeds the other two. The exact leading optimum uses **all three channels**:
```
x₁₁=19/120, x₇=11/120, x₅=1/120.
η₅=199, η₇=197, η₁₁=193.
```
The three covering inequalities are equalities and the three dual inequalities are equalities: η₅+η₇=396, η₅+η₁₁=392, η₇+η₁₁=390. So L=6113/60 and the effective lower bound is
```
∏ A_i ≫ F₅(X)^(199k/8) F₇(X)^(197k/12) F₁₁(X)^(193k/20).
```
The leading exponent is **6113k/120**. Dual positivity forces all covering inequalities tight at an optimum; their unique solution above has no zero channel. If at most two channels are permitted, the best cost is 526/5 (omit residue 5), strictly above 6113/60. One can read the gap 199/60 directly as the surplus in the degree-five inequality times its dual price.

In the family r=pqℓ with distinct odd primes and S={p,q,ℓ}, the all-three interior solution is possible exactly when the demands 1/(p−1),1/(q−1),1/(ℓ−1) satisfy strict triangle inequalities. The resource costs r+s themselves satisfy strict triangle inequalities, making the displayed pattern of dual prices positive for any such triple. If one demand exceeds the sum of the others, the opposite (unneeded) channel can be deleted: moving its mass to the other two can keep the two smaller demands satisfied without increasing the dominant requirement, and the dual for the resulting two-edge optimum certifies optimality. Equivalently solve the three-tight equations, and if a channel turns negative the optimal basic feasible point lies on the boundary. No triple involving 3 can have an interior solution, because 1/2>1/4+1/6. Hence 5,7,11 is the smallest odd squarefree three-prime threshold with a strict all-three optimum in this family.

This is a different geometry from the [uneven quartic split](https://github.com/eliottcassidy2000/math/blob/4e4050fa7cb0b7435c50a7cf1901ddbf1e49bc50/research/erdos-higher-full-quartic-uneven-split-thresholds.md): the optimizer here can be symmetric across sites but must mix channels within each site. The [mixed-degree packing](https://github.com/eliottcassidy2000/math/blob/d813249dd8445e446acef136c7ac7c91bf205835/research/erdos-higher-full-mixed-degree-pair-budget.md) supplies the pair constraints; the [signed shared Pell phases](https://github.com/eliottcassidy2000/math/blob/98bedd1f7109bd43a50ce5c143a8afed2e48eecc/research/erdos935-pell-mark-signed-cycle-obstruction.md) provide a contrasting triangular encoding that must preserve different prime tests at once. The sharpness is a claim about these linear inequalities, not integer realization or either unrestricted Erdős problem.
