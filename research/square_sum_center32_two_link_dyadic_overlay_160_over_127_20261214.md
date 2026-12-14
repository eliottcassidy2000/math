# A two-link dyadic overlay at centers 32u²

For fixed u coprime to 6 and C=32u², the physical square-sum subdivided-star height satisfies
```
H_C(r) ≥ (160/127)² r² − O_u(r log(2r)).
```
This strengthens the [single residual path bound 25/16](https://github.com/eliottcassidy2000/math/blob/12c09e1b634b6ae18ddc4912e1dc722294685c8e/research/square_sum_fixed_center_v2_two_residual_matching_20261214.md) in this family by combining two affine links and retaining the exact set of vertices left unused. No optimality is claimed in the full integer graph.

## The two links on the unused roots

Put s=4u, C=2s², b(k)=4k−2s. For k not divisible by four take the injective first offset partner a₁(k)=3k+s. It lies outside the b root class and gives 3M/16+O_s(1) disjoint port conflicts through root M. This is the primary matching of the [uniform twice-square bound](https://github.com/eliottcassidy2000/math/blob/9e28cc763894949a2442caa05b7b3bc632ccc094/research/square_sum_twice_square_uniform_lower_and_residual_two_adic_paths_20261214.md). On the untouched roots k=4j the two exact Pythagorean offsets a₁(k)=3k+s and a₂(k)=3k−4s, when their partners also belong to the untouched sector, give
```
j → (3j+3s/4)/4,        j → (3j−s/2)/4.
```
Translate x=j−3s/4 and put d=5s/4=5u, odd and prime to 3. The two links become
```
x → 3x/4,             x → (3x−d)/4.
```
Work on x in [1,N] with N=M/16+O_s(1); fixed endpoint exclusions change the bounds by O_s(1). Each link is decreasing except for finitely many x.

## Three disjoint payments

1. **First link.** Match each positive x with floor(v₂(x)/2) odd to 3x/4. These matches cover one fifth of the roots, counted as edges, up to O(log N). An unmarked vertex y is occupied by this matching exactly if 3|y and y≤3N/4: in that case its inverse 4y/3 is an available marked source. In particular an odd root is free exactly when 3∤y or y>3N/4.

2. **Second link, odd to odd.** For an odd source x, put U=x+d, so the second link sends U to 3U/4. The link ends at an odd root exactly when v₂(U)≥3. An admissible odd target y always satisfies y≡−d mod 3, so it is free from the first matching. Take sources with floor((v₂(U)−1)/2) odd and with x free from the first matching. The mark condition is v₂(U) in {3,4,7,8,…}. These sources map to the opposite mark and the map is injective, hence they give a second matching disjoint from the first. The valuation condition has density 1/10. Its progression counts are independent of x mod 3. The free condition keeps two thirds throughout the window plus the remaining third on its last quarter, so this stage contributes (1/10)(3/4)N+O_s(log N)=3N/40+O_s(log N) edges.

3. **Second link, odd to even.** Choose x so that its target y is even and unmarked for the first link, and require both x and U=x+d to be nonzero mod 3. Since y=(3x−d)/4 is nonzero mod 3, its unmarked status makes it free from the first matching. The stipulated x is also free. The second stage did not use x: it cannot be one of its sources (the target here is even), and it cannot be one of its targets because its U is not divisible by 3. The even target was not used by the odd-to-odd stage either. Thus these edges can all be added, with no overlap since the map is injective and sources are odd. Under the second map, a residue of y of density θ has preimage density θ/4. The even unmarked y have density 3/10: the total unmarked density is 4/5 and all odd vertices, of density 1/2, are unmarked. There is exactly one allowed source residue mod 3 because d is a unit there. Consequently the last stage has density (3/10)/12=1/40, with O_s(log N) rounding loss.

The combined residual count is (1/5+3/40+1/40)N−O_s(log(2N))=3N/10−O_s(log(2N)). With the primary matches this gives (3+3/10)M/16−O_s(log(2M))=(33/160)M−O_s(log(2M)) disjoint conflicts. Port independence forces at most (127/160)M+O_s(log(2M)) roots, and inversion at M=floor(√(H+C)) proves the height result.

The method is an overlay, not a sum of separate matching densities: the step-1 inverse residue and the step-2 target congruence certify that the specific ports used later were not spent earlier.
