# Seven-edge odd subdivisions already cross the exact-packing barrier

The [long-subdivision proof](kaczynski_erdos23_all_odd_long_subdivisions_k5_transfer_20261211.md) handles arbitrary simple triangle-containing cores, including K₅, after odd subdivisions of length ≥13. Its two mass bounds can be combined at their exact crossing. This gives **length ≥7**, and the nonuniform condition (ℓ₀−1)/g≥2/7 for odd paths, minimum length ℓ₀, and actual odd girth g. The proof still does not need exact fractional packing.

Use the prior notation x_e=√c_e, where c_e is the minimum edge product on the path, T=Σ x_e, s=x₃ the third largest, and r the closing-edge x of the path formed by the two largest (r=0 if there is no such edge). The same forced-two-edge coloring gives B≤T²/16+r²/2, so r=0 is covered by W≥(ℓ₀−1)T. Otherwise the three core edges form an actual triangle. Let U be the sum of x_e outside it, and write a=s/r≥1, u=U/r≥0. Combine the global interior bound and the triangle odd-cycle bound to get
 W/(gr) ≥ max{(2a+1+u)β, 1+βu},   β=(ℓ₀−1)/g.
Coloring the triangle optimally and the other hubs independently yields
 B/r² ≤ 1 + (u/2)min(a,u).
Here every outside edge has x_e≤s; its square sum is at most both sU and U². It suffices to prove the resulting scalar inequality at β=2/7 by monotonicity.

The two mass lower bounds cross at a₀=5/4. For a≤a₀ and u≤a₀ we use min(a,u)≤u: the square of 1+βu dominates 1+u²/2 since 2β≥(1/2−β²)a₀. For a≤a₀ and u≥a₀ use min(a,u)≤a₀, and the same inequality, now written at u=a₀, proves (1+βu)²≥1+a₀u/2 for every u≥a₀.

For a≥a₀, consider f(u)=β²(2a+1+u)²−1−(u/2)min(a,u). On 0≤u≤a it is concave, so test the endpoints: f(0)≥0 by the crossing, and f(a)=β²(3a+1)²−1−a²/2 is increasing in a≥a₀ and nonnegative at a₀ by the preceding paragraph. For u≥a and a≤16 the derivative is nonnegative already at u=a since 2β²(3a+1)−a/2=(16−a)/98; this covers that range. Finally for a≥16 and u≥a use a u/2≤(2a+u)²/16 and β²>1/16. The lower bound (β²−1/16)(2a+u)²−1 is positive there. Hence f≥0 in all cases, and W≥g√B.

For uniform odd length ℓ on a triangle-containing core, g=3ℓ and (ℓ−1)/(3ℓ)≥2/7 exactly when ℓ≥7. Simplicity is used for both core coloring estimates (no extra paid parallel edge entirely on the three triangle hubs). This establishes the sharp weighted bound for uniform odd lengths 7,9,11 as well as every longer odd length. The shorter lengths and arbitrary odd girth are not claimed.
