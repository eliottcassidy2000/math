# A Jacobian-one branch lift and a self-consistent height bound for Collatz survivors

**Scope.** This gives a planar affine model and an elementary bound on one hypothetical stabilized survivor across all time scales. It neither proves the planar Jacobian conjecture nor rules out a positive Collatz survivor. Inheritance: [planar local monodromy](session166_planar_metagraph_20261103/local_monodromy/NOTE.md), [coefficient-survivor sliding width](collatz_stabilized_address_wedge_and_sliding_width_20261209.md), [landing column geometry](collatz_distinct_column_budget_and_order15_20261209.md), and [tilings, duality and Petersen](three_to_five_duality_berggren_platonic_petersen_faces_20261208.md).

## 1. The Jacobian analogy can be made literal, but only branchwise

Use the shortcut map x→(3^b x+b)/2 with b=x mod 2. For a prefix the slope is P_j=3^(o_j)/2^j; let y_j=1/P_j. Lift the two affine formulas to the real plane:

    F_b(x,y)=((3^b x+b)/2, (2/3^b)y).

Each branch is an affine automorphism with Jacobian determinant 1. The retained product satisfies

    F_b(x,y)_1 F_b(x,y)_2 = xy + b y/3.

For an actual integer orbit starting at n>0, with y_0=1, the product
     
    H_j=x_j y_j = n+(1/3) sum_(i<j, b_i=1) y_i

is the normalized height including all additive terms. A coefficient-surviving address means y_j≤1, not that x_j is bounded. The physical integer parity rule is what picks the next branch.

This is **not** one polynomial automorphism on the plane, or even one injective real map there. The images of the positive-quadrant branch forms overlap; for x'>1/2 and y'>0 the two real inverse pairs are (2x',y'/2) and ((2x'−1)/3,3y'/2). Thus a unit determinant on each chart cannot replace a global rule for the allowed lifts. The prior local-monodromy example exhibited the same logical distinction by a locally invertible nonproper map. In the actual polynomial Jacobian problem the nonproperness set is an obstruction at infinity; see [Jelonek–Lasoń](https://arxiv.org/abs/1411.5011). Here there is no theorem identifying the two problems. The analogous question is whether local lifts that survive every finite test can stitch to one permissible positive integral orbit.

## 2. Close a height loop using distinct columns and sliding words

Assume a **single** positive integer has P_j≥1 for all j. Its iterates are distinct. Indeed a repeat would produce a periodic orbit; the coefficient of a genuine positive cycle is <1 because the accumulated affine carry is positive, and repeated traversals would eventually make P_j<1. So all starts in the following counting argument lie on one nonrepeating orbit.

For a time horizon N and m≥1 put

    V_N(m) = #{0≤i<N : P_i≤m}.

These starts satisfy x_i≤m H_N, and every future window of length L from any one of them has relative coefficient P_(i+L)/P_i≥1/m. Let α=log_3 2. Its odd count must be at least αL−log_3 m. Choose L=ceil(log_2(m H_N+1)). The x_i's in the chosen range are distinct mod 2^L, so the windows give distinct parity words by the parity-cylinder bijection. The same stabilized seed is being followed throughout; no residues are resampled. Using Chernoff **as a word count**, not as a probabilistic claim about an orbit, any z>1 yields

    V_N(m) ≤ C_z H_N^h m^d,
    h=log_2(1+z)−log_3 z,     d=log_2(1+z)>1.

In detail the number of candidate words is at most (1+z)^L z^(-αL+log_3 m), and 2^L=O(m H_N). Also V_N(m)≤N. All future windows are available in this conditional infinite analysis; the argument isn't a finite computation that silently looks beyond known parity data.

Here is the self-consistency missing in the linear upper bound H_N≤n+N/3. Use the layer-cake identity and the exact height update:

    3(H_N−n) ≤ sum_(i<N) 1/P_i
             = ∫_1^∞ V_N(m) dm/m²
             ≤ C'_z (H_N^h)^(1/d) N^(1−1/d).

The last inequality follows by integrating min(N,C_z H_N^h m^d) and splitting at m=(N/(C_z H_N^h))^(1/d); if that split is below 1, the bound follows directly from V_N≤N. Since d−h=log_3 z>0, either H_N≤2n, or divide the bound by H_N^(h/d). This gives

    H_N = O_z(n+N^θ),     θ=(d−1)/(d−h).

As z decreases to 1, θ tends to log_4 3=0.79248125... . Therefore for every ε>0,

    H_N = O_ε(n+N^(log_4 3+ε)).

The same exponent gives a lower bound on required excursions. A survivor has at least αN odd letters and \(H_N−n=\frac13\sum_{b_i=1} P_i^{-1}\), so some P_i with i<N is at least αN/[3(H_N−n)]:

    max_(i<N) P_i ≫_ε N^(1−log_4 3−ε)    (for fixed n and sufficiently large N).

This improves the earlier elementary sliding-width exponent 0.03480065... with a self-consistent estimate, using neither an individual-orbit probabilistic hypothesis nor a classification of cycles. The exponent log_4 3 familiar from typical power descent occurs here in a different role: it bounds the normalized addition ledger of a *hypothetical* individual survivor. This is not a replacement for the separate, stronger conditional estimates obtained in the archive using orbit-thinness inputs.

For each fixed m, use the optimal word-count tilt z=α/(1−α) in V_N, independently of the near-one tilt used for H_N. With h_*=−α log_2α−(1−α)log_2(1−α)=0.9499555... this gives V_N(m)=O_(n,m,ε)(N^(h_* log_4 3+ε)). Thus under a surviving address the lifted orbit spends density zero of its time in every compact transverse band y≥1/m. This is escape **in visit density**, not a statement that y_j tends to zero pointwise. It is also not a contradiction: a true descent needs P_j H_j<n, whereas the entire conditional calculation assumed P_j≥1.

### A finite doubled-horizon version

The same estimate through N holds if one knows coefficient survival and nonrepetition only through time 2N, provided N≥2 and n+N/3≤2^(N−1)/N. Indeed, use the word-count estimate for m≤Q=(2^N−1)/H_N: then L≤N and windows from i<N end before 2N. For m>Q the trivial V_N(m)≤N bounds the remaining layer-cake contribution by N/Q≤1 under the displayed condition. Adding that constant leaves the same self-consistent inequality with n+1 instead of n. This makes the condition usable as a finite-height test for an individual surviving prefix, without assuming anything about its unobserved future.

## 3. Planar 3 versus solid 5: the actual thing that glues is curvature

For a regular {p,q} surface map, p edges per face and q faces at each vertex, the angle defect at a vertex in turns is

    κ=1−q/2+q/p.

For a closed map with V vertices the incidence identities qV=2E=pF give Vκ=V−E+F. In the Euclidean plane zero defect gives exactly (p,q)=(3,6),(4,4),(6,3): triangular, square, hexagonal. A convex Platonic solid has positive defect and the five types (3,3),(3,4),(4,3),(3,5),(5,3); the total defect on its boundary sphere is 2. These are two-dimensional cell surfaces, flat or closed, with the solids embedded in three dimensions. The tiling graph degrees are 6,4,3, not 2; degree-two Moore graphs are odd cycles, and degree-three Petersen is a different, nonplanar graph. Its [antipodal dodecahedral quotient](three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) gives the projective-plane Euler count 1, not a sixth solid. The (2,3,5),(2,3,6),(2,3,7) triangle groups likewise separate spherical, parabolic and hyperbolic sign, not just finite sizes.

The transferable feature is the need for a **single additive quantity on compatible local pieces** before inferring a global closure: angular defect for a surface, and actual height-slot occupancy plus the exact normalized charge for the orbit. In the Collatz calculation there is no independent total-curvature constraint forcing closure. The lift even makes visible the missing direction: the hypothetical survivor can spend most of its time near y=0 while x grows. A proof must force an actual budget crossing on the same seed or establish an additional arithmetic no-escape condition, not infer one from unit local determinants or from the three-to-five numerical transition.
