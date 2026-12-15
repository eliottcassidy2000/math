# A two-zero carry reads the mixed half-glues without changing a sheet sign

Keep the [split-line probe](https://github.com/eliottcassidy2000/math/blob/d3eaf16ed71833da5ac517bfe2a0ce1293f670a2/research/ramanujan_det_cover_split_line_ferrers_unimodular_probes.md) but now evaluate the [explicit exceptional half-glues](https://github.com/eliottcassidy2000/math/blob/fabbcd7eb6ee6051a18cceae0ed389619f895489/research/eight-plane-determinant-cover-explicit-132-node-glues.md). A single move has complete cancellation between the coordinate and exceptional terms. Two moves of the same type cancel the visible sign change but leave one integer unit in the mixed half-glue. This is a literal retained carry, with a geometrically specified observer.

Fix the test conic Q above L and twelve roots of s in different free orbits. For each root independently choose a relative sign g in the Klein four and move its Y partner by g (including g=0, meaning no move). Everything extends to the connected marked open as before: there is exactly one X-zero and one Y-zero per chosen orbit, with distinct orbits and simple restrictions. Write n_g for how many root pairs have label g. With binary sign coordinates g=(g_1,g_2), name the three nontrivial moves by the coordinate line they flip:
```
e_0=(1,1),   e_1=(1,0),   e_2=(0,1).
```
The b_i that indicate negative coordinate endpoints are n_(e_i) modulo two. The selected lift T of L has C_i^+·T=1−b_i, and H·T=1.

The twelve zero orbits give twelve mixed branch crossings on L and no self-node there. The strict section T intersects each of their exceptional roots once and no other exceptional root: the two branch restrictions have simple zeros at each crossing, so the direction of L is neither branch tangent. On the blowup of the base, its strict transform meets the exceptional line transversely at a point away from the strict branch, and the double cover is unramified at that point. Each lifted section therefore meets the exceptional preimage once.

Let m=(Σ E_j over mixed nodes)/2 and u_i=(C_0^++C_i^++Σ E_j over labels with g_i=1)/2 for i=1,2, with the globally marked sign conventions of the explicit glue proof. Their exact evaluations are
```
T·m = 6,
T·u_i = (2 − b_0 − b_i + n_(e_0) + n_(e_i))/2
      = 1 + floor(n_(e_0)/2) + floor(n_(e_i)/2).
```
With one move in each of several distinct types, the visible sign bits change but T·u_i stays one: missing coordinate intersections are exactly supplied by the exceptional roots. In contrast, two moves of type e_1 give the same all-plus coordinate row as no moves, still with the same full norm, but increase T·u_1 by one and leave T·u_2 fixed. Two moves of type e_2 do the converse. The corresponding differences of integral section classes (after transport to the pinned cover) annihilate all four coordinate generators and m, and isolate the two marked mixed half-classes by pairing. The mixed-node exceptional root of label zero itself has pairing −1 with m and zero with u_1,u_2 and all coordinate generators. This is a dual readout of the chosen marked *classes*, not a claimed pairing on their cosets modulo the old lattice: an arbitrary representative of a coset changes its integral evaluations.

The old [Ferrers ternary double carry](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md) likewise tests missing digits in a fixed norm fiber before interpreting them as independent marks. Here the readout is explicit: reduction of each n mod 2 gives the sheet, and division by two after subtracting that low digit gives the otherwise invisible exceptional contribution. It is not a literal claim that Zeckendorf normalization implements the branch deformation. The result remains on the determinant cover, not the fourfold residue.
