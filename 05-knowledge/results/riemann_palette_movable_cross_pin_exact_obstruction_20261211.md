# A movable future pin beats the support-automorphism bound

The four-word palette family on the seven-vertex support 44466 is fundamentally different from the [edge-locking eight-word family](https://github.com/eliottcassidy2000/math/commit/88474e7c37e46389355a8d71ebec8f1ec488c98c). The *full* support automorphism group has only two elements, yet four sign words can coexist because the final cross pin is permitted to move before it is read. Within the eight-element rigid-scaffold group the tied-inner-directions condition is necessary and sufficient, and there is an exact random obstruction when it is broken.

## Scaffold and lookups

Delete pins 23,25,34 from support 44466 and retain the remaining six directions from word 402. The rigid scaffold has branches {2,5} and {3,4}, whose endpoint swaps are independent. Its outer operation (0 1)(2 3)(4 5) exchanges the two branches, preserves the six directions, and preserves the within-branch orientation convention when exchanging 25 and 34. These three operations generate a group of order eight: the branch parents 0,1 are the only degree-three vertices in the scaffold, 6 is the only degree-two vertex, and its other four vertices are its branch leaves in pairs. Here the two parents each meet three scaffold edges. The possible cross addresses are 23,24,35,45. Consequently the stabilizer of cross address 23 in this group has size two. The full undirected support also has exactly these two automorphisms: its degree-three vertices are 0,1,2,3; the only degree-two vertex adjacent to two of the degree-three vertices without itself lying on either attached triangle is 6, and the attached triangles distinguish the pairs {0,2} and {1,3} (equivalently enumerate the eight possible maps from the rigid tree and check the unique bridge between its triangles). More directly, the unique 5-cycle 0–2–3–1–6–0 and the two triangles on its pairs 02 and 13 force 6 fixed, force preserving or reversing that 5-cycle, and then fix both off-cycle vertices. Thus the eight-element repair group is genuinely larger than the full support group.

Write f_L(C),f_R(C) for the signs required on positions 25,34 when their edge color is C, and g(C) for the cross position 23. There are exactly two ways to settle the two inner pins using the scaffold, one for each decision whether to exchange branches. Once that decision is made, each inner orientation dictates a unique endpoint order. The cross pin then reads a single host edge in the 2-by-2 rectangle between the two branches. The two decisions read the **same** physical host edge iff
```
f_L(C_L)=f_R(C_L)  and  f_L(C_R)=f_R(C_R),
```
where C_L,C_R are the original branch-edge colors. To see this, compare the leaf chosen within each original branch: under branch exchange it is asked to realize the other inner rule for its own color, and the cross always reads the first leaf in each ordered branch. If both requested inner signs agree, the chosen leaves are unchanged and the outer switch reverses the same cross edge. If at least one sign disagrees, the two candidate host edges are distinct.

If f_L=f_R as functions, a single host cross edge is read in opposite directions, so one branch decision always satisfies g. Conversely if there is a color C on which the rules differ, give both inner edges color C. The two decisions now read different host cross edges. Assign both edges any common color and set their directions separately so each decision fails its own check. This produces a scaffold-local counterexample; it does not rule out a global relabeling outside the scaffold.

## Exact average obstruction

Let the two inner edge colors be drawn independently from the same distribution μ on opposing color pairs. Independently give each cross edge a fair direction (its palette color may be fixed or independently sampled). Then the exact probability no scaffold repair works is
```
[1−(1−δ)^2]/4,  where δ=μ{ C:f_L(C)≠f_R(C) }.
```
If the cross addresses coincide, their colored sign demands are the same and the two directions are opposite, so failure is impossible. If they differ, the two independent fair directions each fail with probability one half. The factor outside 1/4 is exactly the probability that at least one inner color detects disagreement. Replacing the support automorphism group by the rigid scaffold is thus a real relaxation, and the movable pin imposes a quantitative tie between the two earlier rules.

## Archive draws

- [Rooted-minor scaffolds](https://github.com/eliottcassidy2000/math/commit/05b71abe24da77d7ed7a05cb1a81db36d84a1594): distinguish the preserved structure from a future attachment.
- [Four-way uniform Rule 30 reads](https://github.com/eliottcassidy2000/math/commit/5c910fdce2bcdf1fa9c9dc6889140e21fb1c258f): two controls may read the same site or independent sites, with different error laws.
- [Moore four-cycle switch complement](https://github.com/eliottcassidy2000/math/commit/084fdf0981f5f8bc4db3cd077c87c82ecb6b1b82): compare the physical edge addressed before applying the sign condition.
