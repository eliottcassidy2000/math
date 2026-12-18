# The five-flag optimum has a literal Petersen observer

The [unpaired simplex design](./project-zeros-unpaired-simplex-design-tetrahedron-projective-plane.md) has ten balanced rows after adding the sixth sign. Their positive supports are the faces of the six-vertex projective-plane triangulation. Two rows differ in exactly **two** bits when the faces share an edge, and in **four** otherwise: all faces are triples, and there are no complementary pairs. The distance-two graph of the ten rows is *exactly the Petersen graph*, with an explicit map that preserves the shared edge.

Name the extra point ∞ and its link Z/5. The faces are T_i={∞,i,i+1} and U_i={i,i+1,i+3}. The T faces meet along edges in a pentagon. Each T_i meets U_i along {i,i+1}, and no other U shares an edge with it. The U faces meet along edges precisely at index difference ±2. These are the outer cycle, spokes and inner star in the usual Petersen presentation. Equivalently each of the fifteen duads of the six repaired columns names a different Petersen edge, since each duad belongs to precisely two faces.

## Deleting the balance column reveals the marked matching exactly

Forget ∞ to read just the five physical bits. The old distances two and four drop by one exactly between the T and U shores. In particular:
* distance one gives **exactly the five spokes**, a perfect matching;
* the other Petersen edges still have distance two;
* all other cross-shore pairs have distance three, and same-shore nonadjacent pairs have distance four.

Thus knowing the five selected bits exactly identifies the row, but the untrusted five-column register cannot correct even a single known erasure in the worst case: deleting the differing column in a spoke makes those two rows identical. The full six-column bank does correct one erasure, since its minimum distance is two, but not one unknown wrong bit. This compares **row identification** in the specific optimal gluing design, not its ability to realize pair laws. Likewise it does not identify the ten rows with the ten merged tournament nodes by count alone: the Petersen adjacency comes from shared duads of the marked repair.

The construction links the tetrahedron at three flags to the projective-plane surface and its cubic Petersen dual at five. At three flags the balanced supports are the six edges of a tetrahedron, and the distance-two graph there is the line graph of K4, the octahedral graph. Thus the repair's two geometries can be read by the same rule (a two-bit difference) at both sizes.
