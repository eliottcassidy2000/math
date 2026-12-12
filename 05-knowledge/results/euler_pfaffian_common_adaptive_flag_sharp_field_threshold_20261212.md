# A sharp field-size threshold for a common adaptive Pfaffian flag

In the [full-ladder law](kaczynski_full_pfaffian_flag_joint_probability_and_paley_coprime_factor_20261212.md), a prescribed order of spokes can fail even though the last rung passes. Recombining the *same* spokes over the base field removes every such ordering failure when there are at most q relevant irreducibles. This is sharp: there are q+1 primaries with successful last rung but no common first rung, even after arbitrary invertible recombination over F_q.

The claim here is for homogeneous bands: at each primary all positive chain lengths are equal and the full picked spoke span has a nonsingular leading Gram form there. Lengths may differ between primaries. A change of basis means literal linear combinations of physical spoke columns with coefficients in F_q, not separately in each residue field.

## At most q primaries: construct a joint flag

Let W over F_q be the space of spoke coefficients. Each primary gives a nondegenerate alternating form b_i on W after extension to its residue field K_i. The leading Pfaffian of any prefix is nonzero exactly when its restriction for b_i is nondegenerate; this is the single-band case of the [random flag valuation rule](hadamard_random_pfaffian_flag_primary_ladder_20261212.md).

Choose any nonzero u in W. For each i the set of v in W with b_i(u,v)=0 is a proper F_q-linear subspace: if the functional vanished on all base vectors, it would vanish after extending scalars and contradict nondegeneracy. At most q proper linear subspaces cannot cover W. Indeed enlarge them to hyperplanes; fixing one of them, each distinct other hyperplane adds at most q^(dim W-1)-q^(dim W-2) points outside the first. Even q such hyperplanes therefore leave points outside their union. Thus choose v for which every b_i(u,v) is nonzero. The common plane span(u,v) is nondegenerate for every form.

On the quotient by that plane, take the alternating form induced separately by each Schur complement (orthogonal projection to its own complement over K_i). All are nondegenerate, and the quotient is still a common base-field space after extension. Inductively choose the next pair there and use any base-field lifts. This constructs a flag whose every rung passes at every primary, without adding a new independent physical splice.

## At q+1 primaries: a common first plane can be impossible

Take W=F_(q²)^2 viewed as four-dimensional over F_q. For lambda running over the q+1 projective lines of F_(q²) over F_q, put
    b_lambda((x1,x2),(y1,y2)) = Tr_(F_(q²)/F_q) [lambda (x1 y2+x2 y1)].
Every form is alternating and nondegenerate. But for every pair u,v its scalar determinant either vanishes, making all forms vanish, or is nonzero, in which case exactly one projective lambda kills its trace. So no pair works for all forms, even though the whole four-dimensional span is nondegenerate for all of them.

These forms are realized by one literal hidden graph core and one bank of four spokes. Pick the q linear irreducibles and any one irreducible quadratic. On each primary put two length-one symplectic pairs over its residue field and let S multiply by a root of that irreducible. Use the field-trace form, take the orthogonal sum, and transport it to I+cc^T in even order, yielding a physical adjacency. Its size is 4(q+2). At each primary the prescribed form b_lambda extended to that residue field is congruent to the standard symplectic form, so prescribe a residue coordinate matrix for the four spokes giving exactly that form. The simultaneous evaluation surjection in the random flag lemma supplies those physical columns over F_q. All the last rungs pass; no recombination of the same four columns over F_q makes even the first rung pass everywhere.

The obstruction concerns a *single shared sequence of prefixes*. Individual primaries can still retain different flags, and a gcd of separately chosen mixed reports can combine those reads. It formalizes the distinction between assembling information and insisting that all perspectives use the same order of assembly.
