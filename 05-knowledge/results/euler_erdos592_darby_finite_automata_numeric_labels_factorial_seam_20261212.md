# Darby’s exterior barrier extends to finite automata reading the numeric labels

The [minimal-ideal seam proof](https://github.com/eliottcassidy2000/math/commit/efd3bacab42db9482d77aa47887071f837f54b7c) covers arbitrary transition monoids on the three marks. Here the transition for a symbol may depend **arbitrarily on its actual integer label**. For any fixed finite transition monoid and such maps for the three marks, a finite palette reading all six processed exterior runs and the exact numeric interiors still has a monochromatic triangle on Darby's actual Γ₁ graph. This also allows any fixed finite family of automata by direct product. It does not cover unbounded memory or computations that compare arbitrary stored labels outside a fixed transition monoid.

## Homogeneous labels with every required divisibility

Write h_u(n),h_t(n),h_b(n) for the three monoid images at label n. Along n=j! one triple of images recurs infinitely often, since the monoid is finite. Denote its three fixed values U,T,B and let H be that subsequence. For *every* modulus L, H contains arbitrarily large multiples of L. Merely choosing an infinite homogeneous set would not ensure this: that is why the factorial step matters. It remains to build the seam using only zero residues for the selectors, rather than using incompatible nonzero residues from separate blocks.

Choose a sufficiently large L divisible by the eventual periods of U, R=TF, and V defined as follows. Let F be the idempotent eventual value of U on sufficiently large multiples of its period; let E be the corresponding eventual value of R; put V=E B. These elements are defined before L is chosen, so there is no circularity. Make L large enough that exponents L−2 and L−1 are in the stable ranges as needed. Use only labels in H divisible by L. In particular all selectors can be arbitrarily late as required.

Every complete spare ω² block now has value V: all finite countdowns h_i are large multiples of L, so U^h_i=F; the number s of ω segments is a large multiple of L too, so its value is R^s B=E B. Set e=V^L and g=V^(L−1). In the eventual cyclic group of V, e is the identity and g inverts eVe. The element e is physically a program of exactly L spare blocks, g of L−1.

## All corners, and the budget that makes zero-residue top selectors possible

Take positive p,q,k,p−q that are sufficiently large multiples of L. The active preparation is P=TF, as ordinary padding lengths are differences of multiples of L and can be made large. The preparation followed by the exact B itinerary is P'=TFTF. The closing corner is Q=F R^(s−2) B, with s the top-of-block segment count, a large multiple of L. Its value is fixed even as its numeric selector increases, since s−2 stays in one eventual residue. Thus P F=P, F Q=Q, and W=P'Q=R^s B=V. A C continuation can be paused and resumed across P',Q using a partial ordinary segment of positive residual length, with all chosen selectors in H.

Use the same concatenation as the earlier seam proof:
- A outer runs: B g P and Q e.
- B complete/wildcard batches: B e, g P, Q e, e.
- C batches: B e, g P', Q e, e, g P', Q e, e.

These are literal monoid products. The complete seam cancels as e g P' Q e=e. The four exterior runs on the second endpoint therefore all have values (B e,g P',Q e,e), on each of the three pair projections; the two first-endpoint runs have common values B g P and Q e. The extra exact flanks do not change these, by P F=P and F Q=Q.

Crucially *every* g-program is paired on its own vertex with one active V block. Its L−1 spare blocks plus that active block total exactly L. Each e-program already has length L. Thus every vertex's planned top block count is a multiple of L. Its top selector can be a larger multiple of L in H, and the surplus is filled by repeating its final e-program. All other selectors and ordinary labels are chosen successively larger in the same homogeneous reservoir. No nonzero selector residue is needed.

## The finite color obstruction with exact numeric interiors

For the given palette, first take the finitely many interior shapes used by the [finite shift-graph argument](https://github.com/eliottcassidy2000/math/commit/efd3bacab42db9482d77aa47887071f837f54b7c), scaled by a large multiple of L. Fix the common exterior tuple obtained above, and apply ordinary finite-arity infinite Ramsey finitely many times to the exact increasing interior label tuples of those shapes in H∩L N. Thin to a common infinite set, assigning arbitrary colors to impossible tuples just as in the prior proof. This does not interfere with residue control: all needed selectors have zero residue, and the set remains unbounded. The same shift-graph conflict therefore gives the monochromatic triangle.

This strengthens the finite-state obstruction without touching the strict exact-length shifts of actual Darby triangles. A reader with finitely many states may feed in a label however it likes; if the only retained effect of that label is one transition in a fixed finite monoid, those effects can be homogenized without breaking the ordinal countdown. Erdős #592 remains open.
