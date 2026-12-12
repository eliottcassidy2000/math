# The six exact Darby lengths can be read jointly with arbitrary exterior mark automata

The [all-six exact-length proof](./kaczynski_erdos592_darby_all_six_exterior_lengths_exact_interior_labels_20261212.md), independently [Hadamard's joint Ramsey proof](https://github.com/eliottcassidy2000/math/commit/603f6123eacdbadcb27b01c80d95347dba678d24), allowed a finite **group** fingerprint of each exterior. The [arbitrary finite mark-monoid obstruction](./hadamard_erdos592_darby_arbitrary_finite_monoid_exterior_20261212.md) did not include exact lengths. These two proofs can be combined, but not by separately homogenizing their respective observations. The noninvertible split corners have a different residue vector. Subtracting that vector consistently from the six normalized counts restores one common Ramsey tuple.

**Theorem.** A finite palette on Darby's actual Γ₁ cannot avoid a monochromatic triangle if it reads jointly all six exact exterior lengths, all exact numeric interior labels and marks, and the six separate exterior products in arbitrary fixed finite monoids on the mark alphabet {u,t,b}. This includes arbitrary noninvertible finite automata on the exterior marks. It does not include transitions depending on the actual unbounded exterior labels *jointly with all exact lengths*.

## Make the split corners repeatable without a global reset

Combine the six mark automata into one finite transition monoid. Choose a large D such that for each monoid element all sufficiently large powers with the same exponent modulo D agree and its positive sufficiently large multiple-of-D powers are idempotent. Choose all free **selectors** in residue 0 mod D; this is a congruence condition, not a requirement that exterior selectors lie in the eventual Ramsey set. Choose all positive shift labels and differences sufficiently large multiples of D.

Use the fixed-block version of the [local inverse seam](./hadamard_erdos592_darby_finite_numeric_alphabet_exterior_20261212.md). A late complete spare block has value W=(T F)^D B with F=U^D in the stable range. Put e=W^D and g=W^(2D−1), taking D large enough for all the stable identities. Then eg=ge=g and gWe=e. The complete active block is cut as P'Q=W, with P=TF and P'=TFTF; Q is the closing remainder in a fixed residue. The actual batch words on A,B,C have products:

    A: B g P, Q e
    B: B e, g P, Q e, e
    C: B e, g P', Q e, e, g P', Q e, e.

The two C breaks are legitimate pauses in a finite countdown. The adjacent four-batch merges use gWe=e. The extra A ordinary flanks are absorbed at P and Q because their powers equal F on the appropriate side. Thus all three exterior monoid tuples are equal, without supposing a reset, commutativity, or a unit at either paused corner. Blocks charged to each top selector sum to 0 mod D: in that count an e program has D blocks, a g program 2D−1, and an active block one. Excess top blocks occur in e programs, as in the proof of the fixed-block seam.

## The new residue calculation

A complete spare block has length 1 mod D: its number of finite segments and each ordinary countdown length are 0 mod D, and its closing box supplies 1. Therefore the lengths of e and g programs are 0 and −1 respectively; the lengths of P,P',Q are 1,2,−1. The displayed tuple gives these ordinary-length residues in **every** edge projection:

    first endpoint outside lengths: (1,−1)
    second endpoint four runs:     (1,1,−1,0).

For example the second B run of AB contains gP plus B's exact interior itinerary of length 2p+1, giving residue 1. For AC and BC the corresponding C merges give the same residues by addition; neither assertion depends on the reader's monoid having any length homomorphism.

With the normalization X,Y1,Y2,Y3,Y4,P of the [six-count proof](./kaczynski_erdos592_darby_all_six_exterior_lengths_exact_interior_labels_20261212.md), these six coordinates now have residues

    (2,1,2,1,1,1).

Subtract this fixed vector before placing the coordinates in one infinite Ramsey set of positive multiples of D. This keeps every shared scalar equality intact: X(BC)=Y2(AB) uses two coordinates of residue 2, and P(BC)=Y4(AB) two of residue 1. The A and C total identifications are within a coordinate of one residue. For an individual edge the same ordered roles as before still apply, because one can choose each successive free number arbitrarily large.

## Tuning does not destroy the noninvertible fingerprints

For a cut at the end of a full-block program, tune a final complete finite countdown in an e block after all other contributions and any top surplus. Changing that selector by a positive multiple of D in the stable range changes the length by the same amount and keeps the monoid value. Use this at B1, B3, B4, C1, C3, C4, C6, C7 and the final A total. For the two initial preparations (A and B2), vary the left active countdown selector in residue zero, keeping the required exact interior flank; this adds to the preparatory portion and preserves P. For the C2 and C5 batches ending at P', tune the **first completed finite countdown within the P' portion**. Open the second countdown after it with a freshly large selector, consume a fixed sufficiently long multiple of D before pausing at the same P' product, and later finish with the prescribed Q. The actual value of that second selector does not change how many labels are consumed before the pause. Its closure length need not be fixed early; the ensuing e block gives a free correction for the later C3 or C6 cut. This is the additional freedom required in the split-box model.

All tuned selectors are exterior, including the first left selector of an active itinerary. The exact interior labels themselves can be selected in the common homogeneous set above the running clock. At the first right-interior selector the required residue is zero, because the right itinerary length is a chosen multiple of D. Therefore the [common chronological tuple](./kaczynski_erdos592_darby_all_six_exterior_lengths_exact_interior_labels_20261212.md) (six shifted coordinates interleaved with all exact interior labels) remains valid. Apply its finite shift-graph and Ramsey argument with the common monoid tuple. This gives an actual monochromatic Γ₁ triangle, not an equality of its six exact raw lengths.

The next unresolved class involves unbounded exterior numeric labels or their joint arithmetic with the tuned counts: requiring the exterior selector that realizes a prescribed exact length to lie in a separate sparse homogeneous numerical set would not be justified. The unrestricted ordinal relation remains open.

Archive routes: [the five-exact-length normalization](./riemann_erdos592_darby_five_exact_exterior_lengths_20261212.md) supplies the coordinates, [the two paused C boxes](./euler_darby_split_boxes_defeat_endpoint_monoid_and_group_fingerprints_20261212.md) force the split corners, and [the distinct integral winding vs parity layers](./kaczynski_golay_torus_every_integer_winding_and_exact_23_inventory_20261212.md) provide another example where keeping an integral lift requires preserving, not re-normalizing away, its finite boundary charge.
