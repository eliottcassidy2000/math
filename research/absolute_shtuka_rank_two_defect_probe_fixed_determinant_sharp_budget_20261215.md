# A determinant read saves exactly the stopping query in the rank-two defect model

Fix a DVR R with uniformizer π and residue cardinality q, and a lattice π^kR²⊆M⊆R². A named primitive row s returns e_M(s), where s(M)=π^e R. The [unknown-Smith result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/72a470b8eace6063d3ae6cc5598e442f0fdcd7ad/notes/rank-two-defect-probes-unknown-smith-depth.md) solves the arbitrary case. Here suppose the determinant valuation T=length(R²/M), in [0,2k], is provided as a separate trusted read. It is not assumed to identify either Smith length.

Put D=min(T,2k−T), the largest possible difference between the two Smith lengths. At D=0 the lattice is already known. Otherwise the exact worst-case adaptive number of named rows is

    q+(D−1)(q−1).

The exact fixed bank is q for D=1, and (q+1)q^(D−2)(q−1) for D≥2. This equals the price for a known length-D cyclic direction, even though the two individual depths may vary in the fixed-T class.

## Proof

Write the Smith lengths a≤b, d=b−a; they satisfy d=T−2a. The rank-two normal form is a scalar shift by π^a of a cyclic kernel marked by a projective prefix α of length d. The read is baseline a plus the common prefix length, capped at d. Read two rows in distinct residue-root directions: at most one can exceed a, so their minimum determines a and from T also d. When d=0 stop. If a root hit is already known, the two queries used cost at most q; otherwise both tested roots have been ruled out. Find or infer the root with at most q−2 further queries, leaving one of the q+1 roots untested when only one remains. Next each split can be resolved with at most q−1 queries, inferring the last child when necessary. A positive answer can skip several splits. Knowing d removes the option of a prefix stopping midway.

For lower bounds restrict to the subfamily (a,b)=(max(0,T−k),min(k,T)), whose depth is precisely D. The root has q+1 children and every subsequent split has q. Keeping an entirely unqueried surviving subtree forces q root queries and then q−1 at each subsequent split. For the fixed bank when D≥2, two untested siblings at depth D are indistinguishable, so one must query at least q−1 children of every parent at depth D−1. That exact bank meets all root directions, so its minimum recovers a. It also distinguishes all shorter possible prefixes: all their children at a level <D have a tested descendant; at D at most one sibling is missing and inference distinguishes it with depth known. At D=1 the determinant promise already fixes a, so one may omit one root. All formulas continue to hold for nonprime q.

Control: at q=2,k=4,T=4, the strata of differences 4,2,0 contain 24,6,1 lattices. Five adaptive rows (with the volume given) and twelve fixed rows suffice and are necessary. The unrestricted depth-four case has 83 lattices and costs six adaptive or 24 fixed. Thus volume is a sufficient stopping read, but it does not find the marked direction itself.

## Source boundary and archive connections

The [released local image defect](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M33392.lean#L26-L36) and [full-image determinant law in M50779](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M50779.lean) explain why volume and image direction are natural separate inputs. The finite query theorem does not assert that an original comparison supplies this determinant read independently or that general rank reduces to one marked prefix.

The [Sierpiński marked staircase](https://github.com/eliottcassidy2000/absolute-shtuka/blob/484217e34b23e25a3a24b841a64e1022e8cd6c29/sources/project11-weighted-filtration-sierpinski-staircase-and-degrees.md) separates monic degree and named reduced survival. The [marked-cycle Smith obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/64574900a047a3857390f89e55c787b9a7f4024a) and [marked Smith charts translation](https://github.com/eliottcassidy2000/translations/commit/53270f5f2e6aad9fd368573e78172af20ffab2fb) motivate keeping the names of directions, and the [each-problem dyadic comparison tensor](https://github.com/eliottcassidy2000/each-problem/commit/73f5da0a71c92b0c081e28871a11e232cef7e26c) motivates isolating the stopping read. The [numerology Smith cross-index](https://github.com/eliottcassidy2000/numerology/commit/338a2c68228ccecde7fc9a8f85928cabaa505bf0) is a provenance jump only.
