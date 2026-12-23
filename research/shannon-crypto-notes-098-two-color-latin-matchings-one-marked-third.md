# Two-color Latin matchings and one marked third-color seam

Source [000098](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000098-sum-of-permutations-indifferentiable/README.md) motivates an addition-table transversal puzzle. This is ordinary Latin-board combinatorics, not a simulation scheme or applied cryptographic method.

Let G be a finite group, X,Y subsets of equal size, and distinct a,b∈G. Make the bipartite board whose allowed edges xy=a or xy=b have colors a,b. Set ℓ=ord(ba^−1). Every vertex has degree ≤2; each component is a path (including isolated vertices) or even cycle. Every cycle has exactly 2ℓ vertices: along successive alternating color pairs the row value is multiplied by ba^−1 or its inverse, and the orbit first returns after ℓ steps.

A perfect matching exists iff every path component has even vertex count. Such a path forces its unique alternating matching, all edges of the same color. Let A_0 be total a-edges of these forced matchings, and c the number of cycles. Each cycle has exactly two perfect matchings, one entirely a, one entirely b. Thus the full generating polynomial for number of a-edges is
    z^A_0 (1+z^ℓ)^c.
The exact inventory lies on a single residue class mod ℓ, with binomial multiplicities. Fractionally convexifying the two matching choices on each cycle fills the entire real interval [A_0,A_0+cℓ], and in particular can pass integral inventory counts that no actual matching attains. This identifies the missing divisibility register in a two-color balanced board. No harder general transversal problem is being assumed solved.

## Third-color defect of multiplicity one
Now G is finite abelian, X=Y=G, and exactly one matching edge has a third color c ≠a,b. Let d=b−a, ℓ=ord(d), r=|G|/ℓ and H=<d>. If c−a∉H, no matching exists. Indeed after replacing column y by a−y, the a,b edges stay in their cosets of H, while the sole c edge connects two different cosets; row and column counts on each coset cannot balance.

If c−a=j d with 1≤j≤ℓ−1 (distinct colors imply j≥2), fix the row carrying c. Its coset has a unique completion. Rotate that row to 0 in Z/ℓ. The c edge goes 0→−j, the a edges i→i, and b edges i→i−1. The only way to repair the occupied column −j and missing column 0 is to move −j→−j−1→...→0; all other edges in the coset are identities. More explicitly the b choice is forced at the newly occupied column's own row, until the chain reaches the missing column, and any further b choices would have to create a full b-cycle, impossible after removing the c row. This uses exactly ℓ−j b-edges and j−1 a-edges. Each other coset independently chooses all a or all b.
Thus for the sole c-row allowed anywhere, the generating polynomial counting b-edges is exactly
    |G| z^(ℓ−j) (1+z^ℓ)^(r−1).
In particular the congruence B≡−j mod ℓ, which follows from comparing total board labels in the abelian case, is sufficient here, not merely necessary, provided the exponent lies in [ℓ−j, ℓ−j+(r−1)ℓ]. The endpoints are automatic for an integer B∈[0,|G|−1] with this residue.

This is a finite precise three-color repair: one marked edge moves the residue rail, but cannot link distinct group cosets. It relates Zsigmondy's order mechanism, cyclic seam gluing, and the user's Latin/tournament perspective in an exact limited model. For more than one third mark, cross-coset moves must themselves form a balanced circulation; the current theorem does not assert sufficiency of that condition.

## Archive roots
- [crossed-leaf-fans-and-relative-hub-permutation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossed-leaf-fans-and-relative-hub-permutation.md)
- [cap-set-unique-midpoint-two-page-matching.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap-set-unique-midpoint-two-page-matching.md)
- [balanced-regular-template-matching-defect.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-regular-template-matching-defect.md)
Crossed leaf fans encode a marked Moore return as a permutation; the two-color board makes the permutation cycles literal. Unique midpoints in a ternary cap product require matching unused pages; here the single third mark consumes one alternating coset loop. Balanced regular template matching defect separates internal census from Hall's condition; here even an exact fractional inventory can miss a residue rail. Peer connection: the named cyclic phase and boundary gluing results ask which return maps survive on every overlap; the marked third edge here gives an explicit affine translation chain and a count of all completions.
