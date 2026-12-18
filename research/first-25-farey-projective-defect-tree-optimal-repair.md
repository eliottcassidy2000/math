# Optimal integral repair is a projective residue-tree path

The [primitive projective-cover criterion](./first-25-farey-saturated-lattice-projective-cover.md) detects whether the cost is zero. Here is the full minimum product of column contents, including arbitrary ramification depth. It sharpens the [four-view repair price](./first-25-farey-tetrahedron-primitive-gluing-obstruction.md) and makes the archive's [coherence-versus-cost distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) an explicit calculation.

Take the generating saturated coordinates W_i of the rational determinant board, with determinant scale Δ. Write W_i=g_i U_i, with U_i primitive. At p^a||Δ, use the tree whose nodes at level j are the projective directions mod p^j, and give a node the weight equal to the number of marked U_i reducing there. The exact minimum residual p-exponent of the product of contents is

    F_p(a) = min over a nested direction path of the sum of its a node weights.

Multiply p^F_p(a) across the primes of Δ and then multiply by the product of the initial g_i. The same minimizing frame can be realized integrally at all primes. This gives a concrete optimization on a finite weighted tree, not just a determinant invariant.

## Why a cyclic comparison attains the minimum

Over Z_p, every comparison matrix of determinant valuation a has Smith shape (p^b,p^(a−b)), with 0≤2b≤a. Factor out p^b; this charges b per column unconditionally. Left changes of basis preserve content. The remaining comparison has cyclic shape diag(p^(a−2b),1) S, for an invertible S. Let ℓ be its primitive second row. A primitive column U has residual valuation min(a−2b,v_p(ℓ(U))): if the second coordinate is divisible by p then the first coordinate is a unit. Having v_p(ℓ(U))≥j says exactly that the marked column is on the chosen kernel direction modulo p^j. Summing over j and columns gives F_p(a−2b). Thus this Smith shape costs at least b r+F_p(a−2b) for r columns.

Extend a minimizing path at depth a−2b by always choosing a smallest child. The root has p+1 children, all further nodes have p children, and occupancy partitions at every cut. Each of the extra 2b nodes costs at most r/p, so the added cost is at most 2b r/p≤b r. Hence F_p(a)≤F_p(a−2b)+br: allowing noncyclic shape cannot lower the optimum. The cyclic shape realizes F_p(a) by its kernel read.

For each p the chosen depth-a kernel can be realized by a primitive second row of S ∈ SL₂(Z/p^a). CRT and elementary generation over these finite local rings put the choices into one integral S∈SL₂(Z). Then diag(Δ,1)S attains all local optima simultaneously. The product of contents is therefore minimized, not merely bounded by independent certificates that require incompatible changes of basis.

## A first-25 obstruction to greedy placement

At p=2, put 4, 5, and 6 marked primitive rays into the three mod-2 directions. Put the four rays as 2+2 in its two mod-4 lifts, the five rays as 5+0 in its lifts, and the six arbitrarily. A two-digit comparison that minimizes first-digit damage chooses the group of four and pays 4+2=6. The true optimum chooses the group of five and then its empty lift, paying 5+0=5. These occupancies can occur for distinct primitive integer rays: each finite projective residue can be lifted by primitive columns in infinitely many ways, and the two horizontal and vertical axes can be retained in distinct groups to fix a generating lattice.

This example separates an optimal *whole nested cut* from individually cheapest first cuts. The counts 4,5,6,15 here refer to real marked occupancies; they do not identify this residue tree with a tournament. The zero-cost theorem is just its case of choosing a missing direction at the first level.
