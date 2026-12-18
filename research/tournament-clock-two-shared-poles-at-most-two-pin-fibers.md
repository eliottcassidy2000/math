# At most two common bridge poles leave at most two labeled reconstructions

The [polarized residue peel](./tournament-clock-multiport-polarization-recovers-pin-bridges.md) resolves any pole at which the chain of consecutive free sites has a break. The [common-block spectrum](https://github.com/eliottcassidy2000/math/blob/8eb8de9606eb33e3172320234d6baddcfa6c717c/research/tournament-clock-universal-dark-poles-common-block-spectrum.md) classifies universal darkness, but a common interior-bridge pole can obstruct the residue peel even if it is visible to some source. Here the relevant count is the number of poles shared by **every interior bridge**, not just the universally dark ones.

Suppose there are at least two labeled free sites, the full polarized response is known, and at most two poles are common to every interior bridge. If an adjacent pair of free sites has no bridge, this common pole set is empty. Then all physical pinned speeds are unique when the common set has at most one member; with exactly two there are at most **two** labeled configurations compatible with the read. This improves the general [factorial determinant fiber](./tournament-clock-budget-bridge-factorial-finite-inverse.md) in a low-coincidence regime without a free endpoint.

## Recover the missing endpoint diagonals at zero

Peel every non-common pole by a free-chain component with a safe end. Those residues are fully labeled. Pick the first interior bridge, whose mixed-column rational entry is observed directly. At a remaining pole t let its observed off-diagonal residue be c_t≠0, and let a_t,b_t>0 be that bridge's two unknown diagonal residues. Each local residue is rank one, so a_t b_t=c_t².

At λ=0, **the individual bridge contribution is already known** from the unweighted physical Dirichlet block A_L, regardless of all speeds: it is the two-end response of A_L⁻¹ multiplied by the square of the bond coupling. Thus subtracting the already isolated modes at zero leaves two specified numbers A_0,B_0:
```
 Σ_t a_t/t = A_0,    Σ_t b_t/t = B_0.
```
With one unknown pole these two equations immediately identify its two endpoint diagonals. With two, put x=a_(t1)/t1 and K_i=(c_(ti)/ti)². Then 0<x<A_0, the other left diagonal is A_0−x after normalization, and
```
 K_1/x + K_2/(A_0−x) = B_0 .
```
The function is strictly convex, tending to infinity at both ends, so it has at most two roots. Equivalently clear denominators to get a quadratic. Every solution fixes both endpoint diagonals at each remaining pole of this first bridge.

## Propagate the marked split

At each shared pole, subtract the recovered bridge's right diagonal from the measured diagonal at the next interior free site. This determines the next bridge's left diagonal, and its observed nonzero cross residue determines the right one by rank one. Continue along the whole chain. At the two outer free sites the leftover residues go to the exterior pinned blocks. Use all known complete one-end Weyl functions to peel the physical masses and verify the entire response and clipping constraints. Some candidates may fail these final checks. The procedure does not require either exterior block's poles to be separated in advance.

With three or more common interior poles this zero-frequency step alone generally has free variables: the normalized left residues must live on a positive simplex and satisfy one strictly convex level-set equation. The higher physical recurrence can still reject most or all candidates; the result is not a claim that all such level-set points are realizable as clocks.
