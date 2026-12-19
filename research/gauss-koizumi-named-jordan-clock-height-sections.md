# Named Jordan clocks for arbitrary matrix seams

This complements the [integral power-and-norm formula](./gauss-koizumi-twisted-cycle-power-and-norm.md) and [formal seam clock](./koizumi-universal-seam-clock-and-integral-norm.md). Work over an algebraic closure of F_p but retain the actual shift z, not just the underlying vector space. For each seam Jordan block J_e(λ), and each α with α^m=λ and α^n=1, the one-shore strip cokernel has one named Jordan block at α of size

    min(e p^v_p(m), p^v_p(n) − 1[α=1]).

Discard blocks of size zero. Multiplicities are per seam block; coincident roots are not independent phases.

Proof: on a seam Jordan block choose a cyclic vector for H. As an Fbar_p[z]-module the m lifted slots are cyclic on that same vector at slot 0, with sole relation (z^m−λ)^e. A monic quotient of degree me has exactly the correct size, so there is no missing relation. The window adds W_n(z)=(z^n−1)/(z−1). In characteristic p the root multiplicities in the first relation are e p^v_p(m); in the second they are p^v_p(n), except one removed at 1. Taking their gcd gives the presentation. Over F_p itself group conjugate roots into the corresponding irreducible factors.

If n divides N, the named reduction of the height N strip onto height n splits over F_p **iff no previously nonzero named block lengthens** (new blocks may appear). In the same cyclic basis each map is the canonical quotient of the local block at α; blocks from different seam summands are diagonal under the map. The map k[u]/u^B → k[u]/u^b with B>b>0 cannot split: any image of 1 in a section is congruent to 1 mod u^b and hence is a unit, which is not annihilated by u^b in the source. Off-diagonal sections cannot fix this, by including and projecting onto that named summand. Conversely identical old blocks split, and irrelevant new blocks can be ignored. The extension field test descends because equivariance and the section equation are a system of linear equations over F_p.

Example over F₂, m odd: H=I₂ and H=J₂(1) have the same eigenvalues. From n=2 to N=4, the α=1 register for I₂ keeps two blocks of size one. The shear lengthens one block from one to two, so only the identity admits a shift-equivariant section. This is a result about a marked finite seam, not integer Gilbreath height or an arithmetic shtuka.