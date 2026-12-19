# Exact odd-period alignment for two periodic trinomial wings

This is a prescribed-source problem for a linear cellular-automaton kernel over F₂. It concerns the *contribution of the two wings*, not the full state or predictions for the interior. It isolates the two clocks in [Fermat's late-half calculation](https://github.com/eliottcassidy2000/math/blob/c24ba7aa82f7cbbb15c860f51196ca0d04925855/research/fermat-rule30-late-dyadic-half-edge-annihilator.md).

Let L=1+X+X⁻¹. At each time t there can be a source at x=±(t−j), for 0≤j≤W, with arbitrary independent coefficients b_{±,j}(t) periodic with common period q from some fixed time on. For C>W in that periodic range, read the contribution of sources from C≤t<2C at x=0, time 2C, and call it E(C). For W≥1, let p=2^ceil(log₂ W). Then

    E(C)=E(D) for every choice of q-periodic source waves
      iff C≡D mod lcm(q,p).

For W=0 both contributions are zero and there is no test. With a prescribed odd modulus P and any target read residue a, choose a large C with 2C≡a (mod P) and choose D=C+lcm(q,p,P). Both reads have the target residue and the whole wing contribution matches without any premise on the interior. More sharply, the displayed increment in cut is the least positive one that guarantees both properties for all such source waves.

## Proof and optimality

Write t=C+r and Q(z)=1+z+z². The source at distance j from either wing tip contributes

    b_{±,j}(C+r) · [z^(j−1−2r)] Q(z)^(C−1−r)

with negative degrees interpreted as zero. Hence only 0≤r≤(W−1)/2 matter and all coefficients are in degrees 0,…,W−1. Since Q^p=1+z^p+z^(2p), equal cuts modulo p give identical coefficients. Equal cuts modulo q give identical source phases.

If C and D disagree modulo q, enable only one wing at j=1 and at residue t=C modulo q. At j=1, only r=0 contributes and its coefficient is always one, so the two reads distinguish the cuts. If phases do agree but C and D disagree modulo p, order them C<D, put v=v₂(D−C), and take j=2^v+1≤W. Use a constant unit source on just this ray. The r=0 coefficients differ by one: the first nonconstant term of Q^(D−C) is exactly z^(2^v), and the unchanged factor has constant coefficient one. All r≥1 compare lower degrees and agree. Thus both clocks are individually necessary even before choosing the odd output residue.

In the public single-seed comparison in the linked note, one can use its period bound q=2^(W+1) after its stated transient, so the kernel clock p already divides the wing clock. For any specified odd P the wing comparison therefore works in a same-residue pair at cuts separated by 2^(W+1)P. This says only that the contributions of those marked strips match; it does not assert anything about the unmarked interior or give a full-output identity at arbitrary cuts.
