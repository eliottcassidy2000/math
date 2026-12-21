# All collision counts at the named retirement seam

**PROVED in the sparse host.** In the uniform spanning tree of the union retirement core, let C count the singleton names that carry two retained edges. A named triple cannot occur, because its three local edges form a triangle. The exact named sampler of [Hardy](https://github.com/eliottcassidy2000/math/blob/f9ed661cd4bcefcc1df9a4db8d1cea40d2ccb264/research/hardy-erdos600-union-seam-exact-named-tree-sampler.md) yields a closed law for all C, not just whether there is a collision. Write a for the active dimension, κ=(a−1)/(1−2^(1−a))−1, D=(κ+1)(κ+3), and g(u)=1+3(u−1)/D. Then
    E[u^C] = (u/a) g(u)^(a−1)
           + (1−1/a) (κ²+4κu+3u²)/D · g(u)^(a−2).

For every fixed k≥0,
    a^k P(C=k) → [z^k] e^(3z)(1+5z+3z²).
For k≥1 the same leading constant applies to P(C≥k). In particular there is one collision with probability 8/a+O(a⁻²), but two or more have probability asymptotic to 45/(2a²). These distinguish the ordinary-name and two exceptional-name effects, which are invisible in the unmarked tree counts.

## Separation of the two exceptional names

Apply the sampler with all edge weights one and put a factor u on each local two-edge outcome. An ordinary name has three equally weighted two-edge outcomes among total weight D, and thus PGF g(u). Coincident exceptional names, with probability 1/a, force exactly one local collision and leave a−1 ordinary names. If the exceptional names differ, their aggregate unnormalized local PGF in the sampler is
    (κ+3u)²+2κ(κ+3u).
The first term comes from the (x,y) choice, where either chosen name can draw a two-edge outcome. The second is from (x,z) and (y,z), where N_z allows only a singleton. Divide by 3D to get (κ²+4κu+3u²)/D. Ordinary names remain independent of this local aggregate.

Since κ=a−2+o(1), substituting u=az makes the ordinary factors converge locally uniformly in z to e^(3z). The two prefactors converge to z and 1+4z+3z². The sum gives the displayed coefficient limit; local uniform convergence permits extraction of any fixed coefficient. Evaluation at z=1 bounds E[a^C], and hence P(C≥k+1)=O(a^(−k−1)). At a=2 the exact PGF is (1+9u+6u²)/16; its constant term agrees with the no-collision formula.

An additional marked limit: conditional on exactly one collision, the asymptotic source proportions are 1/8 from coincident exceptional names, 1/2 from a double draw at a distinct exceptional name, and 3/8 from an ordinary name. These constants come from the three disjoint contributions of order a⁻¹ (one, four, and three). In each source the pair of carriers at the colliding name is uniformly one of {xy,xz,yz}, because the two-edge monomials have equal local weights. The latent source partition is a statement about this sampler, not an intrinsic classifier of the whole observed tree.

The named collision law belongs to the [three-carrier seam](https://github.com/eliottcassidy2000/math/blob/657977437da3da33defe7d6a15f5b155d1ad5386/research/erdos600-retirement-tree-three-carrier-seam-law.md) in the retirement witness. It neither recovers hidden cube interiors nor resolves unrestricted Erdős #600.
