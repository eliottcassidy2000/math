# Proper-power Frobenius classes control the rational-base transfer loss

For the [directed cyclic-to-class transfer](https://github.com/eliottcassidy2000/math/blob/f76a281d73b9545a1b255c3b516bdeec209f069f/research/chebotarev-joint-ramification-residue-degree-capacity.md), now restrict the base to K=Q. Let G=Gal(L/Q), H=<σ> of order n, E=L^H, and z=|C_G(σ)|. Let f_* be the least f≥2 for which there is a g∈G of order nf with g^f conjugate to σ. If no such f exists set f_*=∞.

Then the lower-side transfer loss **after multiplication by n** is at most
```
z/f_* · π(x^(1/f_*)) + n · log|disc E|/log 2,
```
with the first term zero if f_*=∞. The abelian analytic input and the original upper discrepancy are unchanged. Use the minimum of this bound and the earlier joint bound when appropriate. More precisely, for any rational p unramified in L and a chosen Frobenius g, the number of primes in the cyclic count at residue degree f≥2 is **exactly z/(nf)** if ord(g)=nf and g^f is conjugate to σ, and zero otherwise; it enters the loss only for p^f≤x. This is not a new analytic estimate on the distribution of the powering classes.

## Proof

The [source union in M50899](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M50899.lean#L90-L112) covers untransferred cyclic primes by nonprime rational norms or by ramification in E/Q. Restrict the union to primes actually counted by the cyclic Frobenius condition. For a prime p unramified in L, primes of E correspond to orbits of g on G/H, the residue degree being the orbit length f. The Frobenius over E at the coset tH is t⁻¹g^f t in H; it does not change when t is replaced by another representative of the right H-coset since H is abelian.

A counted orbit has t⁻¹g^f t=σ. Its length f divides ord(g), and ord(g^f)=ord(g)/f=n. Conversely, if ord(g)=nf and t⁻¹g^f t=σ, then tHt⁻¹=<g^f>, so the orbit length is exactly f. There are z conjugating elements t when the conjugacy test passes. Each qualifying coset has n representatives and each orbit has f cosets, giving z/(nf). Summing the coarse maximum over p≤x^(1/f_*) gives the first term.

If p ramifies in L/Q, a prime of E above it counted by the cyclic unramified condition has e(L/E)=1 at its chosen extension, so e(E/Q)=e(L/Q)>1 in the tower. All such primes divide the absolute different of E and are charged only once. The discriminant bound used in [the original directed ledger](https://github.com/eliottcassidy2000/math/blob/3eeb6c7842173e6496a4fd9b47e436eacf365585/research/heraclitus-chebotarev-directed-cyclic-transfer.md) caps their count by log|disc E|/log 2. Combining the two disjoint cases proves the bound.

## Scope checks

In S₃ neither a transposition nor a 3-cycle has a proper-power root of the required order, so there is no unramified residue-degree loss for these classes. In S₄ a double transposition has f_*=2, because a 4-cycle squares to it; z=8 gives just two degree-two cyclic primes at such a rational Frobenius, rather than the generic six allowed by d_E/2. In C₉ a generator of the order-three subgroup has f_*=3, giving a cube-root rather than square-root cutoff for the unramified term. All three calculations concern the transfer, not the abelian estimate invoked by it.

The marked information is the common powering orbit, the centralizer multiplicity, and the inertia location. Counting every degree-two ideal before retaining these labels loses both the proper-power obstruction and the class-size divisor. See [marked Frobenius, one height, and missed interactions in the gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The restriction to Q matters: over a general base K, a prime of K can already have a nonprime rational norm before passing to E.
