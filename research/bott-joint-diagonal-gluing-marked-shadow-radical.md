# Joint Bott-model gluings with fixed low-two-bit labels

Start with the [binary-shadow and lift classification](https://github.com/eliottcassidy2000/math/blob/3d4b00da4e350f9bf495d792ea3fa64be08eba39/research/bott-eight-free-gluing-and-binary-shadow-classification.md). Take a phase-cancelled diagonal form Q_p(x)=Σ p_i x_i²/8 on (Z/4)^(2m), with m≥1 and all p_i odd. Compare any number of other individually phase-cancelled forms obtained by adding 4 on a named *even-weight* mask D_j. A joint gluing means one physical subgroup L metabolizes every form, not separate choices in each chart.

## The joint rank rule

For a lifted word x with binary shadow c, the difference Q_(p+4D)(x)−Q_p(x) is (D·c)/2 mod 1. Thus nothing changes in the lift equations; the new condition is exactly C⊂D_j^⊥ for every j, where C=L mod 2. On E=1^⊥ over F₂, set q(c)=(Σ p_i c_i)/2 mod 2. Its polar form is the usual dot product. The phase hypothesis gives q(1)=0, so both descend to the nonsingular even-dimensional space V=E/⟨1⟩. Let W be the span of the marked masks in V. Now C/⟨1⟩ is precisely a totally singular subspace of W^⊥. Each such binary shadow of rank r still has exactly 2^[1+r(r−1)/2] physical lifts by the cited result.

Let R=W∩W^⊥, d=dim R, and let 2s=dim(W^⊥/R). Then the largest possible rank r of C is:
- **q vanishes on R:** 1+d plus the Witt index of the nonsingular quadratic quotient W^⊥/R.
- **q is nonzero on R:** 1+(d−1)+s.

Indeed, choose a complement S to the radical in W^⊥. If q(R)=0, the whole radical can be added to any lifted totally singular subspace of the quotient. If q(R)≠0, every singular space intersects R in ker(q|R); its projection to S is symplectically isotropic and has dimension at most s. Conversely, for any such isotropic s-space, q restricted to it is linear. Add a suitable multiple of one radical vector of q-value one to each member to kill that linear value. Add the entire (d−1)-dimensional kernel in R. This realizes the bound. All smaller positive image ranks occur by taking subspaces containing 1. The invariant factors are still (Z/4)^r × (Z/2)^(2m−2r).

In particular a **joint free** gluing exists exactly when the base quadratic space V is split and W is itself totally singular: for a free lift, U=C/⟨1⟩ is a singular Lagrangian, so W⊂U^⊥=U; conversely in the split space any totally singular W extends to a singular Lagrangian.

## Exact number at each rank

Put u=r−1. In the vanishing-radical case sum over j+k=u
```
gaussian(d,j) · TS(S,k) · 2^[k(d−j)],
```
where TS(S,k) counts k-dimensional totally singular subspaces of the quadratic complement. In the nonzero-radical case the summands are
```
gaussian(d−1,j) · IS(S,k) · 2^[k(d−1−j)],
```
where IS counts symplectically isotropic subspaces. To see both, choose the j-space in the radical, choose the projected k-space, and count its graphs into the radical modulo the j-space. In the second case the singularity equation fixes one graph coordinate and leaves all remaining coordinates free. Multiply the sum by 2^[1+r(r−1)/2] to get the count of common lifts. These formulas include S=0 and the zero projected space. If an explicit TS or IS count is needed, grow an ordered independent basis; at depth i the number of new eligible vectors is 2^i times the number of eligible nonzero vectors in the orthogonal quotient, then divide by |GL_k(F₂)|. For TS the nonzero count in a nonsingular 2s′-space is 2^(2s′−1)±2^(s′−1)−1, by its Gauss sum; for IS it is 2^(2s′)−1.

## Four labels distinguish the tests

Take p=(1,1,7,7), so V is split, and flip the first two + labels by adding 4: p′=(5,5,7,7). Both charts have their aggregate phases cancelled and each is individually free-gluable. But the even mask D=(1,1,0,0) has q(D)=1, so the common form can only use rank-one shadow; it has type Z/4×(Z/2)² and exactly two physical lifts. For an opposite-sign mask, e.g. D=(1,0,1,0), q(D)=0 and the shared rank-two shadow is unique, with four common free lifts. Thus a common third mark cannot be inferred from two separate free certificates. In the metagraph tiling packet (1,1,1,5), archived as [three singleton fibers and one five-fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-four-tiling-fibers-square-sum-graceful.md), V itself is anisotropic, so the damage is earlier: even the base chart has only rank one and exactly two lifts. This treats the fiber sizes as given labels, not as a theorem assigning a quadratic linking form to the tournament metagraph.

Compare [the signed CRT wedge](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md): a second chart contributes a constraint on a shared choice, rather than another independent existential. This is a joint diagonal-form result and no topological Bott or arithmetic descent claim.
