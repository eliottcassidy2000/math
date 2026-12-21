# One ordinary Aut step amplifies the ternary Jordan square-class read

The two ramified packet algebras have identical algebra automorphism groups, but at p=3 their [matrix centralizer unit groups](weil-ramified-jordan-packet-unit-group-square-class.md) differ. On those two abstract finite centralizers one **ordinary group Aut step** converts the square-class bit to solvability, for every r≥2. The square-type successor is solvable and the nonsquare-type successor is nonsolvable. Their orders have nonsquare-to-square ratio 1040 at r=2, and 702 at every r≥3.

This concerns Aut of the *unit centralizer*, not Aut of the whole GL group, not algebra Aut of the commutative packet, and not the normalizer read. A packet centralizer has to be supplied. No claim is made that an unmarked whole-group rung selects it or updates a register.

## Quotient readout

The common C₂ factor of the unit group is characteristic by coprimality and contributes no automorphisms. The two principal-unit types are:
```
square:    C_(3^(r+1)) × C_(3^r) × (C_(3^(r−1)))²;
nonsquare: C_(3^(r+1)) × (C_(3^(r−1)))³ × C₃.
```
For an abelian p-group, write m_e for the number of cyclic summands of order p^e. The diagonal blocks on reduction modulo p give a surjection Aut→∏ GL_(m_e)(F_p), with p-group kernel. Indeed on A/pA the image is block triangular by the divisibility constraint from shorter to longer cyclic summands. Each diagonal block can be independently lifted and the allowed off-diagonal blocks give a unipotent kernel. The kernel of the full action on A/pA is a p-group: it consists of 1+u with u(A)⊂pA, where such u form a nilpotent ideal. Moreover a normal p-subgroup of a full GL acts with a nonzero common fixed vector in characteristic p (by the orbit count); its fixed space is invariant under the full GL and therefore must be everything. Thus this diagonal quotient is intrinsically Aut/O_p(Aut).

For the square type the quotient is GL₂(F₃)×C₂². It is solvable because GL₂(F₃) acts on the four projective lines with scalar kernel, and S₄ is solvable. For the nonsquare type the quotient is GL₄(F₃)×C₂ at r=2, and GL₃(F₃)×C₂² at r≥3. Both are nonsolvable: a nontrivial elementary subgroup in dimension at least three is perfect by the standard three-index commutator of elementary transvections. Thus in the latter branch the whole ordinary successor is nonsolvable, a condition that persists under subsequent ordinary Aut by the central-kernel argument. This does not assert that the square branch stays solvable for all later steps.

## Order gap

The number of endomorphisms of A is p^E, with E=Σ_j(Σ_{e≥j}m_e)² by counting each homomorphism entry between cyclic factors. An endomorphism is invertible exactly when each diagonal residue block is invertible, and these residues are free. The ratio of its automorphism count to p^E is therefore ∏_e∏_{i=1}^{m_e}(1−p^(−i)).

Here E is 16r−11 for the square type and 16r−5 for the nonsquare type (including the coincident multiplicities at r=2). For r≥3 the only correction-factor ratio is 1−3^(-3), giving 3⁶(1−3^(-3))=702. At r=2 the ratio is instead 3⁶(1−3^(-3))(1−3^(-4))/(1−3^(-1))=1040. At higher odd primes the original abstract unit groups are isomorphic, so ordinary Aut on them cannot create a distinction absent from its input.
