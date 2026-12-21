# Prime multiplicity automatically excludes its own torsion

The [four- and six-shore classification](https://github.com/eliottcassidy2000/math/blob/f78dd834af7a7e22dbadfb5f4ca7419af976ba1f/research/gilbreath-even-shore-crown-c3-c5-multiplier-contrast.md) assumed that the multiplier prime does not divide the group order. This assumption is automatic whenever the multiplicity p is prime and |A|=p+1.

Let G be finite abelian, and let A^- C=J+p[0], where C complements the disjoint opposite shore. In the group ring over F_p we have A^- C=J. Multiply by (A^-)^(p−1). Since the augmentation of A is p+1≡1, multiplication by A^- fixes J in this ring. Frobenius gives (pA)^- C=J modulo p, where pA is the pushed-forward multiset, retaining collisions. The integer coefficients are nonnegative, congruent to one, and their sum is |G|+p. Thus there is exactly one site z carrying all p units of excess:
```
(pA)^- C = J+p[z].
```
This step does not need multiplication by p to permute characters. The original convolution has nonzero eigenvalue at every character (p away from the trivial character, |G|+p there), so convolution by C can be canceled over Q[G]. We obtain pA=A−z as literal multisets.

All differences of A are consequently in pG. If pG were proper, A would lie in a single coset of pG. Summing the original comparison over any nonzero coset in G/pG then gives (p+1) times an integer equal to |pG|. But augmentation of the original equation gives |G|≡1 mod(p+1), so this is impossible. Therefore pG=G and p does not divide |G|. Centering A by division by p+1 is legitimate because gcd(p+1,|G|)=1; doing so makes (p+1)z=0, hence z=0. Thus the prime is an honest centered multiplier after all.

Consequently the prior size-four and size-six classifications on odd abelian groups now hold unconditionally: only C13 and C31, respectively, one affine class each. For composite multiplicity the excess after the Frobenius step can occupy several sites, so this proof does not assert an automatic torsion exclusion there.
