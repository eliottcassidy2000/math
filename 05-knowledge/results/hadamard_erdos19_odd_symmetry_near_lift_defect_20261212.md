# Odd symmetry forces errors on every difference orbit in a near lift

In the [odd-order sign projection](./hadamard_erdos19_odd_multiplier_norm_sign_compiler_20261212.md), exact solutions project to orbit-constant solutions. The same formula reads the **syndrome of an imperfect assignment**, yielding quantitative deterministic obstruction even without solving the XOR equations.

Index the paired-difference constraints by unsigned quotient differences and let e_c(s) be 1 if a signing s fails constraint c. For any odd-order affine automorphism group Γ of the unsigned block, put s^Γ(x)=product_(γ∈Γ) s(γx). Then
```
e_c(s^Γ) = XOR_(γ∈Γ) e_(γ c)(s)
         = parity of failures in the Γ-orbit of c.
```
The first identity holds because each equation is a product requiring −1 and |Γ| is odd. The second holds because each orbit element appears |Stab(c)| times, an odd multiplicity. Thus the projected syndrome is constant on every orbit, and each bad projected orbit requires at least one genuine error before projection.

**Transitive case.** If Γ acts transitively on marks, the projected signs are all equal. They fail every paired-difference constraint (both competing pairs have equal sign product). Consequently **every Γ-orbit of unsigned differences contains an odd number of original errors**, for every assignment. In a prime quotient m, a transitive affine stabilizer of a nontrivial biplane block has size r: translate to its average fixed point (|Γ| divides m−1 and is invertible mod m); a noncentral mark has trivial stabilizer and therefore orbit size |Γ|. The full stabilizer is odd by the no-reflection argument, and acts freely on unsigned nonzero differences because a unit multiplier fixing such a difference is ±1. Hence any near lift has at least
```
(m−1)/(2r) = (r−1)/4
```
failed difference classes. At r=9 this forces one failed class in each of the two nine-row orbits, giving the lower bound two without a cut-rank computation. For nontransitive blocks one can instead minimize the number of violated constraint orbits in the reduced sign system; this bounds original defect from below, and weighting the same violations by orbit sizes supplies an attainable upper bound.

This is a syndrome-parity statement, not Hamming-distance preservation by averaging. It explains why a symmetric exact no-lift test can have a quantitative near-lift consequence.
