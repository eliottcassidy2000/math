# Sharp precision for clock lifts whose only error is augmentation

The [long false Frobenius lifts](https://github.com/eliottcassidy2000/math/blob/945d8143717bc251b118971169e9da7f8b6adfe8/research/nemenyi_rule90_frobenius_precision_exponential_lower_bound_20261214.md) make every nontrivial character pass exactly and leave the error entirely at the trivial character. That mechanism has an exact ceiling. On a cyclic clock D=p^h over Z_p, among integral specimens with nonzero binary/mod-p seed of zero augmentation and *only* trivial-character error, the maximum passing exponent is
`D−h` for odd p and for binary h≤2, and `3D/2−h` for binary h≥3.
Both ceilings are attained by the linked constructions. This does not imply the same upper bound for arbitrary approximate lifts with nonzero errors at nontrivial characters.

## Every-shell exactness makes the top value a radical

Let σ(J)=J^p and write y_k=U(ζ_(p^k)) for compatible roots, y_0=U(1). Exactness off the trivial character gives y_(k−1)=y_k^p, so y=y_h lies in K=Q_p(ζ_D) and y^D=y_0∈Q_p. It cannot be zero unless all character values, and then U itself, vanish. A nonzero seed of zero augmentation has y_0 divisible by p, so v_p(y)>0.

For a Galois automorphism g write g(ζ_D)=ζ_D^(a_g) and g(y)/y=ζ_D^(c_g). The latter exists since y^D is rational. Commutativity gives
`(a_τ−1)c_g = (a_g−1)c_τ mod D`.
For odd p choose τ with a_τ−1 invertible mod p. Multiply y by a power of ζ_D to arrange c_τ=0. The relation forces every c_g=0, so the modified y is rational and v_p(y) is an integer.

For p=2,h≥3 use τ with a_τ=−1 and g with a_g=5. The relation gives c_g≡−2c_τ mod D/2. The order of g is 2^(h−2), so its cocycle sum forces c_g divisible by 4: the geometric sum of those powers of 5 has 2-valuation exactly h−2, by the repeated factors 1+5^(2^j). Hence c_τ is even, and multiplying by a power of ζ_D again makes c_τ zero. Now every c_g is divisible by D/2, so every conjugate ratio is ±1 and the square of the modified y is rational. Thus v₂(y) is a half-integer. For h=2 the adjacent-shell rule is already y²∈Q₂ with y∈Q₂(i); y must be rational or i times a rational, so its valuation is integral. For h=1 the top field itself is Q₂.

## Integrality budget and the exact precision

For shell k≥1 the rational projector has denominators dividing p^(h−k+1); the trivial projector has denominator p^h. If v_p(y)≥2, then v_p(y_k)=p^(h−k)v_p(y)≥2p^(h−k). Each y_k, an element of Z_p[ζ_(p^k)], can then be represented by a polynomial with all coefficients divisible by p^(h−k+2). The corresponding projected shell is divisible by p in the original group ring, as is the trivial term. Hence U would have zero seed, a contradiction. The largest allowed valuation is therefore 1 in the integral cases and 3/2 in the half-integral case.

The remaining error is (y_0^p−y_0) times the trivial projector. Since v_p(y_0)=Dv_p(y)>0, its coefficient valuation is exactly Dv_p(y)−h. The constant-shell construction gives v_p(y)=1, and the binary quarter-turn construction gives v₂(y)=3/2. This proves sharpness in the specified class, including the eleven passing digits on the eight-clock. It explains why those examples do not in themselves exhaust the full finite recognition problem: a better false seed on a larger clock would require retaining another conductor's error too. It is a finite integral comparison, not global arithmetic descent or an absolute shtuka.
