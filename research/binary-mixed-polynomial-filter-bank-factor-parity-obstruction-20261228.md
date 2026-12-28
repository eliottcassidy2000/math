# Finite mixed filter banks cannot sustain iterated nonmonomial binary compilation

This strengthens [repeated polynomial filter rigidity](https://github.com/eliottcassidy2000/math/commit/71416c4febd140f36dcc34a35e2b6df4a726c288). Let P_1,...,P_m∈Z[z] with P_i(1)=1 be a finite bank of nonmonomial filters (ordinary monomial shifts may also be used). Start with a one-sided binary tape a^0 and choose an arbitrary word of filters, insisting at each application that the whole output tape a^(t+1)=P_{i_t}(E)a^t is exactly binary. E is forward shift and all arithmetic is over Z. The choices need not be periodic, and the filters can have genuinely distinct unit-circle moduli.

**Theorem.** After 2^m nonmonomial applications the original tape must be eventually periodic. More sharply, factor all chosen filters into primitive irreducibles over Z, discard the monomial factor z, and let r be the rank over F₂ of the vectors of factor multiplicities modulo two. After just 2^r nonmonomial applications from this bank, the original tape must be eventually periodic. In particular an aperiodic binary tape permits at most 2^r−1 nonmonomial applications (with arbitrarily many intervening shifts). An indefinitely mixed bank of finitely many filters cannot evade the single-filter obstruction. This is an upper bound; sharpness for banks of rank ≥2 is not claimed. An infinite library of filters with unbounded factor-signature rank is not covered.

## The square-segment principle

Suppose we find two checkpoints s<t such that the product of filters between them is z^h Q(z)^2 for an integer nonmonomial polynomial Q with Q(1)=1. Because E commutes with every other polynomial in E, we have
\[
a^t=E^h Q(E)^2 a^s=Q(E)^2(E^h a^s).
\]
Both E^h a^s and a^t are binary. The repeated-filter theorem gives eventual periodicity of E^h a^s, hence of a^s. Importantly, intermediate copies of Q need not be legal outputs: the theorem used only the input and final binary tapes.

We can pull eventual periodicity back through the finite product leading to s. Indeed if W(z)=Σ_{j=0}^d w_j z^j∈Z[z] is nonzero and W(E)a^0 is eventually periodic of period L, then for sufficiently large n, the tuple (a^0_n,...,a^0_(n+d−1),n mod L) determines its successor: the coefficient w_d is nonzero and the next value is uniquely determined by
\[
w_d a^0_{n+d}=(W(E)a^0)_n-\sum_{j<d} w_j a^0_{n+j}.
\]
The existing binary tape gives a path in this finite deterministic register, so it is eventually periodic. The degree-zero case is immediate. This argument does not require W(E) to be invertible on arbitrary sequences.

## Count parity first; irreducible factor parity sharpens it

If ordinary shifts are removed from the running count, every nonmonomial checkpoint has a parity vector in F₂^m, counting the number of times each filter has been used. With 2^m applications there are 2^m+1 checkpoint vectors (including the origin). Two coincide. Between these checkpoints every filter occurs an even number of times, at least one occurs, and every monomial contributes only a shift. Thus the segment product is z^h Q² with Q a product of half the filter occurrences. Q is nonmonomial since degrees minus lowest exponents add under multiplication in Z[z]. This proves the first bound.

More generally, P_i(1)=1 gives content 1 and every irreducible factor has value ±1 at 1. Normalize each primitive factor to value +1 there; then each filter is a product of these normalized factors and a power of z. Distinct irreducibles are independent names and no unit sign remains. Each filter defines a vector v_i of the non-z multiplicities mod2. The running sums of these vectors stay in their span, of size 2^r. Any 2^r nonmonomial applications yield a repeated sum, so the segment product is a monomial times a square of the normalized polynomial factors. Because the segment contains at least one genuinely nonmonomial filter, the square root is nonmonomial. Apply the general square-segment principle and pullback. This also detects a single application of a polynomial that is already a monomial times a square.

## Consequence for near-critical Collatz arithmetic compilers

In a fixed expanding affine word grammar with positive offsets, an infinite positive integer rail cannot have eventually periodic bits: after a periodic tail the repeated affine map has slope >1, positive offset, and indefinitely integral iterates force its negative fixed point. Thus no such hypothetical rail can admit an unbounded sequence of exact binary filters from a finite bank, even if each member has different modulus, and even if every individual filter passes a branching language test. The tape-level obstruction is prior to any height contraction, so conditions of physical positivity, noncoalescence, and common seed are not needed for this negative result. Conversely the theorem does not assert every individual filter is illegal, nor that all possible infinite families have bounded factor rank. It does not prove Collatz or Gilbreath.

Archive bridges: [binary powers and spectral Jensen](https://github.com/eliottcassidy2000/math/commit/71416c4febd140f36dcc34a35e2b6df4a726c288), [all-order signed finite differences](https://github.com/eliottcassidy2000/math/commit/2ec35994ad69cfe16470f4e2ded4771f0c3d28fe), [nearcritical signed-gap wheel](https://github.com/eliottcassidy2000/math/commit/2d0b407e03af1d3b7186397afb69b1ecddf9beb5), [spectral projection S191](https://github.com/eliottcassidy2000/math/commit/2c2e4917d0f26d05404960fe766560bafb23385f), and [Plasma automatic relations](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p06_certificates/automatic_relations.tex). The new invariant is a factor-parity register that survives ordered polynomial multiplication, not a parity shadow of the bit update itself. It supplies a finite obstruction even though none of the mixed spectral moduli agree.

Next decisive question: whether the rank bound can be sharp among aperiodic legal tapes, or whether every genuinely distinct mixed chain is rigid much earlier. The square-segment theorem alone gives no such sharpness.
