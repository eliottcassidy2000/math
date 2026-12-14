# The unmarked Tate splice over an arbitrary p-adic field

Let K/Q_p be finite, with fixed uniformizer π, residue cardinality p^f and principal-unit group U₁. Write the split Tate parameter q=π^m ωu with m>0, ω Teichmüller, and u∈U₁. Retain the full Galois action, cyclotomic line as a subgroup, and Weil pairing into fixed roots of unity; do not label the line pointwise.

**Result.** The full prime-to-p system followed by a p^k module with k>v_p(m) fixes m and ω exactly. The remaining ambiguity is the single explicitly generated subgroup
```
[u'/u] ∈ ⟨[u^(p^ν)]⟩ in U₁/U₁^(p^k),
ν=k−v_p(m) if p is odd; ν=max(3,k−v_p(m)) if p=2.
```
This holds over ramified K and with p-power torsion in U₁. All paired rails together recover q itself. It is a full Galois-module statement, not a statement about fixed-point counts or an absolute shtuka.

## Proof of the splice

By [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf), the level-N extension of Z/N by μ_N has Kummer class [q]∈K×/(K×)^N. A paired comparison that preserves the line as a subgroup has upper triangular matrix with diagonal (a,a⁻¹). Equivariance is exactly [q']=[q]^(a²), up to the coboundary supplied by the upper-right entry. Conversely a square relation of this form constructs the paired line-preserving isomorphism. The all-level statement uses the same formula over Z_ℓ.

The tame ambiguity over K is Littlewood's [residue-Frobenius refinement](https://github.com/eliottcassidy2000/math/commit/df70bd890130d166b40c7e4626f98c2c06ba4739) of [Hadamard's Q_p rule](https://github.com/eliottcassidy2000/math/commit/3e370b8beaefa74bcb2357021bb54444c4575f36). Namely m'/m=p^(2a) and ω'=ω^(p^(2a)), with a∈Z, while the principal units are invisible. The valuation coordinates outside p leave only a p-power ratio, and the square condition rules out odd exponents at some coefficient prime by quadratic reciprocity. The same scalar acts on the residue-unit Kummer coordinates. Unlike over Q_p, this can change the residue unit: in the unramified cubic extension of Q₂ a primitive seventh root is sent to its fourth power for m'=4m.

At level p^k, the tame Teichmüller factor is uniquely p-divisible and the quotient K×/(K×)^(p^k) has exactly the valuation coordinate and U₁/U₁^(p^k). The valuation comparison fixes min(v_p(m),k); if this is <k, equality of the tame p-power ratio forces m'=m, hence also ω'=ω. The square multiplier must then be 1 mod p^(k−v_p(m)). For odd p the permissible multipliers are all 1+p^νb modulo p^k, since any such unit is a square. For p=2, a square unit is exactly 1 mod 8 at k≥3, and the square group at k<3 is trivial. Thus the permitted multipliers are still precisely 1+p^νb modulo p^k with ν as stated. Acting on the unit quotient amounts to multiplying by a power of [u^(p^ν)]. This proves both directions, including torsion: no identification of U₁ with a torsion-free logarithmic lattice was made.

If v_p(m)≥k, the valuation is invisible on the wild rail, so the remaining allowed thicknesses are the members of its tame orbit whose valuations are also ≥k. The principal-unit rule in this case is simply the entire unit-square orbit in U₁/U₁^(p^k), without the extra valuation congruence.

Over Q_p at odd p this specializes to [Hadamard's exact exponent precision](https://github.com/eliottcassidy2000/math/commit/df64b813315251610721f8329d6ec0700780f055): if u=(1+p)^c, it reads c modulo p^min(k,k−v_p(m)+v_p(c)). Over Q₂ write u=ε·5^c with ε∈{±1}; the sign is already fixed by an odd square and the exact exponent precision is 2^min(k,ν+v₂(c)). Thus three low exponent digits can be rigid even when the valuation congruence alone would predict fewer. Over ramified K, in any decomposition of U₁ into a finite cyclic p-power torsion factor and free Z_p directions, the ambiguity is a single shared scalar shift across all coordinates, not independent errors. Example: if u is primitive p^a torsion, its exact torsion component is fixed as soon as k≥a and ν≥a.

At all p-levels, m'=m forces the square scalar to equal 1 in Z_p, so u and u' have equal classes in every principal-unit quotient. These quotients separate U₁, by the p-adic logarithm on a sufficiently deep unit subgroup and the finite torsion factor. This proves exact recovery.

## Trace contrast and archive controls

The [eñe/Witt paper](https://arxiv.org/html/2606.01395v2), Section 6, obtains the Newton and ghost reads from logarithms of characteristic series. On each Tate Galois element the two diagonal entries are χ and 1 whatever the Kummer class. Hence characteristic reads, and all their tensor-product, symmetric-power and exterior-power traces, still cannot see this extension. The lift here retains a paired integral module, not a polynomial in return traces. No global height or comparison theorem is claimed.

Archive controls: [the hidden cubic ramification triangle](https://github.com/eliottcassidy2000/math/commit/14528d99bb5f9784545213b854ebf9f559980273) distinguishes a split fiber from its ramified data; [the older quintic Tate lifts and Pollock orbit packets](https://github.com/eliottcassidy2000/math/commit/5f0dad9ebf4043a5e8beaab8f54d20a29d3d0632) separate local agreement from uniform lifting; [the CM harmonic truncation](https://github.com/eliottcassidy2000/math/commit/7f331c46e5b3e43c80c752dd2b89f8d7967012ac) is a distinct finite precision read, not a transfer of its congruences into Kummer cohomology.
