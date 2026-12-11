# Geometric Hilbert 12: finitely many CM curves still miss a local inertia direction

**PROVED** (relative to classical complex multiplication and class field
theory). Let K be neither rational nor imaginary quadratic. A finite-type
flat separated Λ-model whose geometric generic fiber is a finite disjoint
union of smooth proper positive-genus curves and points cannot generate
K^ab by its ray-periodic points. The same applies if one also allows
the smooth affine curve components in the
[affine-curve obstruction](hilbert12_lambda_smooth_affine_curve_obstruction_20261211.md).
This does not address proper genus zero, singular curves, or higher
dimensions. It is compatible with the constructions over Q and
imaginary quadratic fields in
[Borger–de Smit, section 8](https://arxiv.org/pdf/1809.02295).

## 1. A proper genus-one component is CM, and its translations are finite

Pass to one finite normal field F splitting the geometric components
and furnishing origins on the genus-one components. Spread the smooth
proper components and the origins outside finitely many primes.
For rational primes p completely split in F, the good prime lift
preserves each component: after reduction over F_p the Frobenius
preserves the connected special-fiber components, so the component
assignment of the generic morphism is the same. Its degree on a
proper curve is p in characteristic zero as well: pull back a
fixed positive-degree line bundle and use the constancy of degrees
in the smooth proper family. On a component of genus ≥2, degree p
is impossible by Riemann–Hurwitz.

On a genus-one component a self-map is a translation followed by
an endomorphism of its elliptic curve after an origin is chosen.
A degree-p endomorphism is not multiplication by an integer, whose
degree would be a square. Thus the curve has CM by an order in
an imaginary quadratic field M, which can be included in F.
In particular the specified non-CM level-11 curve cannot be a
component of such a model: this obstruction concerns actual
geometric endomorphisms, not a formal comparison of local
crystalline matrices or choices of Hodge line.

The translation can be removed for one lift f of degree p by
choosing a fixed point as origin: f−identity on differences is a
nonzero isogeny, hence the affine map has a fixed point over a finite
extension. Include it in F and write this f as α. For a different
good split lift g=β+t commuting with f, evaluating f g=g f at
zero gives (α−1)t=0. The translations for **all** such lifts thus
lie in one fixed finite torsion subgroup. For a ray-periodic point
choose any good split prime away from its modulus so a positive
iterate of its lift fixes the point. This is allowed by the
periodic monoid action in Borger–de Smit. Writing the iterate in
the same coordinate gives (β^k−1)x torsion. Since deg β>1,
β^k−1 is a nonzero isogeny, and its inverse image of torsion is
torsion. The finite change of origin works uniformly over all
conductors, not just conductors avoiding the originally chosen f.

## 2. One finite enlargement makes the entire torsion tower abelian over M

For each component the Weber values of its torsion belong to
F M^ab by the main theorem of CM
([Clark–Cook–Stankewicz, section 3](https://arxiv.org/pdf/0907.2499)).
One may first use an isogeny from a maximal-order CM curve; a
torsion point has a torsion preimage under that isogeny, and the
isogeny itself is defined after a finite enlargement. The Weber
function has fibers the orbits under the finite group U of
origin-preserving automorphisms. One cannot infer from just the
bounded size of each fiber that the whole torsion tower has bounded
degree. The following two marks make that inference valid.

Choose nonzero torsion marks A and B of distinct prime orders,
larger than the degrees of the nonzero differences u−v with u,v∈U.
Both have trivial U-stabilizer. Enlarge F by their coordinates and
by the finite data defining the Weber map and the automorphisms.
Any Galois element over F M^ab fixes both marks and every torsion
Weber value. For a primary torsion point P, choose a mark of
different prime order, say A. The element sends P+A to u(P+A)
for some u∈U because it fixes the Weber value. Comparing the
coprime primary parts gives uA=A, hence u=1 and P is fixed.
Every torsion point is the sum of its primary parts. Thus after a
single finite enlargement the whole torsion tower is in F M^ab.

Therefore the combined periodic field of finitely many such
components is contained in

    F · Q^ab · M_1^ab · ... · M_s^ab,

for a single finite normal F. The affine and point components
only require the already included cyclotomic factor and enlargement
of F. This CM statement is a cap on the fields, not the assertion
that the full tower over the original ground field is abelian.

## 3. A paired inertia element kills every imaginary quadratic factor

The following field obstruction is independent of geometry.
For any such F and any finite collection of imaginary quadratic
subfields M_i of F, the displayed composite does not contain K^ab
if K is neither Q nor imaginary quadratic. Enlarge F normally if
needed, to contain μ4 and the fourth roots of a finite set of
generators of O_K^× including the torsion units. Take an odd
rational p completely split in this enlarged F. Label its primes
in F by g∈G=Gal(F/Q) using the orbit of one prime, and let
H=Gal(F/K). The primes in the set H are exactly those over the
chosen prime 𝔭 of K. Fix a complex conjugation j∈G
(with j=1 allowed when F is totally real); every imaginary
quadratic character sends j to −1.

Give every prime of F over p the same tame inertia element τ_g,
meaning the global Artin image, in Gal(F^ab/F), of the idele
whose unique nontrivial component is the same unit of Z_p^× at
that place, chosen primitive modulo p. Consider

    τ_1 τ_j (τ_g τ_(g j))^(−1),

where {g,g j} avoids H. Such a g exists: if [K:Q]>2,
H∪Hj has size at most 2|H|<|G|; if K is real quadratic,
j∈H and either other coset works. For each M_i both pairs give
one prime over each of that field's two p-primes. Local norm
maps at these completely split places identify the chosen unit
with the same unit at the target prime. By norm compatibility
of Artin reciprocity the displayed element restricts trivially
to every M_i^ab. It restricts trivially to Q^ab too, since the
two pairs contribute the same total, with multiplicity even
if j=1.

On the other hand the one-prime ray class group of K modulo
𝔭 has inertia quotient F_p^×/image(O_K^×).
All global units in its denominator are fourth powers modulo p
by the choice of F. Thus the chosen local generator has an
inertia character of exact order four; extend that character
from this subgroup to the finite ray group using Q/Z. The
corresponding finite abelian extension L/K is unramified at
the other primes over p and the chosen generator acts with
order four at 𝔭. On L the displayed product acts once
or twice by that generator: 1 indexes a prime over 𝔭,
j indexes another one exactly if j lies in H, and neither g nor
g j does. Both exponents are nonzero modulo four. Compatibly,
the product is nontrivial on FL, which is contained in F^ab.
Hence L cannot be in the composite cap.

For instance the local pattern in a real quadratic K is two
equal inertia contributions over one of its p-primes and zero
over the other. A quadratic test would cancel that pair, whereas
an order-four test detects it. This is why a quadratic
ramification-only argument does not suffice uniformly once CM
quadratic factors are allowed. For an imaginary quadratic K
itself the two pairs always hit both K-primes; the obstruction
correctly does not rule out the usual CM construction.

**Relation to the wider dictionary:** this is an exact local-to-global
loss under a common finite family of quadratic views. It is
analogous to missed joint coordinates in the tournament and
carry-clock quotients, but the mechanism here is the norm of
split inertia ideles and an order-four character. It neither
constructs nor rules out an absolute shtuka in general.


## 4. The sharp field-cap criterion, including missing CM types

In fact the composite cap contains K^ab **if and only if**
K=Q or K equals one of its imaginary quadratic fields M_i.
The forward noncontainment argument also yields a linear diagnostic
for more general finite collections of subfields.

Keep an initial finite Galois F containing all fields in question.
For any subfield L⊂F let W_L be the rational span of the indicators
of the left cosets of Gal(F/L) in G. These are exactly the functions
constant on the sets of split F-primes lying above a given L-prime.
Set W=W_Q+Σ_i W_(M_i). If the indicator of H=Gal(F/K) is not in W,
there is an integer vector (b_g) orthogonal to W but with
s=Σ_(g∈H) b_g≠0. Choose a local tame character order m>|s|. Enlarge F
by μ_m and m-th roots of the global unit generators of K, taking
a Galois closure. The same vector can be used by assigning each
coefficient to one lift of its original index to the larger Galois
group; projection to all the existing subfields is unchanged.
At a rational prime completely split in the enlarged field, use
the product of the split inertia ideles to the powers b_g.
Orthogonality to W says their norms cancel prime by prime in all
the proposed caps, but at the selected K-prime the Artin exponent
is s. The one-prime ray class argument makes its order m and hence
detects s. This proves noncontainment without requiring a prior
bound on the ramification degree of the detecting extension.

For imaginary quadratic M_i, W is the span of the constant function
and their sign characters. If 1_H belongs to this span, H is normal
because characters are class functions. Moreover 1_H is invariant
under translation by every element in the common kernel of the
characters, so G/H is an elementary abelian 2-group. On this group
the identity indicator has a nonzero coefficient at every character.
If its rank is at least two, the two independent nontrivial
characters required in the span are both odd under complex
conjugation. Their product is even and nontrivial, hence missing
from the allowed imaginary-quadratic span. If the rank is one,
its single nontrivial character has to be one of those actually
present, which gives K=M_i; rank zero is K=Q. The converse
containments in these cases are immediate from the cap itself.

Thus over an imaginary quadratic base a curve-model construction
using honest genus-one components must include the **base CM type**,
unless some other kind of component supplies fields outside these caps.
A family of finitely many different imaginary quadratic torsion
towers cannot replace it even when their compositum contains K.
