# Frozen flow: two rotations give torus-knot torsion, and their residue shadows give codes

**PROVED:** the integral rotation model and a uniform cyclic branched-cover
homology formula for coprime torus knots; the local Jordan and inversion
readouts; the shared primitive-orbit and semigroup formulas.
**FINITE-EXACT:** Smith calculations and the extended code weight tables.
The classical topological and coding identifications are cited. No
transfer to the missing Moore graph or Chan–Pak is claimed.

## Inheritance across the archive

The [March trefoil and 3-manifold experiments](../knot_3manifold_23.out)
noticed how different readings of the $(2,3)$ knot retain different data.
[THM-1926, the tournament Euler product](../../../01-canon/theorems/THM-1926-tournament-zeta-euler-product-over-strong-core.md)
uses primitive closed walks; [THM-2317, the Alexander fiber fan](../../../01-canon/theorems/THM-2317-alexander-fibre-fan-and-prime-marked-gordian-quotient.md)
retains the prime-marked connected-sum factors and gives the $T(2,7)$
module. The [old half-tiling and cut/cycle comparison](../../../07-reflections/the-half-tiling-is-an-abelian-square-complex-the-metagraph-is-an-anti-LTC-and-cut-cycle-is-alexander-duality-kps.md)
also warns that a genuine cubical structure need not give a local test
for the final tournament reconstruction. The new move is to compute
the integral group after **closing time**, not just to compare
trace polynomials or recycle an old numerical pattern.

## 1. Freeze two rotations by identifying time $m$ with time zero

For $n\ge2$ define
$$
V_n=\mathbb Z^n/\mathbb Z(1,1,\ldots,1),
$$
with the cyclic shift $\sigma_n$. For coprime $p,q\ge2$, the
Alexander lattice of $T(p,q)$ is
$$
V_p\otimes V_q,\qquad t=\sigma_p\otimes\sigma_q .
$$
These are quotients by constant vectors, not a claim that the
integral space splits into the rational character lines.

Here is a proof of the integral identification. The torus knot
group presentation $x^p=y^q$ has abelianization $x\mapsto t^q$,
$y\mapsto t^p$. In the infinite cyclic cover, the first boundary
is $(t^q-1,t^p-1)$. The two geometric sums
$(t^q-1)/(t-1)$ and $(t^p-1)/(t-1)$ generate the unit ideal:
apply the Euclidean algorithm to $t^q-1,t^p-1$ and cancel their
common $t-1$. Thus the kernel of the first boundary is free
cyclic with first coordinate $(t^p-1)/(t-1)$.
The $x$-coordinate of the Fox derivative of $x^p y^{-q}$ is
$\sum_{i=0}^{p-1}t^{iq}$, so the coefficient on that kernel
generator is
$$
\Delta_{p,q}(t)=\frac{(1-t^{pq})(1-t)}
{(1-t^p)(1-t^q)}.
$$
This gives the cyclic module $\mathbb Z[t,t^{-1}]/(\Delta_{p,q})$
in the [Fox calculus presentation](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/fox3.pdf).
The tensor of the two rotation quotients is also cyclic as a
module: starting with one coordinate pair, simultaneous shifts
reach every pair by CRT. Its characteristic polynomial is
$\Delta_{p,q}$, since the eigenvalues are products of a
nontrivial $p$th root and a nontrivial $q$th root. Thus there
is a surjection of the displayed cyclic module onto the tensor.
Both are free abelian of the same rank, proving the identification.

For the $m$-fold **cyclic branched cover** $\Sigma_m(T(p,q))$,
the classical [cyclic-cover rule](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/fox3.pdf)
is to impose $t^m=1$ on this module. Equivalently, in the
fibered model the mapping torus of the $m$th monodromy has
a degree-one time class plus the monodromy coinvariants;
branched meridian filling kills that time class.
Put $g=\gcd(p,m),h=\gcd(q,m)$, $P=p/g,Q=q/h$.
**The exact result is**
$$
H_1(\Sigma_m(T(p,q));\mathbb Z)
\cong\mathbb Z^{(g-1)(h-1)}
\oplus (C_P)^{h-1}\oplus (C_Q)^{g-1}.
$$
In fact the time identification first turns the coordinate grid
into a $g$ by $h$ grid: the rotation subgroup factors into the
two coordinate subgroups because their orders are coprime.
The inherited column relation is $P$ times the whole column,
and the row relation is $Q$ times the whole row. In each free
coordinate lattice choose the all-ones vector as the first
element of a unimodular basis. The common row/column corner
is killed by both $P$ and $Q$, hence vanishes; the two wings
give the cyclic summands and the other rectangle is free.
This computes the groups, not just their determinant where
the determinant happens to be nonzero.

Some exact old-number controls:

| Knot | Number of turns $m$ | First homology |
|---|---:|---|
| $T(2,3)$ | 2; 3 | $C_3$; $C_2^2$ |
| $T(2,63)$ | 2; 6 | $C_{63}$; $\mathbb Z^2\oplus C_{21}$ |
| $T(2,21)$ | 6 | $\mathbb Z^2\oplus C_7$ |
| $T(2,7)$ | 6 | $C_7$ |
| $T(3,7)$ | 21 | $\mathbb Z^{12}$ |
| $T(2,11)$ | 5; 10; 11; 22 | $0$; $C_{11}$; $C_2^{10}$; $\mathbb Z^{10}$ |

So the **same six-turn freezing** produces $63/3=21$ and
$21/3=7$ as torsion orders, with the lost finite directions
turning into two free ones. This is a different mechanism
from the [index-three two-state transfer lattice](../two_state_binary_torsion_lattice_20261130/README.md):
that quotient at period six also has $C_{21}$ but only **one**
free direction. The common number without its free rank would
misidentify the flow. The [63-cycle Moore scaffold](../moore_cycle_dictionary_57_61_63_20261130/README.md)
has an independent two-detour mechanism, not a branched cover.
The same six-turn probe also separates the two actual
[plane-model cusp knots](../catalan_torus_knot_fixed_field_20261129/RANK-AND-PLANE-KNOTS.md):
$T(5,8)$ gives $C_5$, whereas $T(2,9)$ gives $\mathbb Z^2\oplus C_3$.
The smoothing's $(2,11)$ companion instead gives $C_{11}$.
These are groups of the individual knot covers, not a claim
about branched covers of the combined plane boundary link.

## 2. The same rotation in characteristics two and three

For odd $n$ the Alexander action of $T(2,n)$ on $V_n$ is
minus the shift. In characteristic two that sign disappears;
the norm-line quotient identifies canonically with the
zero-sum word space, using the constant line complement.
More generally, in characteristic $\ell$, write $n=\ell^a u$,
with $\ell\nmid u$. The shift polynomial is
$$
\frac{s^n-1}{s-1}
=(s-1)^{\ell^a-1}
\prod_{\zeta^u=1,\ \zeta\ne1}(s-\zeta)^{\ell^a}.
$$
Since $V_n$ is cyclic, each root has **one** Jordan block
of the indicated size; if the exponent is zero it is absent.
This is a directly visible topological example of the
[colliding integral modes](../two_state_binary_torsion_lattice_20261130/README.md).
It is not the Jordan form of a Moore adjacency matrix.

For a primitive odd-order root of order $d$ in characteristic two,
the full field degree is the first $j$ with $2^j\equiv1\bmod d$.
The unordered inverse pair needs the first $j$ with
$2^j\equiv\pm1\bmod d$: the trace root $\zeta+\zeta^{-1}$
determines the two roots of a quadratic. This gives a useful
counterpoint to the previous normal basis:

| Order $d$ | Full binary field degree | Inverse-pair degree |
|---|---:|---:|
| 7 | 3 | 3 |
| 9 | 6 | 3 |
| 11 | 10 | 5 |
| 21 | 6 | 6 |
| 23 | 11 | 11 |
| 63 | 6 | 6 |

Only some widths have the
[1024-to-32 descent](../catalan_torus_knot_fixed_field_20261129/README.md);
for primitive order 63 inversion does not shorten the field.
In particular the five-bit square-sum label construction
uses the special width 11. It cannot be repeated by assuming
each even degree can be halved.

### A knot-to-code arrow, and its lattice boundary

For $n=7,23$ over $\mathbb F_2$, the shift's nontrivial roots
split into the two quadratic-residue exponent orbits, since
2 generates the squares modulo $n$. Inversion exchanges the
two orbits. Let $A_Q=\sum_{q\in Q}\sigma^q$ where $Q$ is the
nonzero square set, and let $A_N$ be the nonsquare stencil.
Then $A_Q^2=A_Q$, $A_N^2=A_N$ and $A_Q+A_N=I$ on the
zero-sum space. The images are the two complementary orbit
spaces, also exchanged by inversion. This arrow goes from
the mod-two knot lattice **with its cyclic word coordinates**
to the [previous Paley projectors](../paley_automata_orientation_trades_20261129/README.md),
not just from a shared dimension. One image with the
constant line added, followed by the parity coordinate,
gives the extended Hamming code at 7 and the extended
binary Golay code at 23.

At the **same knot width 11** that gave one irreducible
binary component, characteristic **three** splits into
two degree-five components: $3$ generates the square
subgroup of $(\mathbb Z/11)^\times$, and $-1$ swaps the
classes. Here $A_Q+A_N=-I$ on zero-sum words and
$A_Q A_N=3I+2J$ on all words (there are five equal and
two of each nonzero difference of two residues).
Thus $-A_Q,-A_N$ are complementary projectors in characteristic
three. Adjoin constants to one image and extend by the
negative sum coordinate. The resulting length-12 code
has dimension six; its weight table is
$1+264z^6+440z^9+24z^{12}$, checked by enumerating all 729
words. This is the extended ternary quadratic-residue Golay
code. Compare the binary width-23 code with 4096 words
and length 24. **The same prescription changes its
factors when the characteristic changes**, not when we
relabel a length.

The [Leech–Sloane code and packing construction](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6187C0A96E44CDF6BBDCD2DF41F615BC/S0008414X00053724a.pdf/sphere-packings-and-error-correcting-codes.pdf)
gives an important last boundary. Direct binary Construction A
from the length-24 code yields an even unimodular lattice
whose roots are exactly $\pm\sqrt2 e_i$.
Indeed an integral vector of squared length four is either
one $\pm2$ or four $\pm1$; the latter is excluded by minimum
code weight eight. The Leech lattice is rootless, so **one
more change in the integral gluing is necessary**. This is
the precise way the old trefoil/lattice analogy meets the
Golay work: there is a chain of maps, with a real obstruction
to skipping one. A knot has not thereby become a Leech lattice.

## 3. Why primes resemble frozen flows, and what sort of primitivity it is

For a finite-state shift with nonnegative integer adjacency
$B$, a closed word primitive under rotation is an orbit, not
a simple directed cycle. Iteration counts each orbit of length
$d\mid m$ as $d$ fixed points at time $m$. Therefore the
[Artin–Mazur](https://pdodds.w3.uvm.edu/files/papers/others/everything/artin1965a.pdf)
product reads
$$
\exp\left(\sum_{m\ge1}\frac{\operatorname{tr}(B^m)}{m}x^m\right)
=\det(I-xB)^{-1}
=\prod_{\gamma\ \mathrm{primitive}}(1-x^{|\gamma|})^{-1}.
$$
It is the real content of
[THM-1926](../../../01-canon/theorems/THM-1926-tournament-zeta-euler-product-over-strong-core.md):
an acyclic portion can carry many traversals and contributes
no closed orbit factor. Arithmetic primes enter an Euler
product as multiplicative atoms instead of time orbits;
formal logarithm plus Möbius inversion extracts them before
the cutoff. This comparison also explains the
[exact prime error register](../exact_prime_error_register_symmetry_20261129/README.md):
density of cumulative primes is different from recording
which ordered departures are actual events.

A torus knot adds a useful third possibility. The
[Alexander–semigroup convention](https://arxiv.org/abs/2412.01613)
uses the additive semigroup generated by $p,q$. Every attained
degree has a unique representative $ap+bq$ with $a\ge0$,
$0\le b<p$. Thus its Hilbert series is
$(1-x^{pq})/((1-x^p)(1-x^q))$, and multiplication by
$1-x$ gives $\Delta_{p,q}$. The formal logarithm has
Möbius-decoded primitive polynomial
$$
x^p+x^q-x^{pq}.
$$
Unlike the free multiplicative prime monoid, this monoid
has a **single relation**: $q$ copies of $p$ meet $p$
copies of $q$ at degree $pq$. The negative term records
that collision. When $p,q$ are distinct primes,
$\Delta_{p,q}=\Phi_{pq}$, so its degree is $\varphi(pq)$:
one precise place for the historical totient comparisons,
not a result about Carmichael's conjecture.

Not every frozen trace is a nonnegative orbit census.
For the unsigned shift on $V_n$, the determinant inverse is
$(1-x)/(1-x^n)$, the full cyclic orbit minus its constant
direction. Its traces at times not divisible by $n$ are
$-1$. And the reflection ambiguity survives: the
[prime-marked Gordian work](../../../01-canon/theorems/THM-2317-alexander-fibre-fan-and-prime-marked-gordian-quotient.md)
compares $T(2,7)$ and its mirror using the same Alexander
data, even though this does not retain all geometric
information. The right question for any putative transfer is
**which flow, which boundary identification, and which labels
survive the projection?** Changing those choices gives different
torsion, different codes, and different valid constructions.

Run python3 replay.py (requires SymPy) for 208 integral Smith
comparisons, the inverse-pair fields, and the three code enumerations.
