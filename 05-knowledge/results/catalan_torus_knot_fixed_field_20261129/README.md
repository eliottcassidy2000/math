# Catalan's additive unit gap, two genus-five curves, and the torus-knot fixed field

**PROVED:** a three-branch Kummer model for the additive gap, its
characteristic-two zeta function, the two geometric branch types,
and the five-bit fixed-field and normal-basis correspondences.
**FINITE-EXACT:** field and point counts in the replay.
**CITED arithmetic upgrade:** [RANK-AND-PLANE-KNOTS.md](RANK-AND-PLANE-KNOTS.md) identifies the two rational ranks as 0 and 1, and gives the exact Catalan fiber and plane boundary knots.

Inheritance: [the degree-11 exponent map](../catalan_carmichael_torus11_runner_20261129/README.md),
[the quintic elliptic torsion split](../quintic_tate_fermat_pollock_packets_20261129/README.md),
[the 32 square-sum signatures](../square_sum_fano_moore_trades_20261129/README.md),
and the repo's [Alexander fiber analysis](../../../01-canon/theorems/THM-2317-alexander-fibre-fan-and-prime-marked-gordian-quotient.md).
The earlier [105 and nested digit work](../digit_125_nested_105_20261018q.md)
encounters $1024=105^2-10^4-1=10^3+3\cdot2^3$. Here the reason
$1024=32^2$ matters is a **quadratic field norm**, not those integer
decompositions. This keeps distinct why the same size recurs.

## 1. A literal additive shadow and its curve

The equality needs the unit: $2+7=5+3+1$, and the sums are
$3^2$ and $2^3$. Among the three unordered pair partitions of
$\{2,3,5,7\}$ their absolute gaps are $1,3,7$; only this partition
gives the unit gap. This is a marked additive shadow of
[Mihăilescu's theorem](https://cir.nii.ac.jp/crid/1360861291719640320),
not another uniqueness theorem for prime sums. Modulo 2 an exact
equality of the pair sums is impossible: one pair contains the
only even prime, the other has two odd primes.

Put the summands into monomial exponents as before:
$F=(x^2y^7,x^3y^5)$. Now **impose the actual unit difference**
$F_1-F_2=1$ inside the torus. Write $u=x/y^2$, $w=1/y$.
The smooth projective normalization is
$$
C_2:\quad w^{11}=u^2(1-u).
$$
The three branch orders at $u=0,1,\infty$ are $2,1,-3$.
Each is prime to 11, giving full ramification, so in any
characteristic other than 11, Riemann–Hurwitz gives
$2g-2=-22+3(10)=8$, hence $g=5$.
This is an actual curve cut out by the same additive register,
not an analogy based on matching the numbers 11 and 5.

Compare the companion
$$
C_1:\quad w^{11}=u(1-u).
$$
In characteristic two it is the hyperelliptic curve
$u^2+u=w^{11}$. Over the complex numbers, completing the square
gives a smoothing of the cusp $v^2+w^{11}=0$, whose link is
the $(2,11)$ torus knot
([Milnor-fiber and torus-knot construction](https://www.unige.ch/~cimasoni/these.pdf)).
Its Milnor fiber has one boundary and genus five, and capping the
boundary gives the compact smoothing with the same first homology.

**Only two geometric branch types.** For degree-11 cyclic covers
branched at three points over an algebraically closed field of
characteristic different from 11, represent the branch data by
three nonzero exponents summing to zero mod 11, up to simultaneous
nonzero scalar and permutation. Normalize one exponent to 1.
If another is $r$, then $r\in\{1,\ldots,9\}$.
The repeated-exponent type $(1,1,9)$ accounts for
$r=1,5,9$. The ratios among the three entries of $(1,2,8)$ account
for the remaining $r=2,3,4,6,7,8$. They give $C_1$ and $C_2$
respectively. This classifies geometric covers with the given
branch-count constraint, not their arithmetic twists.

**The two curves are not even geometrically isomorphic.**
The deck action on $C_2$ has three distinct branch exponents.
A putative hyperelliptic involution is central in the
automorphism group, so would commute with the deck action and
descend to the rational base. A commuting lift cannot permute
points with different branch exponents. Indeed, on the Kummer
function it must send $w$ to a rational function of $u$ times $w$,
so it preserves each valuation mod 11. The induced automorphism
would fix all three branch points and hence be the identity.
An automorphism over the base belongs to the order-11 deck group,
which has no involution. In contrast, $C_1$ is hyperelliptic
via projection onto $w$. These statements use smooth models
throughout, including characteristic two.

## 2. Two nonisomorphic curves with the same counts over every binary field

Both are quotients of the degree-11 Fermat curve
$s^{11}+t^{11}=1$ via $(u,w)=(s^{11},s^j t)$ for $j=1,2$.
Over $\mathbb F_{1024}$ this Fermat curve is in turn dominated by the
Hermitian curve of degree $33=3\cdot11$, using cubes in each coordinate.

Here is the explicit count for the latter. Each nonzero value
of the norm $\mathbb F_{1024}\to\mathbb F_{32}$ has 33 preimages;
zero has one. For a pair of norms summing to 1 this gives
$2\cdot33+30\cdot33^2$ affine points, and there are 33 points at
infinity. Thus its count is $32769$, attaining the upper Hasse–Weil
bound for its smooth plane genus $496$. All its Frobenius eigenvalues
are therefore $-32$. Pullback on rational $\ell$-adic first
cohomology for a nonconstant finite map of smooth proper curves
is injective (trace composed with pullback multiplies by the degree).
Both genus-five quotients thus inherit all eigenvalues $-32$
over $\mathbb F_{1024}$, and
$$
\#C_j(\mathbb F_{1024})=1025+10\cdot32=1345.
$$

Over $\mathbb F_{2^m}$ for $10\nmid m$, raising to the eleventh
power is a bijection, because $\operatorname{ord}_{11}(2)=10$.
Each finite $u$ therefore has exactly one point and there is
one at infinity, giving $2^m+1$. The first nine Frobenius power
sums vanish; the tenth is $-320$. Newton's identities give the
same zeta numerator for both curves,
$$
P(T)=1+32T^{10}.
$$
So their point counts coincide over **every** finite extension
of $\mathbb F_2$ and their Jacobians are
[$\mathbb F_2$-isogenous by Tate](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf),
while the hyperelliptic property still separates the curves.
Over $\mathbb F_{32}$ the numerator is $(1+32T^2)^5$:
raising Frobenius eigenvalues to the fifth power gives the two
roots of $X^2+32$ with multiplicity five each.
The Jacobians there are isogenous to the fifth power of the
trace-zero elliptic curve $Y^2+Y=X^3$: it has trace zero over
$\mathbb F_2$ by its three-point count, hence also over the
odd extension of degree five. This is **not** a statement of
Mordell–Weil rank five, nor an isomorphism of the curves.

The same calculation works for any odd prime $l$ for which
2 has order $l-1$: put $g=(l-1)/2$. For nonzero three-branch
exponents mod $l$, the Kummer curves are quotients of the Fermat
curve of degree $l$, dominated over $\mathbb F_{2^{2g}}$ by the
Hermitian curve of degree $2^g+1$. The norm argument and the
vanishing earlier traces give $P(T)=1+2^g T^{2g}$ for these
unscaled models over $\mathbb F_2$. Arbitrary twists are not included.

## 3. Exactly where the square-sum five bits live

On the ten-dimensional first homology of the complex $(2,11)$
Milnor fiber, the Alexander polynomial of the Milnor monodromy
is $\Phi_{22}$, by the torus-knot formula. One can see the
same input directly on $C_1$: the action of $w\mapsto zw$
for a primitive eleventh root $z$ has rational quotient, hence
no trivial rational first-homology summand. Its characteristic
polynomial must then be the ten-dimensional $\Phi_{11}$.
The Milnor monodromy also includes the hyperelliptic involution,
acting by $-1$, which changes $\Phi_{11}$ to $\Phi_{22}$ over
the integers and makes no difference modulo 2.

The characteristic polynomial mod 2 is irreducible by the
order-10 computation, so the algebra generated on this
homology by monodromy is **the field of 1024 elements**.
Complex conjugation acts on this algebra by inverting the
generator. Over the binary field this is fifth Frobenius,
$z\mapsto z^{32}=z^{-1}$. Thus the **fixed subalgebra is
$\mathbb F_{32}$**. The conjugation-fixed first-homology subspace
also has five binary dimensions: it is a line over the fixed
field. To see this, there is a nonzero fixed vector since the
square of conjugation minus identity is zero on the binary
space. Use that vector to identify homology with the monodromy
field; conjugation then acts as fifth Frobenius on coefficients.
This compares ranks of vector spaces with genus, not arithmetic rank.

The five traces $\beta_i=z^{2^i}+z^{-2^i}$, $0\le i<5$,
are not merely the five inverse pairs. They are a **normal basis**
of the fixed field. Indeed Frobenius permutes them cyclically,
and their sum is the sum of all ten nontrivial roots, namely 1
in characteristic two. The linear map from a five-cycle of
coordinates to their span sends the invariant line nontrivially.
Its four-dimensional complement is irreducible
($\Phi_5$ is irreducible over $\mathbb F_2$), and the image there
is nonzero because $\beta_0$ is not fixed. Thus the map is
injective. The trace polynomial is $X^5+X^4+X^2+X+1$ in the replay.

Now take the five independent square-color bits from the earlier
square-sum proof (eliminate the dependent root-7 bit by parity).
Map the five remaining coordinate bits, in order, to the
$\beta_i$. This gives an explicit field label for each circuit
mask: concatenation is field addition, and cycling **the
five labels** is Frobenius squaring. A square-sum graph
automorphism inducing that cycle is not being asserted.
The prior exact census shows that all 32 field elements already
have a single simple circuit witness at 29, but that the
Hamiltonian necklace at 32 realizes only 0. This is a transfer
of the marked signature, not an identification of the graph
with a field or a parametrization of Hamiltonian necklaces.

## 4. The genus-one control: the trefoil does not see arithmetic rank

The $(2,3)$ cusp has trefoil link, genus-one smoothings and
two-dimensional first homology. The Catalan point $(2,3)$ lies
on $y^2=x^3+1$, whose rational group has rank zero
([Euler's descent / rational Mordell–Weil control](https://www.math.uwaterloo.ca/~f2alfais/notes/pm340-notes.pdf)).
In contrast, $y^2=x^3-2$ has the same complex geometric genus
and a non-torsion point $(3,5)$. The Nagell–Lutz divisibility
test rules out torsion since $25$ does not divide $27\cdot4$.
Over the complex numbers, nonzero constants are interchanged
by coordinate scalings; over the rationals those scalings
need not exist. This is why counting complex handles, or even
knowing the knot at the degeneration, cannot predict arithmetic
rank. The genus-five example makes the complementary point:
even **all** local point counts at a characteristic can miss a
basic geometric distinction between the curves.

## Replay

Run python3 replay.py. It constructs the binary fields from
$\Phi_{11}$, checks the normal basis and the trace polynomial,
and counts both curves over 2, 4, 32 and 1024 directly, as well
as the Hermitian source over 1024.
