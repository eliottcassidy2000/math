# Retaining the root at 61 and repairing every Gaussian split

**PROVED with finite-exact coefficients.** A single path type suffices
at every width in the family \(a=11+10t,\ b=2,\ t\ge0\), with one
residue for each of the five roots. A natural Pascal statistic works
modulo 17. Among linear combinations of three normalized moments the
least possible common modulus is 13. A uniform obstruction explains
why a purely odd statistic fails at every fixed precision.

## Rooted observations

Use the [Gaussian family and coefficient table](petersen-twelve-geodesics-and-rooted-cubics.md).
The two lists of diameter paths have displacements
\((p,-q),(q,p)\), where \(p=6+5t,\ q=4+5t\). On either choose the
number \(j\) of initial outer steps. At each root \(c\) read all 24
assignments \(\pi(0)=c\), the six affine markings with four Gaussian
units each. Each horizontal step contributes the actual tournament
sign along travel, spokes zero. Put \(z=R_W(\pi)/2\), half the signed
sum. It is integral since there are \(10+10t\) horizontal steps.
Use
\[
    M=\tfrac16\sum z^3,\qquad Q=\tfrac12\sum z^2,\qquad
    s=\tfrac16\sum z=d_c-2 .
\]
The sums keep the same root. The last identity follows from unit net
flow out of the root, since the other oriented steps cancel under
permutation. Integrality follows from \(z^3\equiv z\bmod6\) and
\(z^2\equiv z\bmod2\). Sort the five outputs only after combining
the three readings.

**One bit of auxiliary data.** The pre-sync forecast at
`6fd2ecf359` that a single degree mark suffices for the 61 exception
holds even without keeping the name. At mask 5 all five outdegrees
are even. At mask 40 two are odd. Append the bit “does some vertex
have odd outdegree?” to the integer cubic spectrum. The uniqueness
of the old collision makes this sufficient on the entire family.
That same collision makes zero additional bits impossible if the
old spectrum must be left unchanged.

**Over the integers**, \(M-2s\) distinguishes all twelve classes for
every split at every \(t\). It is the only working correction \(M+hs\)
for \(-2\le h\le2\). At \(t=5,\ a=61\), on the second list with
\(j=1\bmod5\), masks 5 and 40 both gave \(0,0,0,\pm113\).
The score correction changes their opposite pairs to \(\pm109\)
and \(\pm115\), respectively. The scores were \(02224\) and \(12223\).
This correction uses the incidence of the score with the cubic value.

**Over residue rings**, the smallest \(m\ge2\) for which any fixed
triple \((u,v,h)\) makes
\[
                     uM+vQ+hs \pmod m
\]
classify all twelve classes for each \(t\) and each individual split
is 13. The complete list at 13 consists of nonzero multiples of
\((1,3,6)\) and \((1,-3,6)\). The Pascal choice
\[
                \sum_{\pi(0)=c}\binom{z+2}{3}=M+Q+2s
\]
has least working modulus **17**, using polynomial binomials also at
negative arguments. At the collision its two sorted outputs are
\((10,14,15,15,15)\) and \((3,4,5,5,5)\). This is a different
precision question from the [81 and 56 results on selected rungs](sandwich-chanpak-seam-and-phase.md).
Here the full progression is allowed and the observation has changed.

## Why an even term is indispensable at fixed precision

Take the first list with \(j=0\). For fixed labeling, passing from
\(t\) to \(t+1\) adds one complete positive outer lap and one negative
inner lap modulo five. Thus \(z\) is affine in \(t\). Evaluate this
polynomial at the **formal** parameter \(-1\). Removing the laps
leaves one positive inner step followed by one positive outer step,
so \(z\in\{-1,0,1\}\). Every odd polynomial \(f\) then equals
\(f(1)z\) on the support. Every rooted sum collapses to \(6f(1)s\).

Take any finite collection of rational odd polynomials yielding integer
rooted sums, including arbitrary fixed normalizations, and retain even
the exact scores. Let \(D\) clear the coefficients. For any \(m\ge2\)
and every nonnegative \(t\equiv-1\bmod Dm\), all the rooted sums
modulo \(m\) depend only on the score. Indeed the cleared sums agree
modulo \(Dm\) with their values at \(-1\), and division is exact.
Masks 8 and 10 have equal score sequence \(11233\) and distinct types.
Thus no such finite list of odd moments works uniformly. In particular
no fixed number of low binary digits repairs the odd family. Over the
integers there is no forced return to \(-1\), as \(M-2s\) illustrates.

## The sharp binary version and why 56 is an allowed shift

**PROVED with finite-exact residue checks.** For one linear combination
per root as above, six low bits suffice uniformly. Five cannot suffice.
More precisely, the family
\[
                  P_b=\sum_{\pi(0)=c}\binom{z+b}{3}
\]
works modulo 64 for every split and width **if and only if**
\(b\equiv8,10\bmod16\). In particular one may shift by 56.
For \(b=56\) the same observation also works separately modulo
61, 63 and 113. It fails modulo 127. These are choices of coefficient
and modulus for a classification on five names, independent of the
[Hamilton path counts on eight names](chanpak-61-63-rooted-transition.md).

For the lower bound work modulo 32. Divide a nonzero triple by its
common power of two. An injective triple would still be injective on
retaining the resulting residues modulo 32, since multiplying back
recovers the original data. Multiply by an odd unit to normalize its
first odd coordinate to one. The three cases are \((1,*,*)\),
\((2i,1,*)\), and \((2i,2j,1)\), giving \(1024+512+256=1792\)
possibilities. Exhausting these on the same finite tables rules out
all of them, hence also every smaller power of two.

Keeping the three readings separately changes the boundary. Even
\((M\bmod16,Q\bmod16,s)\) fails at \(t=6\), first list with split
zero. Masks 40 and 41 share three copies of \((0,10,0)\) together
with \((6,4,1),(10,4,-1)\). The full triple modulo 32 distinguishes
all classes everywhere. Thus loss at five bits in the scalar model
comes from combining the readings.

For the upper bound expand with \(l=b-1\):
\[
                P_b=M+lQ+(3l^2-1)s+24\binom b3.
\]
The constant is common to all roots and tournaments. The remaining
coefficients depend only on \(b\bmod64\). Testing the 64 shifts
for \(0\le t<128\) gives \(8,10,24,26,40,42,56,58\).
The pairing is forced by converse since
\(\binom{-z+b}{3}=-\binom{z+2-b}{3}\). For comparison, if 56
is the **modulus** instead, \(M+3Q+hs\) works exactly for
\(h\equiv0\bmod14\). This is distinct from using 56 as a shift.

## Finite reduction and replay

Within a list the signed form depends on \(j\bmod5\) because one may
move a full lap between the outer runs. The twelve base representatives
cover all residues in both lists, some redundantly. For each representative
and each of the twelve least tournament masks write \(z=r+t\ell\)
at each labeling, with \(\ell\) the signed pair of laps divided by two.
Negating residue names at a fixed root negates \(\ell\) in pairs,
so the cubic coefficient vanishes in the sum. The previous table
gives \(2M\in\mathbb Z[t]\) of degree at most two with
\(|M(0)|\le55\). Directly \(2Q=\sum(r+t\ell)^2\) is also an integral
quadratic. Hence \(0\le t<2m\) is exhaustive for the modulus check.
All coefficient triples are tested through 13 and the Pascal triple
through 17.

For the integer check a tie of sorted multisets pairs equal entries.
Unless there was already a tie at zero, one paired difference of
\(2(M+hs)\) has nonzero constant term. A positive integer root divides
that term, whose magnitude is at most \(220+8|h|\). The bound covers
all possibilities. The [checker](../04-computation/experiments/petersen_61_rooted_pascal.py)
uses the same signs, mask order and path coefficients as the linked
table and adds the rooted quadratic sums.

    python3 -B 04-computation/experiments/petersen_61_rooted_pascal.py
