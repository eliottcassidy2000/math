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
