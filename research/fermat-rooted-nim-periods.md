# Every nonzero Nim direction on odd Rule 90 words sees the unit boundary

**PROVED.** Put \(k=2^n,\ P=2^k+1,\ n\ge3\). Give each odd-parity
binary word \(E\) of length \(k\) the bit \(u(E)\) recording whether
its residue is a unit. For any even mask \(v\) set
\[
                 D_v u(E)=u(E)+u(E\oplus v)\quad\bmod2.
\]
At a prime all these differences vanish. At a composite **every
nonzero \(v\)** has a nonzero difference somewhere. The word can
depend on the mask. Already \(v=\mathbf1\) detects the boundary.

This strengthens the [one-site obstruction](fermat-carry-invariants.md)
for this particular invariant to every omitted linear direction.
The test has no selected divisor in its definition. Proving it fires
for all \(n\ge33\) remains **OPEN**.

## The retained input

Read \(x=r-1\) on \(k\) bits, \(1\le r<P\). Take adjacent XORs
around the circle with one complemented seam as in the
[nonlinear carry update](fermat-rule90-tripling.md). The two lifts
are complementary and represent \(r,-r\), so \(u\) is well-defined.
Doubling induces rotation. The update
\[
      T(E)=E+S(1+S)q,\qquad q_i=E_i(1-q_{i+1})
\]
represents tripling. The unit bit survives both operations. In the
[first-round Nim notation](fermat-first-round-masks.md) it is the
XOR of the distinct unit dilations of the first-round pile word,
one per coset. On units alone that sum is constant.

A discrepancy supplies a proper nonunit. Every composite Fermat number
has at least two distinct prime divisors by the
[proper-power exclusion](fermat-nim-counter.md). Consequently the
[central flip and adjacent-mark criterion](twin-sandwich-three-matchings-and-the-full-fermat-quartet.md)
gives an extra central flip. We prove the converse with every direction.

## Complement followed by the true carry

Write \(Q=2^k,\ M=(Q-1)/3\), and \(N(x)=\sum_i x_i(-2)^i\)
for evaluation of the ordinary bits in base \(-2\). The move
\(x\mapsto x\oplus M\) flips all even positions, inducing
\(E\mapsto E\oplus\mathbf1\). Thus
\[
 x\oplus M=M-N(x),\qquad 3(1+(x\oplus M))\equiv1-3N(x)\pmod P .
\]
The right side is the new **residue**, before subtracting one for
its bit address. We can apply \(T\) after the move by invariance.
Write \(A(r)=1-3N(r-1)\).

Let \(s=\omega(P)\). Every prime \(\ell\mid P\) has
\(\operatorname{ord}_\ell(2)=2k\) and the same order for \(-2\),
since both bases have \(k\)-th power \(-1\) and \(k\) is a power of two.
In particular \(\ell\equiv1\bmod 2k\) and \(s< k/(n+1)\)
by multiplying the lower bounds on the primes.

**Separated copies.** For any odd nonunit \(0<c<2^b,\ b\le k/2\)
consider the \(k-2b+2\) inputs
\[
           c,\qquad c(1+2^j)\quad (b\le j\le k-b).
\]
They fit below \(P\) and are all nonunits. At most \(s\) images are
nonunits. Indeed \(D=N(c)\) gives \(N(c-1)=D-1\) by oddness. The
copies are disjoint, so the images are
\[
                 4-3D,\qquad 4-3D-3D(-2)^j .
\]
Modulo a prime of \(P\) with \(D=0\) none vanishes. Otherwise
the residues are distinct by the order calculation. Each prime
can suppress at most one comparison regardless of multiplicity.

Take \(c\) to be the least prime divisor at a composite.
If \(s\ge3\), take \(b=\lceil k/3\rceil\) since \(c^3\le P\)
and \(3\nmid k\). There are more inputs than primes as
\(k-2b+2\ge k/3>s\). If \(s=2\) take \(b=k/2-1\) when
\(c<2^{k/2-1}\).

**Tight two-component case.** Put \(m=k/2\). The remaining
possibility is \(2^{m-1}<c<2^m\). Then \(P=cd\) with \(d\) prime
since \(c^3>P\). Also \(2^m<d<2^{m+1}\) and \(d/c<4\).
The highest bit of \(d-1\) has even index \(m\) and dominates
all negative odd powers, so \(A(d)<0\), with
\[
              |A(d)|<3d<12c,\qquad A(d)\equiv1\bmod 2k .
\]
Indeed \(2k\mid d-1\) fixes the low zero bits. If a prime of
\(P\) divided \(A(d)\), the quotient would be a negative integer
of magnitude below 12 congruent to 1 modulo \(2k\ge16\), impossible.
The input \(d\) supplies a comparison even without room for copies.

## From one direction to every direction

The periods form a rotation-stable binary subspace of even masks.
Put \(\Delta=1+S\), so \(\Delta^k=0\). For any nonzero period
the last nonzero iterate of \(\Delta\) would be a period fixed by
\(S\), hence \(\mathbf1\). This contradicts the complement result.
In the lifted bits the period space is exactly the global sign line.
Any linear sketch recovering \(u\) must have rank at least \(k-1\)
on differences. Retaining \(k-1\) bits suffices.

Quantitatively let \(W(v)\) count odd words with \(D_v u=1\), and
take \(j\) maximal with \(\Delta^j v\ne0\) for \(v\ne0\).
Then \(\mathbf1=\Delta^jv\) is the XOR of at most
\(2^{\operatorname{popcount}(j)}\) rotations of \(v\) by the Pascal
factorization. Telescoping along these moves gives
\[
             W(v)\ge W(\mathbf1)/2^{\operatorname{popcount}(j)} .
\]
At a composite \(W(\mathbf1)\ge2k\), since one mismatch and its
complement belong to different rotation orbits, each of size \(k\).
More generally for \(b\le k/2\) we get
\[
 W(\mathbf1)\ge
   \#\{0<c<2^b:c\text{ odd nonunit}\}\,(k-2b+2-s)_+ .
\]
The low \(b\) bits of each input recover \(c\), then the input
recovers the shift. Each nonunit-to-unit input contributes also
its reverse, and each odd word has two lifts.

The [three matching reads](fermat-three-matchings-and-pascal-degree.md)
preserve the zero relative word under common permutations. Here the
retained word is the entire spatial address. The proof that every
direction can expose a difference still begins with a nonunit. It
does not force one unconditionally.

## Replay

The [checker](../04-computation/experiments/fermat_rooted_nim_periods.py)
tests the signed formula and final-mask identity exhaustively at
widths 8 and 16, and separated copies at indices 5 and 6.

    python3 -B 04-computation/experiments/fermat_rooted_nim_periods.py
