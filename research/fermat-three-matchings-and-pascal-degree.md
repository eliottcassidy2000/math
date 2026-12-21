# The three matching reads and the cost of forgetting their names

**PROVED.** There are two distinct questions about an extra central flip.
One can detect a given relative word optimally. Producing a nonconstant
word from the Fermat width remains **OPEN**. We also get a uniform
exclusion at both ends of the dyadic ladder for attempts to produce one
by a change of harmonic matching.

## Which action supplies a word?

Use the [three reductions and full quartet](twin-sandwich-three-matchings-and-the-full-fermat-quartet.md).
Write \(P=F_n=2^{2^n}+1,\ n\ge3,\ r=\omega(P)\). Use the four constant
labels \(\{-a,-1,1,a\}\) with \(a^2=-1,\ a=2^{2^{n-1}}\).
The full set of fourth roots is their Cartesian power over the \(r\)
prime-power components. Label a single copy by \(V=\mathbf F_2^2\).
The three double transpositions \(J,R,S\) are its nonzero translations.
Choose \(J=(1,0),R=(0,1)\), so \(S=J+R\).

A matching partitions the four letters into two pairs. Reading the pair
bit in all components and forgetting its global sign gives a member of
\(B=\mathbf F_2^r/\langle\mathbf1\rangle\). Thus on
\(V^r/\Delta V=B^2\) the three readings, ordered \(R,J,S\), are exactly
\[
                         x,\quad y,\quad x+y.
\]
Two reconstruct the word. The Nim sum of all three is identically zero.
With \(C=2^{r-1}-1\) the polynomial enumerating words by the number of
nonzero readings is
\[
                 1+3C z^2+C(C-1)z^3.
\]
Indeed the three lines \(y=0,x=0,x=y\) intersect only at zero.
The remaining ordered pairs span planes in \(B\), with six bases per
plane permuted freely by the matching group \(S_3\). Requiring all
three readings nonzero would miss *every* extra flip when \(r=2\),
including the first composite example \(F_5\).

In the projective group \(D_8^r\) only the \(J\)-line gives the center
modulo common sign. Its nonzero words correspond to the
[adjacent pairs](fermat-adjacent-marks.md) via the odd representative
\(1<u<P\) of a nonconstant sign word and the two starts
\((u-1)/2,(u+1)/2\). At either other harmonic reduction a different
matching plays that role. Joining the three diagram groups on the
*same four names* gives \(S_4\), acting diagonally on the power.
It fixes the zero relative word. Starting with any collection of
constant words, closing under these moves, component permutations,
and bitwise Nim still gives only constant words. This is a precise
generation obstruction for those operations. Integer carries between
different positions are outside it.

### Keeping the overlap involutions

The marked-swap method in Syrinx Achatini's supplied *The Bimonster
Really Lives on Allcock's 13-Ball*, §9.1, Lemma 35 (p. 60), suggests
the following small independent calculation. No claim about the
Bimonster or its geometry is required. Put \(H=S_4^r\),
\(W=(H\times H)\rtimes\langle\tau\rangle\), with \(\tau\) swapping
the copies. Denote the constant matching in \(H\) by \(m\), and set
\(f_m=(m,m)\tau\). Write \(\delta\) for the diagonal across the two
copies. Then
\[
\begin{aligned}
 C_W(\tau,f_J)&=\langle\tau\rangle\times\delta(D_{8,J}^r),\\
 C_W(\tau,f_J,f_R)&=C_W(\tau,f_J,f_R,f_S)
                   =\langle\tau\rangle\times\delta(V^r).
\end{aligned}
\]
Commutation with the swap forces equal entries. The remaining tests
centralize the indicated translations separately in each coordinate.
One matching has centralizer its diagram group, two generate the regular
Klein group, which centralizes only itself. Also \(f_J f_R f_S=\tau\).
After removing the swap and constant central translations, the centers
give exactly \(B\) and \(B^2\), respectively. In fact these centers
are also the respective double centralizers in \(W\), since the first
centralizer contains the original commuting marks. At \(r=1\) both
relative groups vanish. The overlap adds a second copy of the unknown
space without forcing it to have positive dimension.

## A sharp Pascal degree theorem

Let \(r\ge2\), and set
\[
      H=2^{\lfloor\log_2(r-1)\rfloor},\qquad
      s=r-H,\qquad t=\gcd(H,r),\qquad D=H+t-1.
\]
Here \(H\) is a block length. Degree means multilinear Boolean degree
in the input bits. A family detects nonconstant words if each test is
zero on all constants, and some test is one at each nonconstant word.
Require each individual test to be invariant under all permutations of
the \(r\) components and the indicated *common* letter action.

| Letters and common action | Least possible maximum degree |
|---|---:|
| Bits up to complement | \(D\) |
| Quartet up to translations, all matchings named | \(D\) |
| Quartet up to one matching's \(D_8\) | \(2D\) |
| Quartet up to arbitrary \(S_4\) | \(2D\) |

In the last two cases even detecting just the pure \(J\)-words against
constants already costs \(2D\) if the chosen group contains \(D_{8,J}\)
and invariance holds on the full input space. At \(r=2,3,4,5,6,7,8\)
the first two rows give \(1,2,3,4,5,4,7\). This concerns a family of
invariant outputs. Retaining a permuted list of named readings is a
different convention.

### Lower bound by two independent block sizes

Use \(b=1\) bit or \(b=2\) bits per letter, and take respectively
the complement group or \(D_{8,J}\). Denote the nonzero distinguished
letter by \(e\) (the translation of \(J\) for the quartet). Some test
\(f\) sees \(e^H0^s\). Form the Boolean sum
\[
                       g(w)=\sum_{u\in\mathbf F_2^b} f(u^H,w).
\]
Then \(g(0^s)=1\). In the quartet the other two nonzero letters cancel
under the stabilizer of 0. Also \(g\) is invariant on the tail under
the same common action and all tail permutations.

This sum costs \(bH\) degrees. To see it, group the first \(H\)
monomial factors into types according to which subset of a letter's
bits is present, including the empty subset. Symmetry of the Boolean
normal form makes coefficients equal on each such orbit with the tail
monomial fixed. On the repeated block only odd orbit sizes contribute.
The multinomial theorem modulo two, with \(H\) a power of two, leaves
only a single type repeated \(H\) times. Summation in \(u\) now kills
all but the type containing every bit. Thus
\(\deg g\le\deg f-bH\).

Restrict \(g\) to \(t\) letters, each repeated \(s/t\) times, obtaining
\(h\). If \(t=1\) we are done. Otherwise \(h\) vanishes on the balanced
word of \(t/2\) zeros and \(t/2\) copies of \(e\). Translation by \(e\)
permutes the tail and pairs the summands of \(g\) without fixed points.
Fix the last letter of \(h\) to zero and sum over the other \(t-1\)
letters. This computes the coefficient of the full monomial. For the
quartet, interchange the two letters outside \(\{0,e\}\). Terms with
unequal multiplicities cancel by symmetry. Equal *positive*
multiplicities have even multinomial coefficient, since adding them
has a binary carry. Only binary words remain. Every binomial coefficient
on row \(t-1\) is odd, so this coefficient is
\[
             \sum_{k=0}^{t-1}h(e^k0^{t-k})=1.
\]
Complement pairs the intermediate weights except \(t/2\), whose value
is zero. The constant contributes one. Hence
\(\deg f\ge bH+b(t-1)\). Restriction to the binary line gives the
remaining translation-only lower bound.

### Matching constructions

For bits let \(k\) be the weight, \(u=k\bmod H\), and
\(\epsilon=\lfloor k/H\rfloor\bmod2\). A function of the low bits
\(u\) has degree at most \(H-1\), since bit \(j\) of \(k\) is
\(\binom{k}{2^j}\bmod2\), the elementary symmetric polynomial in
that degree. Similarly \(G(u)=[t\mid u]\) costs at most \(t-1\).
Use the two tests
\[
       [u\notin\{0,s\bmod H\}],\qquad A(u)+\epsilon G(u).
\]
If \(s=H\) take \(A=0\). Otherwise take \(A=0\) above \(s\), put
\(A(0)=0\), and solve \(A(u)+A(s-u)=G(u)\) on \(0\le u\le s\).
This is consistent since \(t\mid s\) and at an integral midpoint
\(s/2\) the exact power of two dividing \(s\) is \(t\), so \(G=0\).
For \(u\le s\) complement interchanges the two high bits when \(s<H\).
For \(u>s\) both high bits are zero. The case \(s=H\) follows directly
by reflection about \(H\). The two tests are invariant and catch every
proper weight, including \(H,s\). Their degrees are at most \(D\).

On the quartet apply these tests to each named bit separately.
To erase the names, take each binary test on the three pair readings
and output the first and second elementary symmetric functions of its
three answers. Together they detect one, two or three positive answers,
and their degrees are at most \(2D\). All common letter permutations
permute the readings up to complements. This proves all four rows.

## A two-ended restriction on an actual change of matching

For \(0\le j<n\) put \(q_j=2^{2^j}\). On \((-q,-1,1,q)\) the
cross-ratio is \(\lambda=(q+1)^2/(4q)\). The three harmonic equalities
\(\lambda=1/2,2,-1\) and the equianharmonic equality give respectively
\[
 J:q^2+1,\quad R:q^2-6q+1,\quad S:q^2+6q+1,\quad
 E:q^4+14q^2+1
\]
as vanishing polynomials. At \(q=2\) these recover \(5,-7,17,73\).
For each prime \(p\mid P\) the order of \(q_j\) is \(2^{n+1-j}\),
so the labels stay distinct locally. In particular \(J\) occurs
exactly at the final rung.

**Global boundary.** At every \(n\ge3\) the common projective
permutations over \(\mathbb Z/P\) give just the Klein group until
\(j=n-1\), then exactly the \(J\)-diagram group. Indeed for
\(j\le n-2\) the three nonzero harmonic integers have absolute value
less than \(P\) (use \(q^4+1\le P\), treating \(q=2\) separately).
For \(E\) use \(q^8+1\le P\) when \(j<n-2\), and the remainder
\(14q^2\) at \(j=n-2\). At the final rung \(E\) reduces to \(-12\).
All denominator factors are units. The projectivity taking any
three labels to three prescribed ones is unique, so the cross-ratio
tests apply over this ring as well. The whole common sequence is
therefore blind to the transition from \(F_4\) to \(F_5\), apart
from its length.

**Local boundary.** For a fixed \(p\mid P\), let \(v_j=q_j+q_j^{-1}\)
in its field. The update is \(v_{j+1}=v_j^2-2\). An \(R\) or \(S\)
contact means \(v_j=\pm6\). There is at most one such \(j\) per
component. In fact two equal traces up to sign would give
\(q_i\in\{q_j,q_j^{-1},-q_j,-q_j^{-1}\}\). All four possibilities
have the same order, which strictly decreases with the index.
Consequently contacts at \(m\) distinct earlier depths would give
at least \(m\) distinct components. Even one earlier contact would
rule out primality, by the global boundary.

Set \(d=n-1-j\ge1\). A contact implies both inequalities
\[
  2^{n+1}+1\le p\le q_j^2+6q_j+1,\qquad
  p\mid U_d,\qquad U_0=6,\quad U_{\ell+1}=U_\ell^2-2.
\]
Indeed the terminal trace vanishes, and the first update removes
the sign. Thus \(p<6^{2^d}\). For \(n\ge33\) this excludes \(j\le4\)
and \(d\le3\), leaving only
\[
                           5\le j\le n-5.
\]
Both excluded bands grow by the displayed inequalities. This is a
sufficient local witness route with no existence assertion. The
[one-mask criterion](fermat-mask-at-one.md) still requires an arithmetic
disagreement. Neither the degree theorem nor the trace recurrence
forces it.

## Replay and provenance

The [exact check](../04-computation/experiments/fermat_matching_pascal_degree.py)
runs with `python3 -B 04-computation/experiments/fermat_matching_pascal_degree.py`.
It solves the invariant Boolean degree problem independently by orbit
linear algebra for \(2\le r\le10\), including the intermediate
one-matching group, and tests the dyadic formulas through \(n=10\).
The proof above applies to arbitrary \(r\) and the stated \(n\).
The incoming [composite gauge note](erdos-composite-fermat-rung-cubic-gauges.md)
also uses a carry-free face. Here the faces are repeated blocks of
component labels. Its middle-slice gauge obstruction and this detection
problem have different variables.
