# A forced ternary step in the 3:5 construction and its Pollock correction

**PROVED.** Compare two instances of the
[common-parent construction](chan-pak-binary-collapse-of-triangle-blocks.md).
Allow arbitrary middle words. Require that a count produced by the
first instance equal the **ordinary parent count** of the second.
If the second middle width minus the first belongs to
\(\{0,2,4,6,8,10\}\), the only possibility is
\[
 \boxed{\ m'=m+2,\qquad
      \text{offset }r=2a\longrightarrow
      \text{main }r'=3a+1,\quad J'=0.\ }                     \tag{1}
\]
This is necessary. It is realized at several values below. Two
successive transitions of these widths are impossible in a chain
of instances, since the first finishes on the wrong branch for
the next. Negative, odd and larger changes of width remain outside
this result. In fact an odd width change can connect two main
instances. Equality of counts here permits replacing a tournament
by a different realizer at the intermediate count.

On (1) the entire additive correction can be subtracted by taking
a layer of either of the two dual Pollock solids with pentagonal
faces or vertex figures. Write \(G,G'\) for the two ordinary
parent counts, and \(\delta=0,2\) for lower or upper output of the
first pair. Then
\[
 F(a)=45a(3a+1)/2-1,\qquad
 G'-F(3a+1)=9(G-F(a))+\delta.                             \tag{2}
\]
These are arithmetic coordinates. A difference \(G-F(a)\) is
not known to be the path count of another tournament.

## Which branches can meet?

Use binary integers \(P,Q\), middle word \(w\) of length \(m\),
and reverse complement denoted by a bar. Write the parent word
as \(b=A\,w\,\overline B\), using unpadded binary strings for
\(A,B\). The common-parent result gives the two counts
\(9G(b)+c+\delta\), with \(\delta=0,2\), on the following branches.

| branch | \(P,Q\) | \(A,B\) | \(c\) |
|---|---|---|---|
| main, \(r\ge1\) | \(3r,5r\) | \(32P+11-J,\ 32Q+19-I-J\) | \(135r+14-3I-6J\) |
| offset, \(r\ge0\) | \(3r+2,5r+3\) | \(32P+10,\ 32Q+19\) | \(135r+98-3I\) |

Here \(I=r\bmod2\), \(0\le J\le1-I\) integral in the main branch.
The count \(G\) belongs to the transitive chain with one apex
beating the one sites.

For either value \(X=G\) or \(X=G+(c+\delta)/9\), put
\[
     u(X)=\sqrt{X/(15\cdot2^{m+10})}-r.
\]
The following enclosures include **all** widths, including zero.
\[
          1000u(X)\in
     \begin{cases}
           [107,127]&\text{main},\\
           [742,755]&\text{offset}.
     \end{cases}                                           \tag{3}
\]
To see this, let \(\nu\) read a word in binary and \(n=|b|\).
The weighted inversion formula in the
[two recursions](chan-pak-two-recursions-and-exact-counts.md)
implies
\[
 |G-Z|\le n,\qquad Z=\nu(b)\nu(\bar b)2^{-n}.
\]
Indeed the product counts forward inversions with weight
\(2^{d-1}\) at distance \(d\); the reverse-order terms sum to
at most \(n\) by a geometric series. The one extra count and
the adjacent bonuses together are at most \(n\).
By the prefix lengths,
\[
 Z/(15\cdot 2^{m+10})=(r+l)(r+h),\quad
 l=\frac{A+x-96r}{96},\quad h=\frac{B+y-160r}{160},
 \quad 0\le x,y<1 .
\]
For the main branch \(l\in[10,12]/96,\ h\in[18,20]/160\);
for the offset branch \(l\in[74,75]/96,\ h\in[115,116]/160\).
In either case the arithmetic mean of \(r+l,r+h\) exceeds the
geometric mean by at most \((l-h)^2/(8z)\), with \(z=r\)
in the main case and \(z=r+7/10\) otherwise.

We have \(n\le m+2r+15\) by the binary lengths of \(P,Q\).
Hence replacing \(Z\) by \(X\) changes the square root downwards
by at most \((2r+15)/(15360z)\), or upwards by at most
\((17r+27)/(30720z)\). Use the difference of squares with
denominator at least \(z\) or \(2z\) respectively, and
\((m+b)/2^m\le b\) for \(b\ge1\). Substitution gives (3),
using \(|l-h|\le1/48\) or \(1/16\), respectively.

Suppose now \(G'=9G+c+\delta\), \(m'=m+2j\). Then
\[
                  2^j r'-3r=3u(G+(c+\delta)/9)-2^j u'(G').
\]
The left side is integral. For \(0\le j\le5\), the only interval
on the right containing an integer has \(j=1\), offset followed
by main, and integer 2. This is a 24-case rational check. With
\([l,h],[l',h']\) the two rows of (3) in thousandths, the test
is whether \([3l-2^j h',3h-2^j l']\) contains a multiple of
1000. Thus \(r=2a,\ r'=3a+1\).

Finally, \(J'=1\) requires \(a\ge1\) since \(r'\) must be even.
The prefixes would be
\[
 A=192a+74,\ B=320a+115,\quad A'=288a+106,\ B'=480a+178.
\]
The forward inversions crossing the two outside words alone
contribute \(2^m AB\) to \(G\). The product bound above gives
\(G'\le2^{m+2}(A'+1)(B'+1)+n'\). But
\[
          9AB-4(A'+1)(B'+1)=192a-22,
\]
and \(2^m(192a-22)>m+6a+19\ge n'\) for \(a\ge1\).
This contradicts \(G'>9G\), proving (1).

## Which solid layers remove the additive term?

The old [7,21,63 ladder](collatz-7-21-63-square-sum-zsigmondy-chan-pak-ladder.md)
uses \(a_k=(7\cdot3^k-1)/2,\ b_k=a_k+1\).
Writing \(a'=3a+1\) gives \(b'=3b-1\), so the pairs are
\((3,4),(10,11),(31,32),(94,95),\ldots\). Equation (1) selects
precisely this affine map on the halved initial parameter, with
any initial \(a\) allowed. It does not supply the required branch
reset for iteration. The triangular layer \(T_a=a(a+1)/2\)
satisfies \(T_{a'}=9T_a+1\). For the first three pairs these
layers are \(6,55,496\).

Use the [triangular, square and hexagonal tiling correspondence](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md)
and [tetrahedral normalization](../05-knowledge/results/pollock_dual_solids_eight_bridge_20261203/README.md).
Write \(\Delta S(a)=S(a+1)-S(a)\), using the
[Pollock icosahedral and dodecahedral conventions, equations (1.1–2)](https://arxiv.org/pdf/2608.08019#page=1).

| Flat symbol | Spherical symbol | Solid polynomial \(S(a)\) | \(\Delta S(a)\) |
|---|---|---|---|
| \(\{4,4\}\) | \(\{3,3\}\) | shifted tetrahedron \((a^3-a)/6\) | \(T_a\) |
| \(\{3,6\}\) | \(\{3,4\}\) | octahedron \((2a^3+a)/3\) | \(4T_a+1\) |
| \(\{6,3\}\) | \(\{4,3\}\) | cube \(a^3\) | \(6T_a+1\) |
| \(\{3,6\}\) | \(\{3,5\}\) | icosahedron \(I(a)=a(5a^2-5a+2)/2\) | \(15T_a-5a+1\) |
| \(\{6,3\}\) | \(\{5,3\}\) | dodecahedron \(D(a)=a(3a-1)(3a-2)/2\) | \(27T_a-9a+1\) |

The flat column pairs the square tiling with the self-dual solid and
the triangular and hexagonal tilings with the two dual pairs in the
indicated order. This is a comparison of duality and flag types. Only
the solid polynomials enter the arithmetic.

In this table only the final two layers have the linear term
needed to remove \(270a+98\). More precisely, the change
\(S_*(3a+1)-9S_*(a)\) for \(S_*=uT_a+va+w\) equals
\(-6va+u+v-8w\). The first three rows each have \(v=0\).
For an affine rescaling of either of the last two the coefficient
of \(a\) uniquely fixes the multiplier, and the constant fixes
the translation. Both give exactly the same function
\[
 F(a)=9\Delta I(a)-10=5\Delta D(a)-6=135T_a-45a-1.
\]
Since \(F(3a+1)-9F(a)=270a+98\), (2) follows. Replacing \(F\)
by \(F-\delta/8\) makes the transfer homogeneous for fixed
\(\delta\). No additive-basis conjecture is invoked.

## The Fermat-prime boundary

The common divisor of all consecutive differences of \(F\)
is exactly \(45\), since \(F(a+1)-F(a)=45(3a+2)\).
Thus the odd primes making the correction constant are precisely
\(3,5\). They are also the odd prime valences admitting spherical
\(\{3,p\}\), by \(1/3+1/p>1/2\). Equality at 6 gives the
triangular tiling. This last classification concerns flag geometry.

For **any** Fermat prime \(p=2^{2^s}+1\ge17\), the values
\(F(a_k)\bmod p\) cover exactly \((p+1)/2\) residues, two
once and the rest twice over \(p-1\) consecutive rungs.
Indeed \(p=12d+5\). On multiplying \(1,\ldots,(p-1)/2\) by 3
and taking signed least residues, their absolute values are a
permutation. The negative signs occur for \(p/6<j<p/3\), an
odd number \(2d+1\). Multiplying gives \(3^{(p-1)/2}=-1\bmod p\).
As \(p-1\) is a power of two, 3 has full order. Hence \(a_k\)
visits all but \(-1/2\). The quadratic \(F\) identifies the two
roots \(a,-1/3-a\). Its fixed point \(-1/6\) gives one singleton,
while \(1/6\) loses its mate \(-1/2\) and gives the other.
No claim that the known Fermat primes exhaust the family is needed.

## Exact quotient-zero examples

**FINITE-EXACT.** Each row gives a separate numerical descent of
two levels read from right to left. At the first upward step use
offset \(r=2a\) and word \(w\). At the next use main \(r'=3a+1\),
\(J'=0\) and word \(w'\). Each upper choice adds the indicated
0 or 2 to its own lower count.

| \(a\) | \(w\) | \(w'\) | choices | \(G\) | \(G'\) | final |
|---:|---|---|---|---:|---:|---:|
| 3 | 0010010111 | 000001000110 | 2,2 | 715742155 | 6441680305 | 57975124111 |
| 10 | 001101011101 | 11010001100010 | 2,0 | 27080074343 | 243720671887 | 2193486051179 |
| 31 | 0111101 | 111101011 | 2,0 | 7741093595 | 69669850825 | 627028670129 |
| 94 | 000010011000111 | 11001100011100111 | 0,2 | 17930550018057 | 161374950187991 | 1452374551730137 |

The first and third final counts are prime. The fourth is
\(7\cdot207482078818591\) with prime cofactor. The
[checker](../04-computation/experiments/chan_pak_pollock_and_the_ternary_ladder.py)
counts paths independently by splitting at the apex and enumerating
the two sides within each ordinary block. It verifies the primes
by trial division, tests (3)'s rational bounds, and includes a
main-to-main width jump of five at \(4375721\to39381767\).
The tables give finite witnesses. Uniform exact coverage of primes
and sevenfold prime targets remains **OPEN**.

    python3 -B 04-computation/experiments/chan_pak_pollock_and_the_ternary_ladder.py
    python3 -OB 04-computation/experiments/chan_pak_pollock_and_the_ternary_ladder.py
