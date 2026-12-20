# Changing individual anchored minors along one Collatz run

**FINITE-EXACT.** At \(F_{12}\) take the six points
\[
                 319,\ 479,\ 719,\ 1079,\ 1619,\ 2429
\]
in the [path from 27](fermat-27-six.md). There are \(2^{15}\)
explicit positive odd starts with the same first 28 accelerated
Collatz branch exponents as 27, including 27 itself. Their six
points agree with the originals modulo the entire remaining cofactor
after removing the six listed primes. Yet the **15 off-diagonal
anchored minors** can be switched independently. The difference
in each selected entry is the same nonzero polynomial.

The mechanism uses two prime coordinates for a cut, three for a
genuinely quadratic switch, and six for a simultaneous assignment
of the complete graph. The only input from the cofactor is that
the six points remain units. This gives no conclusion about which
of the 15 entries of the original path are already nonzero.

## The common polynomial

**PROVED.** Write \(P=F_n=2^{2^n}+1,\ n\ge3\), and use the
[height pairing](fermat-height-pairing.md)
\[
  \Delta(s,t)=B(3,3)B(s,t)+B(s,3)B(3,t),\quad
  d=\deg B(3,3),\quad C=Y^d B(3,3).
\]
Put \(D=[Y^{2d}]\Delta\). We have \([Y^{2d}]C=1\).

Select \(\ell\) distinct primes \(p\parallel P\) at which the
nonsquare bit of 3 has a common value \(b\). Let \(M\) be their
product and \(R=P/M\). Fix unit observations \(z_i\) modulo \(R\).
Let \(v_i\in\mathbb F_2^\ell\) be the nonsquare bits of \(z_i\)
on the selected primes. Compare two choices \(v_i,v'_i\) with
the same parity at each position. All selected prime weights in
the height formula equal \(Y^d\), since the primes occur once.
Thus \(B(3,z_i)\) is unchanged, and the full polynomial change is
\[
 \boxed{\ \Delta'(z_i,z_j)+\Delta(z_i,z_j)=
      C\big(v'_i\cdot v'_j+v_i\cdot v_j\big).\ }                \tag{1}
\]
Unknown multiplicities in \(R\) are allowed. In particular a unit
change of dot product toggles the bit \(D\). Zero in this bit
alone need not imply a zero polynomial.

## Cuts and the first nonlinear switch

With two primes use \(v_i=(1+x_i,x_i)\) at the \(m\) points.
Relative to \(x=0\), the switch bit on \(ij\) is \(x_i+x_j\).
Fix \(x_0=0\). On any spanning tree, including the consecutive
path, the \(2^{m-1}\) settings give every binary edge word
**exactly once**. One reconstructs the consecutive settings by
cumulative XOR from the edge changes. On a cycle the changes
must sum to zero.

With three primes put
\[
       v_i=111+x_i\,110+y_i\,101 .
\]
Both added vectors have even weight and their mutual dot product
is one. The switch relative to the all-\(111\) choice is
\[
                       x_i y_j+y_i x_j .                       \tag{2}
\]
A single one at position \(a\) in \(x\) and at a different
position \(b\) in \(y\) changes **only** the pair \(ab\). This
breaks the cycle constraint of the two-prime construction.
The products here are between local sign controls. No identification
with a product of two raw carry bits is needed.

## All edges at once

Let \(\ell=m\), and suppose the baseline parity vector
\(f=(v_i\cdot v_i)_i\) is nonzero. Every symmetric binary
\(m\times m\) matrix \(G\) with diagonal \(f\) is the Gram
matrix of some \(m\) vectors in \(\mathbb F_2^m\). Hence by (1)
the changes on **all** unordered pairs can be prescribed.

For a constructive proof, peel off one square \(u u^{\mathsf T}\)
using a pivot \(G_{ii}=1\) and \(u=G e_i\). This clears its
row and column and drops the rank by one, by elimination. Continue
until the residual form is alternating. A one at \(ij\) in the
alternating part gives columns \(a,b\) there. Subtracting
\(ab^{\mathsf T}+ba^{\mathsf T}\) clears those two positions and
drops the rank by two. Absorb this term into any previously
obtained square using
\[
 ww^{\mathsf T}+ab^{\mathsf T}+ba^{\mathsf T}
   =\sum_{u\in\{w+a,\,w+b,\,w+a+b\}}uu^{\mathsf T}.
\]
The initial nonzero diagonal supplied a square to start with.
Pad the resulting list of columns by zeros to length \(m\).

The nonzero diagonal matters for even \(m\). At zero parity every
vector lies in the even subspace, whose radical then contains
the all-ones vector. Gram rank is at most \(m-2\), so a
nonsingular alternating target is impossible.

## Realizing the switches on genuine trajectories

**PROVED.** For \(n\ge33\), use a fixed branch word with all
exponents in \(\{1,2\}\) and at most
\(\lfloor(n+2)/2-\log_2(n+2)\rfloor\) steps. At each selected prime
every column of local signs along the word occurs, by the
[local character bound](fermat-collatz-minor-paths.md) on distinct
affine roots. Prescribe one such initial residue per selected
prime, the baseline start modulo \(R\), and the low bits giving
the chosen branch word. CRT gives a positive odd start. This
works for a block after any fixed finite prefix of accelerated
odd steps, since its affine slope is a unit at every odd prime
dividing \(P\). The low bits must then encode the prefix too.

Consequently at any squarefree \(F_n\) with \(n\ge33\) and at
least three prime factors there is a two-prime switch for every
such word, by pigeonhole. With at least five factors the
three-prime switch is available. With at least \(2m-1\) factors
and \(m\) allowed observations, there are \(m\) primes of one
type, so one can choose nonzero baseline parity and prescribe
the entire off-diagonal binary table. For an externally fixed
baseline the parity condition must be checked.

**FINITE-EXACT.** In the 27 experiment, points 23 through 28
are the displayed six, counting 27 as point zero. The cumulative
numbers of divisions by two are 33 at point 23 and 38 at point 28.
For
\[
        z_0=27+2^{39}R c,\qquad
        z_{23}=319+64\cdot3^{23}R c,
\]
the low bits force the same 28 branch exponents. At each selected
prime choose \(z_{23}\) with the required six signs by iterating
\(v\mapsto(3v+1)/2\) modulo that prime. Representatives through
4096 realize all 64 words at every prime used. The equations
determine \(c\bmod M\), so one may take \(0\le c<M\).

* On the [factor lists](fermat-27-six.md), a same-bit pair exists
  at \(9,10,11,12,13,15,16,18,19,25,27,30\). At each of those
  indices the two-prime family gives 32 distinct starts, one per
  five-bit word on consecutive edges. The reference choice \(x=0\)
  of this family need not be 27.
* At \(F_{12}\), the first three listed primes give all 4096
  settings of the two six-bit inputs in (2).
* At \(F_{12}\), all six listed primes have \(b=1\). On the
  actual block from 27 the vector of parities in time order is
  \(010010\). Its nonzero entries are at 479 and 1619.
  Thus the full construction works relative to **27 itself**.
  For the empty change keep \(c=0\). There is exactly one
  all-ones off-diagonal top table among the 32768 constructed
  starts, even without knowing which table 27 had.

## How many off-diagonal patterns survive with fewer primes?

**PROVED.** Keep the parity vector \(f\) fixed. For \(m\) observations
let \(G\) be the Gram matrix on the selected primes, and set
\(A=G+ff^{\mathsf T}\), an alternating matrix. The change from the
original \(A\) is exactly the switch mask in (1).

* For \(\ell=2h+1\), write \(v_i=f_i\mathbf1+w_i\) with \(w_i\)
  in the even subspace. This subspace is nondegenerate alternating
  of dimension \(2h\). Thus \(A\) runs over **all** alternating
  matrices of rank at most \(2h\). Indeed alternating elimination
  expresses any such matrix as a sum of at most \(h\) terms
  \(ab^{\mathsf T}+ba^{\mathsf T}\), one for each symplectic pair.
* For \(\ell=2h+2\), write \(v_i=f_i e_1+x_i\mathbf1+w_i\), with
  \(w_i\) even and its first coordinate zero. The same construction
  now adds \(fx^{\mathsf T}+xf^{\mathsf T}\) to the alternating
  Gram matrix. For \(f\ne0\) these additions give precisely the
  kernel of restriction to \(\ker f^{\mathsf T}\), as seen in
  a basis adapted to that hyperplane. The restriction must have
  rank at most \(2h\), and every such restriction lifts by setting
  the extra row and column to zero in this basis. Each has exactly
  \(2^{m-1}\) lifts.

**FINITE-EXACT.** Select the first \(\ell\) listed primes at
\(F_{12}\) and preserve the actual path from 27 everywhere else.
Reading the first point as bit zero, the six successive \(f\)
masks are \(46,20,15,13,50,18\). All are nonzero. The numbers
of distinct masks of changes on the 15 pairs are therefore

| Selected primes | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Distinct changes | 1 | 32 | 652 | 4992 | 18880 | 32768 |

For these counts, appending a row and column to an alternating
matrix of size \(m\) and rank \(r\) gives \(2^r\) choices keeping
the rank and \(2^m-2^r\) raising it by two, according as the new
column above the diagonal lies in the old image or outside it.
The checker also tests all 32768 masks against the six nested
conditions. Every permitted setting is realized by the same local
sign construction as above.

At three primes the two controls in (2) recover the
[alternating plane at \(F_9\)](fermat-height-labels.md#where-the-rank-first-appears).
The product is one precisely between distinct nonzero two-bit
values. Of the 4096 settings, each of the 651 rank-two matrices
has six descriptions, one per ordered basis of its image.
The zero matrix has the remaining 190 settings. These are
counts before translating by the fixed baseline matrix.

## An explicit all-hit start when the cofactor is free

**FINITE-EXACT.** Keep the same branch exponents at \(F_{12}\)
but require \(z_{23}=-1\bmod R\). This residue stays fixed for
each of the five steps. In the listed prime order impose
\[
                       z_{23}\equiv (3,13,23,8,4,319)
\]
coordinate by coordinate. These residues give the six singleton
sign words, so \(v_i=e_i\). For a concrete positive starting
integer take \(z_0=27+2^{39}a\), where \(a\) is the least
nonnegative solution modulo \(P\) to
\(319+64\cdot3^{23}a\equiv z_{23}\). Every cofactor sign is
zero because \(-1\) is locally square. Hence for distinct
positions \(B(z_i,z_j)=0\) and \(B(3,z_i)=Y^d\), giving
\[
                         \Delta(z_i,z_j)=Y^{2d}.
\]
The diagonal top bits vanish. The binary table is the adjacency
matrix of \(K_6\), invertible in characteristic two. This gives
a **single trajectory** with six independent observations.
The chosen start depends on known factors and is different from 27.

Run the [checker](../04-computation/experiments/fermat_27_switch.py)
with PARI/GP installed.

    python3 -B 04-computation/experiments/fermat_27_switch.py

It certifies the prime inputs, checks simple divisibility, builds
the local sign tables, checks the cut and product families, and
constructs all 32768 starts at \(F_{12}\) with their 28 exponents.
The last calculation separately checks the all-hit congruences.
The general construction requires suitable prime coordinates.
Forcing a hit without assuming them at unknown indices is **OPEN**.

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
certified factors 20
9 two axes (2424833, 7455602825647884208337395736200454918783366342657) distinct paths 32
10 two axes (6487031809, 4659775785220018543264560743076778192897) distinct paths 32
11 two axes (319489, 167988556341760475137) distinct paths 32
12 two axes (114689, 26017793) distinct paths 32
13 two axes (2710954639361, 2663848877152141313) distinct paths 32
15 two axes (2327042503868417, 168768817029516972383024127016961) distinct paths 32
16 two axes (825753601, 188981757975021318420037633) distinct paths 32
18 two axes (13631489, 81274690703860512587777) distinct paths 32
19 two axes (70525124609, 37590055514133754286524446080499713) distinct paths 32
25 two axes (25991531462657, 204393464266227713) distinct paths 32
27 two axes (151413703311361, 231292694251438081) distinct paths 32
30 two axes (640126220763137, 1095981164658689) distinct paths 32
F12 two binary controls per point 4096
F12 distinct masks by coordinate count [1, 32, 652, 4992, 18880, 32768]
F12 parity 18 all edge switches 32768
F12 singleton local residues [3, 13, 23, 8, 4, 319]

c917477f40466450d1de013f12901a0a1f66b90496248576d89740b8b64a7a29 fermat_27_switch.py
71a7c054e84008c258a0740cede2f8e6daba3b278848c10225adc79eece0bfbf stdout
```

</details>
