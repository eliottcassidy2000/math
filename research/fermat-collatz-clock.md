# Two time classes for the branch from 27

**PROVED.** Write \(n\ge3,\ k=2^n,\ M=2k,\ Q=2^k,\ P=Q+1,\ N=Q/M\).
Use the [moving counts](fermat-collatz-fixed-masks.md#the-two-moving-low-bits-on-the-same-branch)
\[
 g=3/2\bmod P,\quad x_i=28g^i-1,\quad
 A_i=N_{x_i}\bmod2,\quad B_i=N_{27x_i}\bmod2.
\]
This is the modular affine branch through 27. Any finite prefix has a
positive odd lift starting at a number congruent to 27. The ordinary
integer orbit starting at 27 uses other divisions too.

For every \(n\ge11\), **without a primality assumption**, the only
possible times for \(x_i=0\), or even for \(x_i+1\in\langle2\rangle\),
satisfy
\[
 i\equiv\begin{cases}
 1283\pmod {2048}&n\text{ odd},\\
 417\pmod {2048}&n\text{ even}.
 \end{cases}                                                     \tag{1}
\]
There is an exact refinement \(i=I_n\bmod M\) below. At a prime it
locates the entire discrepancy between two Pascal sums of the moving
counts. At a composite there must be a failed prediction on this
specific time class, even if the predicted value of \(A\)'s sum
holds on the first two tries as it does at \(F_5\).

## Character of the actual displacement

Take a primitive \(M\)-th root \(z\). For \(p^e\Vert P\), let
\(\chi_p\) on residue field units be the unique character to \(\mu_M\)
reducing to \(a^{(p-1)/M}\) at \(z\mapsto2\bmod p\). Define
\(\chi=\prod_{p^e\Vert P}\chi_p^e\) on units modulo \(P\).
These orientations matter in the
[aggregate of local characters](fermat-multiplicative-degree.md).
Here \(\chi(2)=1\) because \(\sum e(p-1)\equiv P-1\equiv0\bmod M^2\),
and \(\chi_p(-1)=1\) since \(p\equiv1\bmod2M\).

Define
\[
 T_n=(3^{k/2}-1)/M\bmod M,\qquad
 W_m(c)=\prod_{0<j<m,\ j\ {\rm odd}}
       (1-cZ^{-j^{-1}})^{6-\lfloor7j/m\rfloor}
          \quad\text{in }\mathbb F_7[Z]/(Z^{m/2}+1).
\]
Here \(m\) is a power of two, inverses are modulo \(m\), and \(c=2,4\).
For \(m\ge16\) write \(W_m(c)=Z^{-7E_m(c)}\) with \(E_m(c)\bmod m\).
We justify the monomial and the identity
\[
 \chi(x_i+1)=z^{E_M(2)-iT_n},\qquad
 I_n=E_M(2)T_n^{-1}\bmod M.                                     \tag{2}
\]
The inverse exists by repeated squaring from \(3^2=1+8\).
The exponent \(E_M(2)\) is odd since the quadratic character of 7
at \(P\) is negative by reciprocity and \(P=3,5\bmod7\).

### Extending the signed formula to every Fermat number

The [early Pépin sign calculation](fermat-early-pepin.md#2-recovering-the-orientation-of-the-character)
and the [odd cocycle](fermat-earlier-phases.md#one-cocycle-for-all-odd-multipliers)
were stated for a prime. Here are the needed changes.
For \(s=4,8,\ldots,M\) put \(z_s=z^{M/s},\ c_s=2^{M/s}\) and
\(\chi_{p,s}=\chi_p^{M/s}\). Use one primitive additive root of order
\(p\) per field and form \(G_s=\prod g(\chi_{p,s})^e\), with \(g(\psi)\)
the usual Gauss sum. All \(\sigma_a\) act by exponent \(a\) on \(z\)
and fix the odd-order additive roots.

* At level \(s\), the product of the
  \(\pi_j=1-c_s z_s^{-j^{-1}}\) over odd \(j\bmod s\) is \(P\).
  At each \(p\), \(c_s\) has order \(s\), so these branches split
  completely and only \(\pi_j\) vanishes at \(z_s\mapsto c_s^j\).
  Its valuation there is \(e\). The binomial argument in the linked
  proof gives simple vanishing of the local Jacobi sum at that branch
  exactly when \([aj]_s+[bj]_s<s\) for powers \(a,b\) with nontrivial
  characters and product. Multiplication with multiplicities therefore
  gives the same divisors as in that proof, including for repeated primes.
  Conjugate absolute values multiply too. Thus
  \(G_M^3/\sigma_3G_M\) has the factorization (3) there up to \(\mu_M\).
* Likewise \(G_s^2/G_{s/2}=\prod J(\chi_{p,s},\chi_{p,s})^e\)
  is \(U_s=\prod_{j<s/2,\ j\ {\rm odd}}\pi_j\) up to \(\mu_s\), with
  \(G_2\) the product for the quadratic characters. The quotient is a
  sign. In the change of variables to the quadratic Jacobi sum the local
  multiplier \(\chi_{p,s}(4)^{-1}\) cancels in the product since
  \(\chi(2)=1\). The involution of exponent \(s/2-1\) therefore fixes the
  product for \(s\ge8\), exactly as in the linked proof. At \(s=4\),
  pairing around \(1/2\) gives the aggregate unpaired term
  \(\chi(1/4)^{M/4}=1\) modulo 2, excluding the two imaginary units.
  Since \(G_2^2=P\), this gives \(G_M^M=P\prod_s U_s^{s/2}\).
* The [sign argument at 2](fermat-early-pepin.md#3-fixing-the-last-sign-at-2)
  now applies verbatim. It uses this full power, the root-of-unity
  ambiguity and trivial action of \(\sigma_3\) on the residue field
  over 2, still valid since all additive roots have odd order. Thus (3)
  there is exact with \(G_M\). The odd cocycle proof applies since
  \(G_M\sigma_{-1}G_M=P\), and the full power and descent just proved
  give its other inputs.

Reduction at \(3\) or \(7\) uses Frobenius in each field's Gauss sum
separately, giving
\(G_M^a/\sigma_aG_M=\chi(a)^{-a}\) in the reduction for \(a=3,7\).
Neither divides \(P\). The
[sum modulo three](fermat-early-pepin.md#4-reduction-at-3-and-the-collatz-quotient)
then gives \(\chi(3)=z^{-T_n}\). At seven we get
\(W_M(2)=\chi(7)^{-7}\) in every reduction, hence in the full
quotient ring because the cyclotomic polynomial is separable there.
Level \(M\) in the calculation for \(n+1\) similarly gives \(W_M(4)\).
This proves monomiality and (2).

### Across widths

The cocycle descent from \(2M\) to \(M\) gives
\(E_{2M}(2)\equiv E_M(4)\bmod M\) and
\(E_{2M}(4)\equiv E_M(2)\bmod M\), since squaring swaps 2 and 4
modulo 7. Equivalently square \(W_{2M}(c)\) and pair the lifts as in
the cocycle descent. Its correction \(\sigma_7 U/U^7\) equals one
by Frobenius. The two phases also satisfy
\[
 E_M(2)+E_M(4)\equiv-(7^{M/2}-1)/M\pmod M .
\]
Indeed \(1-c^{-1}Z^{-j^{-1}}=-c^{-1}Z^{-j^{-1}}(1-cZ^{j^{-1}})\).
The exponent sum is \(3M/2\), divisible by six. Opposite exponents
add to six and \((1+c^{M/2})^6=1\). Thus the product of the two
words is \(Z^{\sum j^{-1}\lfloor7j/M\rfloor}\).
Multiplying \(7j/[7j]_M\) over all odd \(j\) modulo \(M^2\) evaluates
the sum as \(7(7^{M/2}-1)/M\bmod M\), proving the formula.

Squaring also gives \(T_{n+1}\equiv T_n+M/2\bmod M\).
Consequently \(I_{n+2}\equiv I_n+M/2\bmod M\), so each parity of
\(n\) stabilizes modulo \(k\). The finite starts
\(I_{10}=1441,\ I_{11}=1283\) yield (1), since
\(I_{12}\equiv1441+1024=417\bmod2048\).

A useful consequence concerns actual powers. For \(h\le n+1\),
if \(x_i+1\) is a \(2^h\)-th power modulo \(P\), then
\(i\equiv I_n\bmod2^h\). At a prime the converse holds since
\(\chi\) has order \(M\) on the cyclic unit group. For instance the
following entries are upper bounds on \(h\), exact at a prime, for
every \(n\ge11\).

| time \(i\) | 1 | 3 | 19 | 27 | 33 |
|---|---:|---:|---:|---:|---:|
| odd \(n\) | 1 | 8 | 4 | 3 | 1 |
| even \(n\) | 5 | 1 | 1 | 1 | 7 |

## A second resolution of the Pascal fold

Write \(D=1+S\) over \(\mathbb F_2\), with \(S\) the time shift.
Let \(b_n(j)=[((1+2^j)/P)=-1]\) denote the
[Jacobi bit](fermat-inverse-marks.md#predicting-a-square-at-1-or-27),
zero at \(j=k\). Define
\[
 \widehat B_i=b_n(k+E_M(2)-iT_n),\qquad
 \widehat A_i=\widehat B_i\oplus[i=I_n\bmod M].
\]
Both predictions are defined without a primality assumption. Their
cyclic ranks are \(k+2\) for \(\widehat B\) and \(M\) for
\(\widehat A\). Indeed \(D^k\widehat B_i=1+i\bmod2\) by the inverse
bits formula and \(\widehat A\) has odd weight.

**PROVED.** At a prime,
\[
 D^{Q-M}(A,B)_i=\bigoplus_{j=0}^{N-1}(A,B)_{i+Mj}
         =(\widehat A_i,\widehat B_i).
\]
The first equality follows from the binary digits of \(Q-M\).
The \(x_{i+Mj}+1\) run over a coset of the \(N\)-th roots of unity,
so the product of the \(x_{i+Mj}\) is
\(1-(28g^i)^N=1-2^{E_M(2)-iT_n}\) by (2). When no term vanishes,
its nonsquare bit is precisely the sum for \(B\), and the sum for
\(A\) agrees since \(N\) is even. When \(i\equiv I_n\bmod M\)
exactly one term vanishes and the product omitting it is \(-N\)
by differentiating \(X^N-1\). That is a square, so the two sums
are respectively zero for \(B\) and one for \(A\).

At a composite write \(R=\operatorname{ord}_P(3)=\alpha d\) with
\(\alpha\) dyadic and \(d\) odd. The
[order bound](fermat-carry-moment-ranks.md#1-the-block-recursion-and-the-two-lifts)
gives \(2M\mid R<Q/(4k)\), so \(d<Q/(16k^2)\). For either actual
word \(F=A,B\), each \(i\) satisfies
\[
 \bigoplus_{j<d}(D^{Q-M}F)_{i+Qj}=0 .
\]
Indeed the sum of translates of \(F\) by \(Qj\), \(0\le j<d\),
has period \(\alpha\), hence is killed by \(D^{Q-M}\) since
\(Q-M\ge\alpha\). Both predictions have period \(M\).
In particular **an odd number of failures** of the prediction
\((D^{Q-M}A)_{I_n+Qj}=1\) must occur in that range. This gives a
single prescribed class of tests using the known bound on \(d\).
**OPEN.** Neither the unconditional restriction on zero times nor the
composite implication proves that any of these failures occurs for
every \(n\ge33\). The aggregate character itself agrees with its
prediction even at composites.

For the other target 513, the [six classes at 19](fermat-tripling-at-19.md#two-targets-on-one-branch)
give the relative time offset on this same branch.

## Finite controls

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/fermat_collatz_clock.py`.
The checker multiplies both words at \(3\le n\le11\), compares
the phases of 2, 3 and 7 with all local components through \(n=9\),
and computes both folds on the complete prime periods at \(n=3,4\).
For \(F_5\), \(I_5=35\). Over the 87245 shifts by \(Q\), the sum
for \(A\) disagrees 43699 times, first at \(j=2\). This last
calculation uses \(P=641\cdot6700417\) and the period
\(R=11167360\) from [the 27 calculation](fermat-27-synthesis.md).
For these two distinct prime factors \(N_x\) has even parity at
every nonunit. At a unit its parity is the XOR of the two local
square indicators, by summing over the three nonzero idempotents.

SHA-256 of checker and standard output, respectively

    3c72264b09682171b2d09b40a5ebb138ad01398bd01245288eb8ddcf1f980576
    928b8da6e64423c7cc06da7eff542abb99d0cb73c619bb06fe7ea0aa62d48b1b
