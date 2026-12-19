# How many signed powers of two must a Fermat witness use?

**PROVED.** Put \(m=2^n,\ F_n=2^m+1\). An odd-order unit different
from one certifies compositeness. Conversely every composite \(F_n\)
has one. Indeed if its unit group had power-of-two order, the formula
for Euler's totient would force \(F_n\) to be a squarefree product of
Fermat primes. This contradicts pairwise coprimality, since an odd
prime with predecessor a power of two has the form \(F_j\). Now
apply Cauchy's group theorem. See the odd-order route in
[THM-4847, Fermat-prime barriers](../01-canon/theorems/THM-4847-fermat-primes-barriers-to-proving-exactly-five-the-function-field-analogue-and-why-tournament-counts-are-blind-while-three-state-counts-are-pepin.md).

Here the bit positions can move arbitrarily with \(n\). We give
a quantitative obstruction to this route, and also to sparse
expressions for a square root required at any new Fermat prime.

## Two inequalities

A signed sum has terms \(\pm 2^{a_j}\) with arbitrary integer
exponents, interpreted modulo \(F_n\). Write \(P,Q\) as sums with
\(p,q\ge1\) terms respectively, and put \(s=p+q\).
For \(T\ge2\) let
\[
 B(s,T)=\max\left\{\sum_{j=1}^s h_j:
      h_j\in\mathbb Z_{\ge0},\quad
      \sum_{j=1}^s(2^{h_j}-1)\le T-2\right\}.
\]
Convexity gives \(B(s,T)\le s\log_2(1+(T-2)/s)\). More precisely,
take \(k=\lfloor\log_2(1+(T-2)/s)\rfloor\). Then
\[
 B(s,T)=sk+\left\lfloor
              \frac{T-2-s(2^k-1)}{2^k}\right\rfloor.
\]
For fixed sum, moving one unit from the largest to the smallest
entry saves cost whenever they differ by at least two. Thus the
cheapest allocation has only two consecutive levels.

1. **Odd powers.** Let \(t\ge3\) be odd. If
   \(P^t\equiv Q^t\) and \(P\not\equiv Q\pmod{F_n}\), then
   \[
                m\le t^{s-2}B(s,p^t+q^t).                       \tag{1}
   \]
   This even allows nonunits. For a nonidentity unit of fixed odd
   order \(t\), any representation as \(P/Q\) with invertible \(Q\)
   requires \(s\ge n/\log_2 t-O_t(\log n)\).
   At fixed \(s\), one needs \(t\gg_s 2^{n/(s-1)}\).

2. **A prime necessity.** Let \(n\ge3\) and
   \(i=2^{m/2}\pmod{F_n}\). If
   \(P^2\equiv(1+i)Q^2\) with \(Q\not\equiv0\pmod{F_n}\), then
   \[
                m\le 2^{s-1}B(s,p^2+2q^2).                    \tag{2}
   \]
   Thus \(s\ge n-O(\log n)\). A prime \(F_n\) must admit such a
   root with \(Q=1\). In fact \(2\) has order \(2m\),
   and \((1+i)^2=2^{1+m/2}\) has the same order. Thus \(1+i\)
   has order \(4m\), which divides \((F_n-1)/2\) for \(n\ge3\).
   In the cyclic group at a prime this implies it is a square.

For \(s=2\) both premises are impossible. A quotient of monomials
is a power of two since \(2^m=-1\). Its order divides \(2m\),
so it can neither have nontrivial odd order nor square to \(1+i\).
The estimates follow by taking logarithms. For example in (1),
\(B\le s(1+t\log_2 s)\). At \(n=33\) the lower bounds on total
terms are **19** for a nontrivial cube-root quotient and **27**
for a square root of \(1+i\). Use \(p^t+bq^t\le 1+b(s-1)^t\)
for \(b=1,2\), by convexity.

**OPEN.** These are necessary sizes. They give neither a construction
of odd-order units at all larger indices nor a proof that some
required root is absent. A root may have a long signed expansion.
The dyadic hypothesis on \(m\) matters. Already for \(m=3\),
\(4^3\equiv1\pmod9\) with \(4\ne1\).

## Recording the carries

Use \(s\ge3\). In case (1) take \(b=1\) and keep the stated \(t\).
In case (2) take \(b=2,t=2\). Set
\[
      M=m/b,\qquad T=p^t+bq^t.
\]
Suppose the relevant premise holds but
\(M>t^{s-2}B(s,T)\). Write \(a\in\mathbb Z^s\) for the term exponents.
Expand the vanishing congruence into \(T\) signed leaves of the form
\[
          \pm 2^{v\cdot a+eM+h}.
\]
Initially \(h=0\). The vector \(v\) has nonnegative entries summing
to \(t\), all on the \(P\) side or all on the \(Q\) side.
The label \(e\) is zero except on the extra \(iQ^2\) leaves,
where it is one.

Compare two active terms with exponents congruent modulo \(m\).
If the exponent difference is \(km\), their unsigned ratio is
\((-1)^k\). Cancel when the signed terms are opposite. When equal,
retain the term of smaller \(h\) and increase its \(h\) by one,
thereby doubling it. This continues to the empty sum. Otherwise
the surviving terms would have distinct exponent residues modulo
\(m\), giving after sign adjustments a nonzero integer of absolute
value at most \(2^m-1\) congruent to zero.

For each comparison record the equality
\[
      (v-v')\cdot a=(bk-e+e')M+h'-h .
\]
Stack these as \(Aa=K M+\delta\) with integer matrix \(A\)
and integer columns \(K,\delta\). Assign potential \(2^h\)
to each term. A carry spends
\(2^{\max(h,h')}-2^{\min(h,h')}\ge 2^{|h'-h|}-1\).
Cancellation spends at least two more than this lower bound.
Since there is at least one cancellation and the initial potential
is \(T\), we have
\[
                \sum_j(2^{|\delta_j|}-1)\le T-2.              \tag{3}
\]
In particular any selection of at most \(s\) rows has total
absolute offset at most \(B(s,T)\).

## Moving the exponent without breaking the equalities

Put \(r=\operatorname{rank}_{\mathbb Q}A\le s-1\), since every row
sums to zero. Each \(r\)-minor has absolute value at most \(t^r\).
Indeed each full row divided by \(t\) is a convex combination of
differences of coordinate unit vectors. Determinants on restricted
difference rows are zero or \(\pm1\). Expand at a row with at most
one nonzero, or use the zero row sums if all rows retain both
entries. Now apply multilinearity.

When \(r=s-1\), every such minor is divisible by \(t\).
Only one column was deleted, so one entire side of the variables
survives. Summing those columns in place of one of them gives
entries in \(\{0,t,-t\}\).

Every \((r+1)\)-minor of \([A\ K]\) vanishes. Indeed for a potentially
nonzero minor replace its last column \(K\) by \(-\delta/M\),
using \(Aa=KM+\delta\). This does not change the determinant since
the \(r\) selected columns of \(A\) must span its column space.
Expansion and (3) give the absolute bound
\[
                    t^r B(s,T)/M.
\]
For \(r\le s-2\) this is below one. For \(r=s-1\) it is below
\(t\), and the original integer determinant is divisible by \(t\)
by expansion along \(K\).

By Cramer's rule there is an integer vector \(u\) satisfying
\[
                           Au=DK
\]
for \(D\) the absolute value of a nonzero \(r\)-minor of \(A\).
Use \(D=1,u=0\) at rank zero. The power-of-two part of \(D\)
divides \(M\). For odd \(t\) it is at most \(t^{s-2}\), using
\(t\mid D\) in full rank. For \(t=2\) use \(D\le2^{s-1}\)
and \(B(s,T)\ge2\) since \(T\ge6\). In both cases \(M\)
is a power of two.

## Lifting to characteristic zero

Write \(D=2^v d\) with \(d\) odd and
\(M=D\lambda+c,\ 0\le c<D\). Thus \(2^v\mid c\) and
\(\gcd(c,d)=1\). Let \(\eta\) be a primitive \(2b\)-th root
of unity, corresponding to \(2^M\) in the congruence.
Choose a primitive \(2^{v+1}b\)-th root \(\theta\) with
\(\theta^D=\eta\). Set
\[
        \alpha=\theta\,2^{-c/D},\qquad \alpha^D=\eta\,2^{-c}.
\]
Here the radical is positive real. The field \(E=\mathbb Q(\alpha)\)
equals \(\mathbb Q(\theta,2^{1/d})\). Indeed \(\alpha^d\)
recovers \(\theta^d\) up to a rational power of two and hence
recovers \(\theta\). Bézout then gives \(2^{1/d}\).
The cyclotomic degree \(b2^v\) and the Eisenstein degree \(d\)
are coprime. Consequently \([E:\mathbb Q(\eta)]=D\), so
\(X^D-\eta 2^{-c}\) is the minimal polynomial over \(\mathbb Q(\eta)\).

Replace each \(2^{a_j}\) by
\[
                 U_j=2^{a_j-\lambda u_j}\alpha^{u_j}
\]
and each \(2^M\) label by \(\eta\). Every recorded comparison
retains its unsigned ratio. In fact the lifted ratio equals
\[
        (2^c\alpha^D)^{bk-e+e'}\eta^{e-e'}=(-1)^k .
\]
Thus exactly the same cancellations and carries give, for the
lifted sums in \(E\), either
\[
       \widetilde P^t=\widetilde Q^t
       \quad\text{or}\quad
       \widetilde P^2=(1+\eta)\widetilde Q^2 .
\]
All identities in \(\mathbb Z[1/2,\eta,\alpha,\alpha^{-1}]\)
specialize back by \(\eta\mapsto 2^M,\ \alpha\mapsto 2^\lambda\).
Indeed \(\eta\) satisfies \(X+1\) or \(X^2+1\), and the displayed
monic minimal polynomial for \(\alpha\) also vanishes under the
substitution. Monic division suffices since the constant term is
a unit. In particular the lifted inputs specialize to the originals.

* The field \(E\) contains no nontrivial odd root of unity.
  Over \(\mathbb Q(\theta)\) it has odd degree \(d\), whereas
  adjoining a primitive root of any odd prime order \(l\) to
  that cyclotomic field gives even degree \(l-1\) by the
  cyclotomic degree formula. Thus in the first case
  \(\widetilde P=\widetilde Q\), including the zero case.
  This contradicts the original inequality of residues.
* In the second case \(\widetilde Q\ne0\) by specialization.
  A square root of \(1+\eta\) has fourth power \(2\eta\).
  Enlarge the cyclotomic part by a primitive sixteenth root
  of unity. Dividing by a fourth root of \(\eta\) would then
  produce a fourth root of two and hence the real fourth root
  as well. The enlarged cyclotomic field contains \(\sqrt2\)
  but omits \(2^{1/4}\), since every subfield is Galois over
  \(\mathbb Q\) whereas \(\mathbb Q(2^{1/4})\) is not.
  Adjoining \(2^{1/d}\) still gives odd degree by the same
  coprimality argument, so it cannot supply that quadratic
  extension. This is the second contradiction.

## Exact controls

Run the [checker](../04-computation/experiments/fermat_sparse_torsion.py)
with Python 3.10 or later.

    python3 -B 04-computation/experiments/fermat_sparse_torsion.py
    python3 -OB 04-computation/experiments/fermat_sparse_torsion.py

**FINITE-EXACT.** These minimum total weights allow both signs
and arbitrary positions in numerator and denominator.

| Modulus | Requirement | Minimum | Example \((P,Q)\) |
|---|---|---:|---|
| \(F_3\) | Square root of \(1+i\) | 4 | \((1,8+2+1)\) |
| \(F_4\) | Square root of \(1+i\) | 5 | \((128+1,4096-256-16)\) |
| \(F_5\) | Nonidentity unit of order three | 8 | \((2-2^8-2^{14}-2^{28},1+2^7-2^{20}-2^{22})\) |

The last two integers have the same cube \(3742037687\) modulo
\(F_5\). To prove minimality the checker reduces exponents modulo
\(m\), absorbing signs. Repeated positions cancel or carry and
therefore cannot occur in a shortest representation. Multiplying
both sides by a signed power of two can fix a positive term at
position zero on one side. In the cube test that side may be
chosen longer, by inversion. The six possible longer lengths
for total weight below eight give respectively
\(1,62,1860,35960,503440,5437152\) normalized words. Each is
checked against all allowed shorter or equal lengths.

A separate check at \(F_8\) uses all 130,048 distinct residues
of one or two signed terms. Cubing is injective there, and no
square in that set of squares equals \(1+i\) times another.
This finite check concerns only those words.

Both modes give the same standard output, with SHA-256
`042e839be89d7e1743f837700cf364944f8a9c6134bc3eb53b3012e962281383`.

    F_33 lower bounds for square root and nontrivial cube quotient (27, 19)
    F_3 minimum total weight for square root of 1+i = 4
    F_4 minimum total weight for square root of 1+i = 5
    F_5 minimum total weight for nontrivial cube-root quotient = 8
    Normalized longer words [1, 62, 1860, 35960, 503440, 5437152]
    F_8 distinct nonzero words with one or two terms 130048
