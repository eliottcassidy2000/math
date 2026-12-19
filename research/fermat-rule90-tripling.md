# Rule 90, ternary digits and the signed weights on the actual Fermat orbit

**PROVED.** Let \(n\ge3\) and write
\[
 k=2^n,\quad P=F_n=2^k+1,\quad D=k-n-1,\quad
 N=2^D,\quad K=kN=(P-1)/2,\quad i=2^{k/2}\pmod P .
\]
Write \(w(r)\) for the minimum number of signed powers of two
representing \(r\bmod P\). Distinguish the two time variables
\[
 y_j=3^j\bmod P,\qquad W_j=w(y_j),\qquad x_t=y_{2^t}.
\]
One step in \(j\) triples the residue. One step in \(t\) squares it.
Define the binary sequences
\[
 p_j=W_j\bmod2,\qquad
 g_j=[P/3< y_j <2P/3]
\]
using positive representatives. The second is the parity of digit
\(j+1\) of \(1/P\) in base three for \(j\ge0\).

For a binary sequence \(f\) let \(\rho(f)\) be the rank over
\(\mathbb F_2\) of its infinite Hankel matrix \((f_{a+b})_{a,b\ge0}\).
The two possible rank profiles are as follows.

| Status of \(P\) | \(\rho(g)\) | \(\rho(p)\) | First positive \(j\) with \(W_j=1\) | \(2\to1\) along the squarings |
|---|---:|---:|---:|---|
| prime | \(K\) | \(N\) | \(N\) | just \(t=D-1\to D\) |
| composite | \(\le R-1\) | \(\le R-1\) | \(R<N/2\) | never |

Here \(R=\operatorname{ord}_P(3)\) in the composite row.
In particular, for **every** starting index \(a\ge0\),
\[
 \boxed{\quad P\text{ prime}
 \iff \det_{\mathbb F_2}(p_{a+r+s})_{0\le r,s<N}=1.\quad}       \tag{1}
\]
In the composite case even the first \(N/2\) rows are dependent.
The same rank gap applies to the affine Collatz branch
\(z\mapsto(3z+1)/4\) modulo \(P\), reading signed weight of
\(z-1\) starting at \(z=2\). No claim about which branches an
integer Collatz trajectory takes is needed.

**OPEN.** For \(n\ge33\) a single dependence in (1) for every
\(n\) would exclude all the remaining candidates. The full rank
in the prime row is a consequence of primality. Neither the linear
evolution alone nor the growth of weight two squarings earlier
has furnished the required dependence. The matrix in (1) is
enormous, so this is a structural criterion.

## 1. A weight formula for every nonzero residue

Fix \(1\le r<P\). Read the binary expansion of \(r/P\) from
the left, indexed from zero. Put
\[
 t_l=\{2^l r/P\},\quad b_l=\lfloor 2t_l\rfloor,\quad
 q_l=[1/3<t_l<2/3].
\]
The first \(k\) bits \(b\) are exactly the padded word for \(r-1\)
since \(2^k=P-1\). The next \(k\) bits are their complement
since \(2^k=-1\bmod P\). In particular \(q\) is \(k\)-periodic.
Boundary fractions with denominators 2, 3 or powers thereof
cannot occur, since \(P\) is coprime to 6.

For \(r'=3r\bmod P\), the new \(b'_l\) is
\(\lfloor6t_l\rfloor\bmod2\). Comparing the six intervals gives
\(b'_l\oplus b_l=q_{l+1}\). Thus
\[
 \boxed{w(r)=\operatorname{popcount}((r-1)\ {\rm XOR}\ (r'-1))
                  =\sum_{l=0}^{k-1}q_l.}                       \tag{2}
\]
To prove minimality, the ordinary integer \((r'-1)-(r-1)\)
represents \(2r\bmod P\), and the signed difference of the words
has no adjacent nonzero digits, even across the cyclic boundary.
Indeed doubling maps the open middle third outside itself.

For ordinary integers let \(m\) denote minimum signed weight.
Collecting pairs of like digits and cancelling opposites gives
\(m(2a)=m(a)\) and
\(m(2a+1)=1+\min(m(a),m(a+1))\). Adjacent arguments differ
in weight by at most one by appending a unit. Thus of two
adjacent arguments the even one is never worse, by these
recurrences. A nonadjacent signed word always makes this choice
at an odd step and hence minimizes weight, including for negative
integers by symmetry.

If such a cyclically nonadjacent \(k\)-digit integer \(X\)
had a shorter modular representation \(Y=X+cP\), clear any
negative positions of \(Y\) by reducing them modulo \(k\) with
signs first. Multiply both representations by
\(C_h=\sum_{u=0}^{h-1}(-2^k)^u\). The \(h\) signed copies
of \(X\) are still nonadjacent, whereas
\(C_h(Y-X)=c(1-(-2^k)^h)\) costs at most \(2m(c)\) digits.
For large \(h\) this contradicts the ordinary minimum.
Multiplication by 2 preserves modular weight, proving (2).

## 2. The exact update with carries

Let \(S\) advance the bit index by one and \(\Delta=I+S\)
over \(\mathbb F_2\). The word \(E=\Delta b\) has period \(k\)
and odd parity on a block, since \(b_k=1-b_0\). Every odd
word arises, with exactly the two lifts \(r,-r\), by choosing
\(b_0\). Doubling acts as \(S\). The rule for \(q\) is
\[
                 q_l=E_l(1-q_{l+1}).
\]
Indeed \(E_l\) records the middle half, and excluding its two
parts whose doubles land in the middle third leaves precisely
the middle third. There is a zero in \(E\) since \(k\) is even,
so backward substitution is unique. For any nonempty cyclically
nonadjacent set of \(s\) ones in \(q\), precisely \(2^{s-1}\)
odd words \(E\) give it. Only the \(s\) entries just before
those ones are free, and one parity is prescribed.

The carry \(c_l=\lfloor t_l+\{2t_l\}\rfloor=b_l\oplus q_l\)
comes from adding a number to its double. Tripling on the odd
words is a permutation \(T\) since 3 is invertible. We have
\[
 b'=b+Sq=\Delta b+Sc,\qquad
 E'=E+S\Delta q=\Delta E+S\Delta c.                            \tag{3}
\]
Here \(\Delta\) is [Rule 90](https://mathworld.wolfram.com/Rule90.html)
on one parity of the staggered lattice. At time \(j\) sample the
full left/right XOR rule at positions \(2l+j\), so the parents
of the next position are indexed by \(l,l+1\).
The [shift-polynomial analysis](fermat_rule90_inverse_ternary_clock_and_shifted_readout_20261213.md)
gives \(\Delta^{2^h}=I+S^{2^h}\). In particular \(\Delta^k E=0\),
but \(c_{l+k}=1-c_l\) gives \(\Delta^k c=\mathbf1\) and
\(\Delta^{k+1}c=0\). Unrolling from a starting residue gives
\[
 E_s=\Delta^s E_0+\sum_{j=0}^{s-1} S\Delta^{s-j}c^{(j)}.
\]
After \(k\) triplings exactly the last \(k\) carry words suffice.
Discarding them makes every initial word disappear.

There is a direct doubling recursion. For a starting word \(E\)
let \(Q_s(E)=\bigoplus_{j=0}^{s-1}q(T^jE)\). Then
\[
 Q_{2s}(E)=Q_s(E)+Q_s(T^sE),\qquad
 T^sE=E+S\Delta Q_s(E),\qquad b^{(s)}=b^{(0)}+SQ_s(E).
\]
Start at \(r=1\), so \(E_0\) has a single one at \(k-1\).
By the [exact signed target](fermat-double-sign.md), form
\(z=2^t(1+i)\bmod P\) with
\(t\equiv3k/4+(A-1)/2\bmod 2k,\ A=-(3^{k/2}-1)/(2k)\).
Primality is equivalent to the single **oriented** equation
\[
                 Q_{N/2}(E_0)=S^{-1}(b(1)+b(z)).
\]
Testing only \(E\) forgets sign. The second half in the
recursion starts at the moved word, so cancellation of two
identical halves cannot be assumed.

## 3. Full period, exact rank and the actual squaring times

Write \(H=\langle2\rangle,\ L=\langle1+i\rangle\).
They are cyclic of orders \(2k,4k\), since
\((1+i)^2=2^{1+k/2}\) generates \(H\).
Weight one means membership in \(H\). The
[two-term classification](fermat-spine-twins.md#exactly-which-two-terms-square-to-one)
gives
\[
        w(r)=2,\quad w(r^2)=1\quad\iff\quad r\in L\setminus H.
\]
In the \(q\) word this is exactly a pair of antipodal ones.
Indeed the two entries of a signed difference of the binary
words in (2) represent \(2r\). The proof of that classification
forces their gap modulo \(k\) to be \(k/2\), and conversely
such a gap gives a rotation of \(1+i\).

The first positive \(j\) with \(y_j\in H\) is the least period
of \(W\). Membership preserves weight at every translate, and
every period returns \(W_0=1\). At a prime, 3 is a nonsquare
since \(P\equiv5\bmod12\), hence has order \(2^k\).
Consequently the weight period is \(N\) and \(y_j\in L\setminus H\)
exactly at \(j\equiv N/2\bmod N\). Among \(j=2^t\) only
\(t=D-1\) works. At a composite, the
[Jacobi parity argument, equation (6)](fermat-early-pepin.md)
excludes \(-1\) from \(\langle3\rangle\). Every nontrivial
subgroup of \(L\) contains \(-1\), so
\[
      \langle3\rangle\cap L=\{1\},\qquad
      4kR\le\varphi(P)<P-1,\qquad R<N/2 .
\]
Thus every positive return to weight one occurs at a multiple
of \(R\), and no antipodal pair ever occurs. At a prime the
permutation in (3) is one cycle of length \(K\). At a composite
the starts in \(L\) alone supply \(2k\) distinct cycles of length
\(R\) after signs have been identified.

Now let \(U\) shift the time index \(j\) forward. The rank
\(\rho(f)\) is the dimension spanned by \(f,Uf,\ldots\).
At a prime \(g\) has period \(K\) since \(3^K=-1\).
By (2) and the bit identity before it, XOR over any \(K\)
consecutive times telescopes to 1 at every position as the
ending word is complementary. In particular the period of \(g\)
has odd weight. A binary word of power-of-two period \(m\)
with odd weight has \(m\) independent translates. Its polynomial
is invertible modulo \(X^m-1=(X+1)^m\) by evaluation at 1.
This proves \(\rho(g)=K\).

There is an exact transfer to the parity of the signed weights.
Since \(2=3^{uN}\bmod P\) with \(u\) odd, (2) gives
\[
 p=\sum_{l=0}^{k-1}U^{luN}g
   =\sum_{l=0}^{k-1}U^{lN}g
   =(1+U^N)^{k-1}g=(1+U)^{K-N}g .                            \tag{4}
\]
In particular one period of length \(N\) of \(p\) has odd
parity, and its translates form a basis. Every consecutive
\(N\)-square Hankel block is an invertible cyclic matrix up
to permutation of rows. In the composite case \(g,p\) both
have period \(R\). XOR through \(R\) times gives zero by
telescoping because \(3^R=1\). Thus the sum of their first
\(R\) translates vanishes and their ranks are at most \(R-1\).
This proves (1).

There is also an exact Rule 90 lifetime. On the **time axis**
the ordinary operation \(U+U^{-1}=U^{-1}(1+U)^2\) kills \(p\)
at step \(N/2\) for the first time at a prime. At a composite
it either never kills \(p\) or kills it strictly earlier.
Indeed the minimal annihilating polynomial divides \(X^R-1\).
Any odd factor in the order of a contributing nonidentity root
prevents vanishing, and if only the root 1 contributes then the
rank bounds its multiplicity. This time evolution differs from
the spatial carry update (3).

Finally \((3z+1)/4-1=(3/4)(z-1)\), so \(z_0=2\) gives
\(z_j-1=4^{-j}y_j\). The factor is a rotation and preserves
the entire sequence \(W\), including its values at \(2^t\).
The [Pythagorean tree](fermat-spine-twins.md) gives those same
samples as odd legs on the root orbit under the squaring map.
Its full branching statistics do not determine (1).

An even larger gap holds for the multiplicity of the factor
\(X+1\) in the minimal annihilator of \(p\). At a prime it
is \(N\). At a composite it is at most
\[
                       2^{k/4-1}-1.                            \tag{5}
\]
Indeed, writing \(s=v_2(R)\), the sum of translates above shows
that the annihilator divides \((X^R-1)/(X-1)\), with multiplicity
\(2^s-1\) at 1. By CRT the 2-part of \(R\) is at most the largest
2-part of \(l-1\) over prime divisors \(l\mid P\), since lifting
through powers of an odd prime adds only odd factors. The
[deep factor bound](heraclitus_fermat_deep_2adic_factors_classical_cutoff_20261215.md)
gives \(v_2(l-1)<k/4\). In particular (5) bounds the time to
vanishing when the time-axis rule dies, even if \(R\) has odd
factors.

For \(J=2^{k/4-1}\) put \(\rho_d=\rho(p+U^d p)\). Then
\[
 \rho_J-\rho_{2J}=\begin{cases}
 J & P\text{ prime},\\
 0 & P\text{ composite}.
 \end{cases}
\]
Indeed the span of the shifts is a cyclic module, isomorphic
to binary polynomials modulo the minimal annihilator by
\(f\mapsto f(U)p\). At a power-of-two lag \(d\), multiplying
by \(1+X^d=(1+X)^d\) removes the smaller of \(d\) and the
multiplicity at 1 from the dimension, by the polynomial gcd.
Use (5) and \(2J\le N\).

## 4. Moving backwards near the two sparse visits

Assume \(P\) prime. For all integers \(u\) we have
\[
 W_{N+u}=w(3^u),\qquad W_{N/2+u}=w((1+i)3^u).
\]
The right sides are defined at composites too. At \(u=0,-1,-2\)
the two columns are exactly

| \(u\) | \(w(3^u)\) | \(w((1+i)3^u)\) |
|---:|---:|---:|
| 0 | 1 | 2 |
| \(-1\) | \(k/2\) | \(k/4\) |
| \(-2\) | \((k-(-1)^n)/3\) | \((5k+4(-1)^n)/12\) |

These are tripling steps. In particular \(N/2-1\) differs from
the preceding squaring exponent \(N/4\). The distinction matters
because \(w(1/3)=k/2\) already permits a drop from the maximum
to one in a single tripling.

For \(-1\) use (2). The word for the residue \(1/3\) is
\((2^k-1)/3\), alternating, whereas the word for 1 is zero.
Put \(m=k/2,\ I=2^m\) as an ordinary integer. For \((1+i)/3\)
the representative is \((1+I+2P)/3\), so its word is
\(I(2I+1)/3\). The word for \(1+i\) is \(I\). Their XOR has
weight \(m/2\) because \((2I+1)/3\) is odd and subtraction
of one gives \(2(I-1)/3\).

For a general positive integer \(s\) set \(q=3^s\) in this
section. For \(a=1,1+I\), choose \(c\equiv-a/P\bmod q\)
in \([0,q)\), so \(r=(a+cP)/q\) is the positive representative
of \(a/3^s\bmod P\). A bit at position \(l\) in the sum (2)
counts the middle-third visit of
\[
       \left\{\frac{2^l c}{q}+\frac{2^l a}{qP}\right\}.
\]
For \(a=1\) the perturbation is positive and below \(1/q\)
throughout \(0\le l<k\). For \(a=1+I\) it is below \(1/q\)
in the first half \(0\le l<m\). In the second half write
\(l=m+d\) and use \(I(1+I)=P+I-1\). The expression becomes
\[
       \left\{\frac{2^d(Ic+1)}q+\frac{2^d(I-1)}{qP}\right\},
\]
again with positive perturbation below \(1/q\).
Thus count residues in \([q/3,2q/3)\), including just the
lower endpoint. This is exact even for very small \(s\).

For \(q=9\), \(I\) is 7 or 4 according as \(n\) is odd or
even. For \(a=1\) the starting numerator \(c\) is 7 or 1,
respectively. The count in a full three steps is one.
The initial incomplete block gives the first entry at \(-2\).
For \(a=1+I\) the numerator \(c\) is 2 or 5, so the first
half gives \((m+(-1)^n)/3\). In the second half \(Ic+1\)
is 6 or 3, contributing \(m/2\), as claimed.

Here is a uniform extension. For \(s\ge3\) each of the two
weights at \(u=-s\) differs from \(k/3\) by at most
\[
       2\min\{3^s,\ 3^{s/2}(2+\log(3^s))^2\}.                 \tag{6}
\]
In particular the error is \(o(k)\) simultaneously out to
\(s\le(2-\epsilon)\log_3 k\) for each fixed \(0<\epsilon<2\).

To see this, the starting numerator \(c\) is a unit, and
\(Ic+1\equiv(1-I)/P\bmod q\) has valuation one at 3 because
\(I\) is 4 or 7 modulo 9. Reduce that last fraction to denominator
\(q/3\). Thus each segment samples units by successive doublings
modulo \(Q=3^v,\ v\ge2\). No endpoint is a unit. The period
is \(H=2\cdot3^{v-1}\) and covers all units, since cubing raises
\(v_3(4^{3^h}-1)=h+1\) by one at each step by binomial expansion.
Exactly one of the three lifts of each unit modulo \(Q/3\) is
in the middle third. Complete periods have mean \(1/3\),
giving the first bound by discarding an incomplete period.

For the second bound take the discrete Fourier series of the
middle-third indicator on the cycle of units. Each nonconstant
mode is a multiplicative character. All modes factoring through
\(Q/3\) vanish except the constant by the lift count. For the
remaining characters \(\chi\) extend by zero off the units.
Their unnormalized additive Fourier transforms vanish at
frequencies divisible by 3, by grouping the three lifts with
nontrivial character on the kernel. At all unit frequencies
the magnitudes coincide by rescaling. Parseval then makes
each such magnitude \(\sqrt Q\).
The sum of the absolute normalized Fourier coefficients of
any interval on a cycle of size \(d\) is at most \(2+\log d\).
Indeed distance \(h>0\) from frequency zero gives bound
\(1/(2h)\) by the geometric sum and the sine bound, while
frequency zero contributes at most one.
Expanding the additive middle interval thus bounds each
unnormalized nonconstant character sum by
\(\sqrt Q(2+\log Q)\). Expanding the interval of times on
the \(H\)-cycle adds a factor at most \(2+\log H\).
There are at most two segments. This proves (6).

## 5. Transferring the bounds through actual squarings

Define \(\tau(b)=\min\{a\in\mathbb Z_{\ge0}:a(a+1)/2\ge b\}\).
For all residues, \(w(z^2)\le w(z)(w(z)+1)/2\) because the
factor 2 in each off-diagonal term costs no digit. Thus for
\(1\le h\le D,\ s\ge1\) and \(P\) prime,
\[
 W_{N/2^h-s}\ \ge\
   \tau^{\circ(h-1)}
         \left(w((1+i)3^{-2^{h-1}s})\right).                  \tag{7}
\]
This follows by squaring exactly \(h-1\) times. Replacing
\(N/2^h\) by any odd multiple leaves the lower bound unchanged.
For fixed \(h,s\) this is \(\gg_{h,s} k^{1/2^{h-1}}\)
by the table and (6). In particular
\[
 \boxed{ W_{N/4-1}\ge
          \tau\left(\frac{5k+4(-1)^n}{12}\right)
          \ \ge\ 84\,607\quad(n\ge33). }
\]
At the next tripling, \(W_{N/4}=w(x_{D-2})\) has the
[explicit bound 27](fermat-early-pepin.md#6-a-necessary-collapse-in-signed-binary-weight)
and the [asymptotic lower bound](fermat-support-compression.md)
\(\gg(n/\log(2n))^2\). Its next **squaring** gives weight two.
The estimate 84,607 holds at a different exponent and cannot
be moved forward using just submultiplicativity.

This is the unresolved point. A prime would impose all these
constraints simultaneously, including the exact signed word,
the large weights just to the left, and the rank in (1). Each
calculation allows them to coexist. A proof needs an independent
constraint on the actual sequence that contradicts one of them.

## 6. Reproduction

Run the [standard-library checker](../04-computation/experiments/fermat_rule90_tripling.py)
with Python 3.10 or later.

    python3 -B 04-computation/experiments/fermat_rule90_tripling.py
    python3 -OB 04-computation/experiments/fermat_rule90_tripling.py

**FINITE-EXACT.** At \(F_2,F_3,F_4\) the checker independently
finds shortest signed words by breadth-first search and compares
all nonzero residues against (2), (3), the antipodal condition,
and the number of inputs for each support. At \(F_3,F_4\) it
tests (4), computes ranks \(16,2048\) of \(p\) by elimination,
and iterates Rule 90 to extinction at \(8,1024\) steps.
It also checks the rank differences at the two lags.

For \(F_5\) it certifies the exact order \(R=11\,167\,360\),
visits the whole period, finds only the initial weight one and
no antipodal pair, and obtains multiplicities \(124,126\) at
\(X+1\) for \(p,g\) respectively. To isolate these multiplicities
it XORs entries in each class modulo 128 and computes cyclic
ranks on the folded words. Indeed the folding operator is
\(\sum_{j=0}^{R/128-1} U^{128j}\). Its polynomial is
\((X^R-1)/(X^{128}-1)\), coprime to \(X+1\) since \(R/128\)
is odd, and removes all factors other than \(X+1\).

For \(3\le n\le12\) it iterates the actual squarings through
\(D-1\) and compares the two inverse counts through \(s=14\)
with direct modular arithmetic. For \(3\le n\le200\) it
checks the first two inverse formulas by the ternary counting
method. For \(n=33\) it calculates **only the weights of the
predicted targets** through twelve inverse triplings.
No orbit visit there is assumed or established.
