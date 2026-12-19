# A weight gap at half the first tripling return

**PROVED.** Let \(n\ge3,\ k=2^n,\ P=2^k+1,\ H=\langle2\rangle\)
modulo \(P\), and let \(w\) count the fewest signed powers of two
representing a residue. Set
\[
 c=\min\{j>0:3^j\in H\},\qquad z=3^{c/2}\bmod P,\qquad
 N=(P-1)/(2k).
\]
The return time is even. There are two alternatives.

* If \(P\) is prime then \(c=N\) and \(w(z)=2\).
* If \(P\) is composite then \(c<N/2,\ z^2=1,\ z\ne\pm1\).
  For **every** \(n\ge33\) in this alternative,
  \(w(z)\ge28\). Asymptotically
  \[
                 w(z)\gg (n/\log(2n))^2.                       \tag{1}
  \]

Both lower bounds apply to **every** square root of unity other
than the two global signs. More generally, for any nonzero residues with
\(X^2=Y^2,\ X\ne\pm Y\), write \(p=w(X),q=w(Y)\). Then
\[
 p+q\ge29 \quad(n\ge33),\qquad
 \sqrt p+q\gg n/\log(2n).                                      \tag{2}
\]
The second inequality also holds with the variables exchanged.
The unbalanced form matters when one side is short. For example,
at a composite \(P\), for every tripling time \(j\ge0\) use
\(X=3^{j+c/2},\ Y=3^j\). If \(w(Y)=o(n/\log(2n))\), its opposite
on the actual orbit satisfies (1) in place of \(z\).

## Which time is being sampled?

By the [tripling theorem, §3](fermat-rule90-tripling.md#3-full-period-exact-rank-and-the-actual-squaring-times)
the parity of the signed weights has binary Hankel rank \(N\) at a
prime. At a prime the half-return belongs to \((1+2^{k/2})H\).
At a composite the return is the order of 3, less than \(N/2\),
and the rank is at most \(c-1\). This order is even because some
prime divisor has 3 as a nonsquare by the Jacobi sign. Its
half-power has order two, and cannot be \(-1\) by the
[Jacobi argument, §5](fermat-early-pepin.md#5-all-orbit-intersections-including-the-collatz-branch).

The dichotomy can be read from the [Rule 90 carries](fermat-rule90-tripling.md).
Count the ones in the XOR of the two padded words for \(r-1\)
and \((3r\bmod P)-1\) to get \(w(r)\). Multiplication at each
step by \(3/4\) in place of 3 rotates the XOR word for the weight
test, preserving \(c\) and both weights in each opposite pair.
This is the translated affine Collatz branch. On the
[Pythagorean tree](fermat-spine-twins.md#the-tree-isomorphism-and-the-squaring-operation),
write \(c/2=2^a b\) with \(b\) odd. Start with the consecutive-parameter
triple having odd leg \(3^b\), then square the leg \(a\) times by
the triple map. Only when \(b=1\) is this the designated root orbit.
In particular the composite half-return need not be at the
prescribed prime squaring time.

**OPEN.** Proving that this half-return cannot have weight two
for all \(n\ge33\) would imply the required rank deficiency.
The lower bounds below assume the two square roots are not
global signs of each other. They do not prove that premise at
unknown indices. The [Pascal moment calculation](fermat-carry-moment-ranks.md)
shows why a total parity sum over all starting words cannot decide
which case occurs on the actual orbit.

## 1. Carries and the first three independent comparisons

We use the [carry and lifting argument](fermat-sparse-torsion.md#recording-the-carries)
with the following details. Write the exponents of the \(s=p+q\)
signed digits in a vector \(a\), using positions in \([0,k)\)
and absorbing signs. Expand
\(X^2-Y^2\) into \(T=p^2+q^2\) signed terms, retaining both
orders of each mixed pair. Each term has exponent
\(v\cdot a+h\), initially \(h=0\), with \(v=e_i+e_j\).
Compare terms at equal exponent modulo \(k\), cancel opposites
after adjusting for \(2^k=-1\), and otherwise retain a label of
smaller height and raise that height by one. The process ends
empty, as distinct surviving positions could not represent zero.
The recorded equalities have the form
\[
                  Aa=Kk+\delta,\qquad A_l=v-v',\
                  \delta_l=h'-h .
\]
Each height \(h\) uses at least \(2^h\) original terms. The drop
in the sum of these powers pays \(2^{|\delta_l|}-1\) at each
step and at least two extra at cancellation. Hence
\[
             \sum_l (2^{|\delta_l|}-1)\le T-2 .                \tag{3}
\]

Here is a refinement. Take the **first independent rows** of
\(A\) in comparison order. Before the next such row, if the
previous rank was \(j\), the original labels behind any one
active term lie in one affine translate of the \(j\)-dimensional
row space. Indeed a merge joins two histories by their label
difference. Some projection to \(j\) digit coordinates is
injective on that translate. Its images are nonnegative integer
vectors with coordinate sum at most 2. Each original label has
multiplicity at most two. Thus one history uses at most
\(2\binom{j+2}2\) leaves. At \(j=0,1,2\) the next independent
row therefore has
\[
                      |\delta_l|\le1,2,3
\]
respectively.

Suppose now \(n\ge33,\ s\le28\). The rational rank \(r\) of
\(A\) is at most \(s-1\). If adjoining \(K\) raised the rank,
use the greedy basis above and one more row giving a nonzero
augmented minor with \(r\) columns of \(A\) and column \(K\).
In this minor we may replace \(K\) by \(-\delta/k\), since the
selected columns span the column space of \(A\). Every
\(r\)-minor of \(A\) has absolute value at most \(2^r\) by
multilinearity on incidence rows, as in the
[minor argument](fermat-sparse-torsion.md#moving-the-exponent-without-breaking-the-equalities).
For \(r=s-1\) each is even by summing the columns of the side
retained in full. The nonzero integer augmented minor would
therefore require
\[
                     k\le 2^{s-2}\sum_{\rm selected}|\delta_l| .
\]
In fact the sum is at most 127. Pad to 28 positions by zeros.
Three have caps \(1,2,3\), using zeros if fewer independent
rows exist. For an integer \(d\ge0\),
\(16d-(2^d-1)\le49\), with equality at 4 and 5.
At the three capped positions the bounds are \(15,29,41\).
Using \(T\le 27^2+1\), (3) gives the upper bound
\[
       \left\lfloor(728+25\cdot49+15+29+41)/16\right\rfloor=127.
\]
This contradicts \(k\ge2^{33}\), since \(127\cdot2^{26}<2^{33}\).

Thus \(AU=dK\) for some integer \(U\) and positive \(d\le2^{27}<k\)
by Cramer's rule, using \(d=1\) at rank zero. The
[characteristic-zero lift](fermat-sparse-torsion.md#lifting-to-characteristic-zero)
with \(M=k,\ \eta=-1\) applies. Explicitly, write
\(d=2^v d_0\) with \(d_0\) odd and \(k=d\lambda+c_0\).
Use a primitive \(2^{v+1}\)-st root \(\theta\) and
\(\alpha=\theta\,2^{-c_0/d}\). Then
\(\alpha^d=-2^{-c_0}\), with degree \(d\) by the cited argument
since \(2^v\mid k\). Replace digit \(2^{a_j}\) by
\(2^{a_j-\lambda U_j}\alpha^{U_j}\). The same comparisons give
\(\widetilde X^2=\widetilde Y^2\) in a field, hence
\(\widetilde X=\pm\widetilde Y\). Specializing
\(\alpha\mapsto2^\lambda\bmod P\) preserves these identities
by the monic minimal polynomial, a contradiction.

## 2. How much can disappear in a product?

For two nonzero residues \(U,V\) with \(UV=0\), let \(a,b\)
now denote their weights and \(l=a+b\). We claim
\[
 k\le \binom{l-2}{a-1} B(l,ab),\qquad
 B(l,T)=\max\left\{\sum_{i=1}^l h_i:
 h_i\in\mathbb Z_{\ge0},\ \sum_i(2^{h_i}-1)\le T-2\right\}.       \tag{4}
\]
A monomial is a unit, so \(a,b\ge2\). Run the same comparisons
on \(UV\). A record is now a sum of two incidence rows, one
on each set of digits. Its coefficients on either side sum to
zero. An \(r\)-minor with \(j\) columns from the first side has
absolute value at most \(\binom rj\) by Laplace expansion into
the two incidence minors. If nonzero, \(j\le a-1,\ r-j\le b-1\),
so this is at most \(\binom{l-2}{a-1}\).
If (4) fails, (3) forces consistency of the augmented system
as above, with denominator strictly below \(k\). The lift gives
\(\widetilde U\widetilde V=0\) in a field. Specialization would
force one original residue to vanish, proving (4).

In particular \(l\gg n\), since
\(B(l,ab)\le l\log_2(1+ab/l)\). At \(n\ge33\) we have \(l\ge32\).
For \(l\le31\) pad by zeros, use \(ab\le240\) and the central
binomial coefficient. The right side is at most
\(\binom{29}{14} B(31,240)=7\,368\,082\,200<2^{33}\),
where balancing the heights gives \(B(31,240)=95\).


## 3. Compression when the ambient ring has zero divisors

We extend [support compression, §§2–4](fermat-support-compression.md)
to this setting. The common sampling method comes from
[Hou and Yang, §§3–4](https://arxiv.org/pdf/2610.09349).
The issue is that two nonzero partial sums may multiply to
zero. By (4) there is an absolute \(\gamma>0\) such that any
such pair costs at least \(\gamma n\) digits.

Use shortest representations, so every nonempty subsum on
either side is nonzero. In §1 keep all \(q\) variables of \(Y\)
permanent from the start. Compress only the \(p\) variables
of \(X\). Let \(H_0=\lceil\log_2 T\rceil\), and suppose
\(k>H_0\), as otherwise the claimed asymptotic bound follows
at once. The fixed parts of the comparison equations have
\(|K_l|\le3,\ |\delta_l|\le H_0\) by the position and height
bounds. At the beginning of **every** round make permanent any
active block of size at least \(\gamma n/2\). This costs at
most \(2p/(\gamma n)\) promotions over the entire argument,
since the digit sets so removed are disjoint.

For two remaining distinct active blocks \(I,J\), the sum of
the original terms of type \(I\times J\) in either order is
twice the product of the corresponding nonempty subsums.
It is nonzero by (4). Therefore some actual comparison has
exactly one label of this type, since otherwise those terms
could have merged and cancelled only among themselves. This
is precisely the rectangle condition of the
[sampling and substitution proof](fermat-support-compression.md#3-fewer-variables-with-controlled-coefficients).
No condition involving a block of \(Y\) is needed.

For clarity, that proof uses one record for each active pair.
After promotion of at most \(64\sqrt m\) further variables out
of \(m\ge64\), at least half the variables are promoted or
incident to equations with active part \(X_i-X_j\) or \(X_i\)
up to sign. A star cover substitutes using only one such
equation per eliminated variable. The active count falls to
at most \(3m/4\), and the offset norm grows by at most 32
per round. Our extra promotions can be made at the same stage
as the sampling promotions for the norm estimate, since the
rectangle condition was checked on the list remaining after
the extra promotions. A digit incurs at most one promotion
in a round. Thus the same geometric series and norm bounds
apply, giving a substitution
\[
              a=S y+v_0 k+c_1,\qquad
 \dim y\le q+512\sqrt p+2p/(\gamma n)
\]
of row norm at most \(2(p+q)^{13}\), dividing the constant
coefficient by \(H_0\) in this norm. The initial permanent
variables of \(Y\) have norm one.

Finally substitute in all comparisons and use
[the last determinant](fermat-support-compression.md#4-the-last-determinant-and-the-obstruction).
Writing \(s=p+q\), if
\[
 k>H_0(16s^{13})^{1+q+512\sqrt p+2p/(\gamma n)}
\]
then the augmented minors vanish and a basis minor has size
less than \(k\). Undoing the substitution gives \(AU=dK\)
as in §1, and the same lift forces a global sign. Consequently
\(n\ll(1+q+\sqrt p+p/n)\log(2s)\).
If \(p\ge n^2\) or \(q\ge n\) the conclusion is immediate.
Otherwise \(p/n\le\sqrt p\) and \(\log(2s)\ll\log(2n)\).
This proves (2) and then (1) by taking \(Y=1\).

## 4. Finite controls

**FINITE-EXACT.** Run the [checker](../04-computation/experiments/fermat_carry_half_return.py).

    python3 -B 04-computation/experiments/fermat_carry_half_return.py
    python3 -OB 04-computation/experiments/fermat_carry_half_return.py

The checker certifies the first quotient return by testing each
prime divisor of the candidate time. It checks the two readings
of the signed weight and the Collatz rotation at 512 consecutive
times and their opposites for each row. An independent shortest
path calculation covers every residue for the first two moduli.

| \(n\) | \(c\) | \(z\) | \(w(z)\) |
|---|---:|---:|---:|
| 3 | 16 | 136 | 2 |
| 4 | 2,048 | 8,224 | 2 |
| 5 | 11,167,360 | 2,928,082,230 | 12 |
| 6 | 10,293,904,460,540,160 | 5,892,419,298,392,945,179 | 21 |

The smaller composite examples also show why the numerical
threshold needs an index restriction. A knapsack computation
checks the offset maxima. Dropping the three caps gives 131,
too large at the boundary, while keeping them gives 127.
