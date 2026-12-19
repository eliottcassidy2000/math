# A four-way rank test for cancellation at the Rule 30 center

**PROVED for the single seed.** Take four binary matrices from
observations strictly outside the center. In each matrix compare a
series and the same series with the time indices doubled. For any
growing widths \(d\) and sufficiently long samples, the maximum
rank is at least \(d\). **The excess above \(d\) tends to infinity
if and only if the center is not eventually periodic.** The width
sequence can be arbitrarily sparse. There is no need to keep the
width fixed while first taking an infinite sample limit.
Moreover, either the maximum excess stabilizes or it repeatedly
equals \(d\) in simultaneous runs of five dyadic and eight
Fibonacci widths.

**OPEN.** We have no proof that the excess grows without bound.
The four exterior series themselves can have large shift ranks even
when their doubled columns add only bounded rank. This separates the
compulsory part of the rank from the part that transfers to the center.
The result concerns binary linear complexity, a different quantity
from the [real signed effective rank](rule30-rank-fibonacci.md).

## 1. Where the zero west enters

Use black equal to one, \(x_0(j)=[j=0]\) and
\(x_{t+1}(j)=x_t(j-1)\oplus(x_t(j)\lor x_t(j+1))\).
Let \(C,Y_r,M,B,W_r\) denote ordinary power series over
\(\mathbb F_2\), with respective coefficients at \(t\)
\[
 c_t=x_t(0),\quad x_t(-r),\quad x_t(1)x_{t+1}(1),\quad
 c_tc_{t+1},\quad x_t(-r)x_t(1-r).
\]
Use \(Y_0=C\). Series multiplication below is convolution.
For \(i\in I=\{0,1,3,5\}\) define
\[
 \alpha_0=0,\qquad \alpha_i=z^{i-1}\ (i>0),\qquad
 \gamma_i=1+z\alpha_i,\qquad
 D_i^2+\gamma_i D_i=z^2,\quad D_i(0)=0,\qquad L_i=D_i/z .
\]
The four choices are Rule 90, Rule 150, and two delayed self terms
using the odd Fibonacci numbers 3 and 5. The linear transport changes
while the physical orbit stays fixed. The associated exterior
observation is
\[
 G_i=1+zM+z(1+\alpha_i)L_iY_1
       +z\sum_{r\ge2}L_i^r\big(W_r+(1+\alpha_i)Y_r\big).
                                                               \tag{1}
\]
All the inputs are at sites different from zero. The coefficient
of order \(t\) needs finitely many of them since \(L_i\) starts at
degree one. For \(i=1\) this is the strictly exterior series of the
[western Pascal calculation](rule30-west-pascal.md).

**Boundary identity.** All four read the same two series,
\[
                \boxed{G_i=A+D_i B,\qquad A=(1+z)C.}             \tag{2}
\]
Indeed at \(r\ge1\), write \(a_r=x_0(-r)\). Then
\[
 (L_i+L_i^{-1})Y_r
   =Y_{r-1}+Y_{r+1}+W_r+(1+\alpha_i)Y_r+a_r/z.
\]
This is the rule at site \(-r\) since \(L_i+L_i^{-1}=\gamma_i/z\).
Multiply by \(L_i^r\) and sum over \(r\ge1\). The interior terms
cancel and leave \(Y_1+L_i C\). Substitute
\(zY_1=1+(1+z)C+zM\), and remove \(W_1=C+B\).
For a general west with center initially black the result is
\[
                  G_i=A+D_iB+\sum_{r\ge1} a_r L_i^r.            \tag{3}
\]
The first erroneous western bit appears at exactly its own depth
in every series. Equation (2) uses the vanishing of **all** of
them. In the [controlled counterexample](rule30-rank-barrier.md)
the missing summand begins at depth 504. Prematurely dropping it
would make the conclusion about the true seed unjustified.

The computation is recursive. With \(s_i=D_i/\gamma_i\),
\[
 s_i=s_i^2+(z/\gamma_i)^2
       =\sum_{j\ge1}(z/\gamma_i)^{2^j}.
\]
In particular \(D_0=z^2+z^4+z^8+\cdots\), and each delayed choice
uses the same doublings after substitution. For \(i>0\), the
\(2^j\) term of \(D_i X\) is
\((1+z^i)z^{2^j}X/(1+z^{i2^j})\). Its geometric factor can be
applied by shifts of lengths \(i2^j,i2^{j+1},\ldots\), stopping
at the sample boundary.

## 2. The observable and the quantitative transfer

Let \(a,b\ge2\) be coprime, for example consecutive Fibonacci
numbers. Write \(\ell=a+b-1,\ N=\ell+d-1\). At each width \(d\)
define a binary matrix \(M(X)\) using the first \(N\) coefficients
of a series \(X\). Its rows are
\[
             (X_{t+j}+X_{t+j+h})_{0\le j<d},
       \qquad h\in\{a,b\},\qquad 0\le t<\ell-h.
\]
For each \(i\) put
\[
 r_i=\operatorname{rank}_{2}[\,M(G_i)\quad M(G_i^2)\,],
 \qquad e=\max_{i\in I} r_i-d .
\]
The second series is \(G_i(z^2)\), with a zero inserted after each
coefficient. Keeping the two time origins aligned matters.
In the [signed Collatz comparison](collatz-two-table-overlap-reflected-parity-transport.md),
after \(j\) shared shortcut steps with \(r\) odd steps the sum of
the two positions is \(3^r(x+y)/2^j\). This spends exactly \(j\)
bits of the initial divisibility by two. Here the analogous
quantity is the order of the first discrepancy in \(z\).
Squaring doubles that order and division by a filter spends its
order. This gives the near doubling \(v_{\rm next}\ge 2v-2d\) in
§3. Each sampled lag needs both endpoints. There is no hypothesis
on integer Collatz orbits.

For a prefix of length \(m\), let \(k(m)\) be its binary linear
complexity for the center. This is the least \(k\) for which
\[
 C=P/Q\bmod z^m,\qquad Q(0)=1,\quad \deg P<k,\quad\deg Q\le k.
\]
Equivalently a monic order-\(k\) forward recurrence generates the
prefix from its first \(k\) bits. No invertibility in reverse time
is required.

Also define \(J(m)\) using the **same** denominator for the center
through length \(m\) and its adjacent products \(B\) through
length \(m-1\), with both numerator degrees below the order.
Both streams are read from the same \(m\) center bits.
We have
\[
                  k(m)\le J(m)\le k(m)(k(m)+1)/2 .
\]
Indeed evolve the quadratic monomials of the order-\(k(m)\)
linear state, including squares. They evolve linearly, and over
the binary field the squares give the original bits. Both the
center and the product of two successive outputs are linear
observations of this lifted state. The characteristic polynomial
gives a common recurrence.

**Theorem.** For \(d\ge1,\ N\ge98d+322\), put
\(m=N-d-3\). Then
\[
       \boxed{\min\{d,J(m)-1\}\le e
              \le\min\{d,2J(N)+5\}.}                            \tag{4}
\]
In particular the lower bound works with \(k(m)-1\), and the
upper bound works with \(k(N)^2+k(N)+5\).
In fact at each scale there is the following alternative.

* At least one doubled table has all \(2d\) pivots.
* Every table has rank at least \(d\). For **each** of them,
  \(k(m)\le r_i-d+7\). The Rule 90 choice gives the sharper
  \(J(m)\le r_0-d+1\).

In either case at least **two** observers have both halves
individually of rank \(d\). In fact either two doubled tables are
full or all eight individual halves are full, as shown in §6.

The sufficient length bound comes from an elimination bound.
The lag tree itself needs only coprimality. The proof also works
with any common connected graph on the same starts using its edge
differences, including the [three-lag triangular tree](../05-knowledge/results/nim39_fraction_dynamics_20261210/RULE30-NIM-FIBONACCI-LAGS.md)
when its hypotheses hold.

For any \(d_j\to\infty\) and any allowed lag choices at these
widths, (4) gives
\[
      C\text{ is not eventually periodic}
           \quad\Longleftrightarrow\quad e_j\to\infty .
\]
Bounded linear complexity on arbitrarily long prefixes gives a
fixed recurrence by finiteness. A recurrence over the binary field
has eventually periodic state, and conversely an eventually
periodic sequence has a finite recurrence. Thus \(k(m)\) increases
without bound precisely in the nonperiodic case. One may take
\(d_j=2^{2^j}\) and just the first Fibonacci pair meeting the
length bound. No rank test at the intermediate widths is needed.

### Full rank in simultaneous runs of scales

There is a stronger test when we do keep nearby scales. At any
jump \(k(n)>k(n-1)\), compare the two rational approximants for
these prefix lengths. Their difference starts at exactly degree
\(n-1\). It cannot start later since the smaller order fails at
length \(n\). Its numerator over the product denominator has
degree at most \(k(n)+k(n-1)-1\). Thus
\[
             2k(n)> k(n)+k(n-1)\ge n .
\]
Consequently the entire interval
\[
                  n/97\ \le d<n/2                              \tag{J}
\]
has \(e=d\) for **every** eligible sample at each width.
Indeed \(m\ge97d+319\ge n\) and \(k(m)-1\ge d\).
This uses only one jump, regardless of the wait to the next jump.
The same interval works at a jump of \(J\). At least one of the
two older approximations fails by degree \(n-1\) and they both
agree with the newer pair up to degree \(n-3\) inclusive. Comparing
that component gives \(J(n)+J(n-1)\ge n-1\), hence \(2J(n)\ge n\)
and again \(J(n)-1\ge d\) for integral \(d<n/2\).

For a sufficiently late jump, take \(2^j<n/97\le 2^{j+1}\)
and \(F_t<n/97\le F_{t+1}\), with \(F_1=F_2=1\). The next
five dyadic widths through \(2^{j+5}\) and next eight Fibonacci
widths through \(F_{t+8}\) all lie in (J). In fact
\[
      2^{j+5}<32n/97,\qquad
      F_{t+8}=34F_t+21F_{t-1}\le48F_t<48n/97<n/2
\]
using \(F_{t-1}/F_t\le2/3\) for \(t\ge3\).
The maximizing observer can change with width.

**PROVED dichotomy.** Eventual periodicity gives constant excess
eventually by §6. Otherwise there are infinitely many jumps,
hence arbitrarily late simultaneous full runs on the two scales.
In particular to prove nonperiodicity it would suffice to find
just one full table at each of infinitely many dyadic widths.
Conversely, one deficient maximum in *every* sufficiently late
block of five consecutive dyadic widths would prove periodicity.
Here a deficient maximum means that all four tables are deficient
at that width, with the same eligible sample.

## 3. A missing pivot produces a quadratic approximation

Write \(K=\mathbb F_2(z)\). The edges \(t,t+h\) connect all
\(\ell\) starts by the [two-lag path argument](rule30-rank-fibonacci.md).
Specifically, addition of \(a\) modulo \(a+b\) is one cycle,
and removing its last vertex gives just these edges. Hence a
relation between the \(2d\) columns says a filtered combination
is constant over all starts. Reverse the two length-\(d\) filters
as polynomials \(q,r\) of degree below \(d\), then take a first
difference. This gives
\[
        P+QG_i+RG_i^2=0\bmod z^N,\qquad
        Q=(1+z)q,\quad R=(1+z)r,\qquad\deg P<d.                 \tag{5}
\]
Indeed coefficients \(d-1,\ldots,N-1\) before differencing are
the common constant. The map from kernel vectors to triples
\((P,Q,R)\) is linear and injective. All three degrees are at
most \(d\).

Suppose all four tables are deficient. Choose one nonzero relation
for each. Write \(s=\lfloor N/2\rfloor-d\). Each \(G_i\) agrees
modulo \(z^s\) with an exact root \(u_i\) of its relation, of
degree at most two over \(K\).

* If \(R=0\), use \(P/Q\). If \(Q=0\), split the even and odd
  coefficients of \(P+R G_i(z^2)\). Either nonzero section of
  \(R\) gives a rational approximation of precision at least
  \(s\) after division. Substituting it back gives an exact
  root, since the cleared numerator has degree at most \(3d\)
  and order at least \(s>3d\).
* If \(QR\ne0\), a residual \(E=P+QX+RX^2\) is changed to
  \(R(E/Q)^2\) by replacing \(X\) by \(X+E/Q\). The order of the
  residual increases from \(v\) to at least \(2v-2d\). Starting
  at \(G_i\) this converges coefficientwise to the desired root.

Only the parity split for \(Q=0\) may lose half the precision.
All the other lifts agree modulo \(z^{N-d}\).

These roots are rational or separable quadratic. Their conjugate
differences lie in \(K\), since the other root of the second case
differs by \(Q/R\). Put \(b_i=R\) if \(R\ne0\), else \(b_i=Q\),
and \(v_i=b_i u_i\). Then \(v_i\) is integral over \(\mathbb F_2[z]\),
with degree at infinity at most \(d\) in every embedding. Indeed
either \(v_i=P\) or \(v_i^2+Qv_i+RP=0\). A pole of order greater
than \(d\) at infinity would make the square the unique leading
term, with the order normalized by giving \(z\) degree one.

## 4. Four quadratic extensions and the common intercept

For distinct \(i,j,k\), the expression
\[
 (D_j+D_k)u_i+(D_k+D_i)u_j+(D_i+D_j)u_k                         \tag{6}
\]
vanishes to order at least \(s\) by (2). In fact it vanishes
identically. Here are details of the degree bound, including the
case where some of the six quadratic extensions coincide.

Let \(Z\) be (6). Form the product of \(T+Z\) over all independent
root choices in the three equations for \(D\) and the three for
\(u\). A linear equation uses its only root. For a parity split
use the linear equation from the section, of coefficient degrees
at most \(\lfloor d/2\rfloor\). For the other lifts keep the
original equation, even when a quadratic splits over \(K\).
With \(t\) linear equations for \(u\), the product has
\(m'=64/2^t\) factors.

Its coefficients are symmetric in the two roots of each quadratic.
Each individual root occurs with degree at most \(m'/2\), since
each factor involves it at most linearly and only half the factors
choose that root. Consequently the sum and product of the two
roots suffice with **total** degree at most \(m'/2\). To see the
degree bound, factor out the smaller power in a symmetric monomial
pair. The remaining power sum of degree \(j\) is a polynomial of
degree at most \(j\) in the sum and product, by the two-term
recursion for power sums. Equal exponents just give a power of the
product. Apply this observation independently to each root pair.
A single rational root costs degree at most \(m'\).

By the quadratic coefficient formulas one can therefore clear
denominators using each quadratic leading coefficient to power
\(m'/2\) and each linear one to power \(m'\). The polynomial
coefficients in \(T\) then have degrees in \(z\) bounded by
\[
               m'\left(5+\frac{(3+t)d}{2}\right).
\]
Indeed the three \(D\) equations have coefficient degrees summing
to at most \(5+3+2=10\). Without a parity split this bound is at
most \(96d+320<N-d\). With at least one parity split, subtract
\(m'd/2\) from the displayed bound. Now \(t\ge1\), so the bound
is at most \(48d+160<s\).

If \(Z\ne0\), divide the cleared polynomial by its largest power
of \(T\). It still has \(Z\) as a root. Its nonzero constant
coefficient must have order at least the order of \(Z\), larger
than its possible degree in either case. This avoids assuming
that all formal root choices are actual field automorphisms.
Thus
\[
                       u_i=A_*+D_iB_*                           \tag{7}
\]
for a common intercept and slope in the compositum of all the
fields. Since \(D_0+D_1\) has order 3, division with that pair
gives \(A_*=A,\ B_*=B\bmod z^{s-3}\). In particular \(B_*\ne0\)
since \(B(0)=1\).

**Independent flips.** The four \(D_i\) may be conjugated
independently by sending \(D_i\) to \(D_i+\gamma_i\).
To verify this, the equations for \(s_i=D_i/\gamma_i\) have
right sides \((z/\gamma_i)^2\), equivalent to \(z/\gamma_i\)
modulo \(x^2+x\). No nonempty binary sum of the latter is of
that form in \(K\). A term with index 5 or 3 has a unique simple
pole at a primitive fifth or third root of unity respectively,
index 1 alone with index 0 allowed has a simple pole at 1, and
index 0 alone has a simple pole at infinity. A rational \(x^2+x\)
can only have poles of even order. If the subgroup of possible
binary flips were proper, a nonzero linear functional annihilating
it would give a nonempty sum of the \(s_i\) fixed by every
automorphism, contradicting this pole test. This reasoning works
in the full compositum including all \(u_i\).

**Rationality of both coefficients.** For an automorphism \(\sigma\)
write \(\delta X=\sigma X+X\). It suffices to consider automorphisms
flipping at most one \(D_i\), since these generate the group by
the preceding surjectivity, including the kernel. There are three
fixed indices \(j,k,l\). Every \(\delta u_i\) lies in \(K\).
Consequently
\[
            (D_j+D_k)\delta B_*,\qquad (D_j+D_l)\delta B_*
                      \quad\text{both belong to }K .
\]
The ratio of the two coefficients is outside \(K\), by flipping
\(D_k\) alone. Hence \(\delta B_*=0\), proving \(B_*\in K\).

Now \(b=\delta A_*\) is in \(K\) by (7). If \(b\ne0\), then each
of \(u_j,u_k,u_l\) has conjugate differences precisely in
\(\{0,b\}\). Take an automorphism flipping \(D_j\) alone among
the four \(D\)'s. By comparing \(u_j\) with \(u_k\), we get
\(\gamma_j B_*\in\{0,b\}\), hence \(\gamma_j B_*=b\).
Flipping \(D_k\) gives \(\gamma_k B_*=b\), impossible. Thus
\(A_*\in K\) also. All four \(u_i\) are now irrational quadratics
by (7). Consequently there were no parity splits. Repeating
the division by \(D_0+D_1\) gives agreement of \(A_*,B_*\)
modulo \(z^{N-d-3}\).

### Why retain a fourth transport?

Here is a hostile example for the collinearity argument alone.
Use any three of the \(\gamma\)'s, relabelled \(g_1,g_2,g_3\),
with corresponding roots \(D_1,D_2,D_3\). Put \(E_i=D_i+g_i\),
\(X_i=D_i/g_i,\ S=\sum X_i,\ t=z^2/(g_1g_2g_3)\). Set
\[
 \begin{aligned}
 A_*&=1+t(g_2g_3S+\sum_{i<j}D_iD_j),\\
 B_*&=t(g_2+g_3+\sum D_i+E_1E_2E_3/z^2).
 \end{aligned}
\]
Both series have constant term one. The slope is irrational by
the nonzero \(D_1D_2D_3\) coefficient in the independent quadratic
extensions. But \(D_iE_i=z^2\). Expanding
\((A_*+D_iB_*+1)/t\) modulo rational terms gives, in order,
\[
 (g_1+g_2)(g_1+g_3)X_1,\qquad
 g_3(g_2+g_1)(X_1+X_3),\qquad
 g_2(g_3+g_1)(X_1+X_2).
\]
Each has degree two since \(X_i^2+X_i\) is rational.
This example shows where the fourth field is used. It does not
impose the physical adjacent-product constraint on \(B_*\).

## 5. Dimension gives the rank bounds

Every kernel triple (5) vanishes exactly at the same \(u_i\).
After multiplication by \(b_i^2\) its value is integral and its
norm has degree at most \(6d\) and order at least \(s\), as above.
All such triples are polynomial multiples of one primitive
quadratic triple \((P,Q,R)\), by irreducibility and clearing the
common polynomial gcd. Let \(h\) be its maximum degree. The space
of multiples within degree \(d\) has dimension \(d-h+1\), so
\[
                       2d-r_i\le d-h+1 .
\]
In fact \(2d-r_i\le d\), since the projection to the \(d\)
coefficients of \(r\) in (5) is injective by irrationality.
This proves the baseline bound.

Substitute (7) into the primitive equation. Comparing the
\(D_i\) coefficient and constant coefficient gives
\[
       B_*=\frac{Q}{R\gamma_i},\qquad
       P+QA_*+R(A_*^2+z^2B_*^2)=0 .
\]
The rational function \(Z=R\gamma_i A_*\) solves
\[
                 Z^2+Q\gamma_i Z+PR\gamma_i^2+z^2 Q^2=0 .
\]
It is a polynomial by integrality, of degree at most \(h+5\)
by comparing highest degrees. Thus \(C\) agrees through length
\(m\) with \(Z/((1+z)R\gamma_i)\), of complexity at most
\(h+6\) after cancelling any powers of \(z\). This proves
\(k(m)\le r_i-d+7\).

**Sharpening for Rule 90.** With \(\gamma_0=1\) one has
\(\deg Z\le h\). Otherwise \(\deg Z=h+1,\ \deg Q=h\) by the
highest coefficient. Then \(QZ\) is the only term contributing
in odd degree \(2h+1\), impossible. With \(\deg Z\le h\) the
same equation also forces \(\deg Q<h\) from the term \(z^2Q^2\).
The common rational approximation to the two streams is therefore
\[
          (C,B)\equiv\frac{(Z,(1+z)Q)}{(1+z)R}\pmod{z^m}
\]
with both numerator degrees at most \(h\). As usual cancel any
common power of \(z\). If \(1+z\) divides both \(Q,R\), it also
divides \(Z\) by the equation. Cancelling one such factor gives
\(J(m)\le h\). Otherwise every multiplier in (5) must be divisible
by \(1+z\), improving the dimension bound to \(2d-r_0\le d-h\),
and \(J(m)\le h+1\). Either way \(J(m)\le r_0-d+1\).

For the converse put \(j=J(N)\) and take the common approximation
\(C'=U/S,\ B'=V/S\), with \(\deg U,\deg V<j,\ \deg S\le j\).
Write \(A'=(1+z)C'\). Then \(X=A'+D_i B'\) agrees with \(G_i\)
through length \(N\), since \(D_i\) starts at order two. The identity
\[
        X^2+\gamma_i B'X+(A')^2+\gamma_i A'B'+z^2(B')^2=0
\]
has polynomial coefficients of degree below \(u=2j+5\) after
multiplication by \(S^2\). For instance the mixed constant term
\(\gamma_i(1+z)UV\) has degree at most \(5+1+2(j-1)\).
When \(u<d\), the shifts by \(0,\ldots,d-u-1\) have all three
degrees at most \(d-2\). These give independent relations
on the columns. Indeed before taking lag differences the filtered
coefficients vanish at all degrees \(d-1,\ldots,N-1\).
The shifted leading coefficients on \(X^2\) are independent.
This gives \(r_i\le d+u\), also true when \(u\ge d\), proving (4).

## 6. Which rank actually transfers?

Write \(V_i=\operatorname{col}M(G_i)\) and
\(W'_i=\operatorname{col}M(G_i^2)\). Under the same length hypothesis,
\[
            \boxed{ e=d-\min_{i\in I}\dim(V_i\cap W'_i).}         \tag{8}
\]
If any doubled table is full the identity is immediate. If all
are deficient, each single half of every table has rank \(d\).
Indeed a missing pivot in the first half would give a rational
relation on \(u_i\), and in the second half on \(u_i^2\). Both
are impossible since \(u_i\) is separable quadratic. Now use the
dimension formula for a sum of two subspaces.

**A stronger baseline.** Suppose three doubled tables are
deficient. Apply the lifting and elimination of §§3–4 to just
these three indices \(i,j,k\). For any choice of the relations,
\[
        \frac{u_i+u_j}{u_i+u_k}=\frac{D_i+D_j}{D_i+D_k}.
\]
The denominators are nonzero because (2) has \(B(0)=1\) and the
first differences between the \(D\)'s occur by degree 7.
Indeed \((D_i+D_k)(D_i+D_k+\gamma_i)=(\gamma_i+\gamma_k)D_k\).
The right side of the ratio has degree eight over \(K\).
Any flip preserving it would translate numerator and denominator
by rational amounts \(p,q\) with \(p(D_i+D_k)=q(D_i+D_j)\).
Flipping \(D_k\) shows \(p=0\), then \(q=0\), and the distinct
\(\gamma\)'s force the trivial flip. Thus all eight values are
distinct. If even one of the \(u\)'s were rational the left side
would have degree at most four. A defect in a single half would
let us choose precisely such a rational lift. Thus either two
doubled tables are full or **every half is full**.

There is a further rigidity in the periodic case. If \(C\) is
eventually periodic, all four excesses \(r_i-d\) are eventually
**constant** along any eligible growing sequence. In fact
\(A,B\) are rational with \(B\ne0\), and the primitive relation
for \(G_i\) is obtained by clearing denominators and taking the
primitive part of
\[
           (A^2+\gamma_i AB+z^2 B^2,\ \gamma_i B,\ 1).
\]
Denote it by \(P,Q,R\). For sufficiently large \(d\) every
kernel triple is a multiple of this relation. To see this, multiply
a proposed equation (5) by a fixed squared common denominator
of \(A,B\). Its value at the true \(G_i\) is integral with
degree at infinity at most \(d+O_{A,B}(1)\), so a nonzero norm
would have degree at most \(2d+O_{A,B}(1)<N\). Conversely every
multiple meeting the degree and divisibility conditions of (5)
is in the kernel, by undoing the first difference.

Let \(\epsilon=0\) when \(1+z\) divides both \(Q,R\) and
\(\epsilon=1\) otherwise. With \(\deg0=-\infty\), the eventual
excess for this observer is exactly
\[
      r_i-d=\max(\deg P,\deg Q-1,\deg R-1)+\epsilon .
\]
Indeed the multiplier must be divisible by \((1+z)^\epsilon\)
and has degree at most \(d-\max(\deg P+1,\deg Q,\deg R)\).
This counts all the relations. As an abstract control for the
series mechanism, the constant center \(c_t=1\) gives \(A=1\),
\(B=1/(1+z)\) and eventual excesses \(1,2,4,6\) respectively.
This control does not assert the existence of a physical all-black
center with zero west.

## 7. Finite checks and scope

The [checker](../04-computation/experiments/eight_rule30_west_doubling.py)
uses Python 3.10 or later. Use the same file as in the
[Pascal checker](rule30-west-pascal.md#exact-checks).

    d=$(mktemp -d)
    c++ -O3 -std=c++17 04-computation/experiments/eight_rule30.cpp -o "$d/center"
    "$d/center" 8388608 "$d/bits"
    python3 -B 04-computation/experiments/eight_rule30_west_doubling.py "$d/bits"

**FINITE-EXACT.** The test constructs (1) on 256 single-seed
dates and 63 different nonempty western starts through 20 dates,
checking (3) including the first nonzero error. It checks direct
and packed lag rows, and their rank agreement with the unit-step
rows. The periodic controls use all binary periods of lengths one
through five after two black bits and test widths 16, 32 and 64.
They exhaust candidate denominators through order \(p+2\) for
each period length \(p\). It suffices to test through degree
\(2p+4\) since beyond degree \(j+1\) both sequences filtered by
a degree-\(j\) denominator are periodic.

The additive 5 in (4) is sharp for the formal series test. For
\(11(01001)^\infty\) with bits in time order one has \(J=5\).
At \(d=16,\ (a,b)=(4181,6765)\) the ranks are \(26,27,29,31\),
so \(e=15=2J+5\). The failed extra shift in the upper bound
can place the constant polynomial's leading coefficient exactly
at \(d-1\), the first sampled coefficient. This example respects
the adjacent products but makes no claim to be a Rule 30 orbit.

In a second run the checker builds all four observations directly
from the exterior through 2,598 dates. It independently matches
the ranks below at widths 2, 4, 8 and 16. The SHA-256 of the
complete standard output with LF endings is
`5618797de69fbb785ab4323ddeda7ffab180bc56ccfb4256b41daf1bdcd1ecf7`.

Larger ranks use **(2)** applied to the SHA-256 checked single-seed
center. Thus they evaluate the exterior formula efficiently and do
not independently simulate every western product at large scales.
For every \(d=2,4,8,\ldots,2048\) use the first consecutive
Fibonacci pair with \(a\ge2,\ N\ge98d+322\). The checker stops
elimination only on full rank or exhaustion of rows.

| \(d\) | \(a,b\) | \(N\) | Rank of each doubled table | Excess |
|---:|---:|---:|---:|---:|
| 2 | 233, 377 | 610 | 4 | 2 |
| 32 | 1,597, 2,584 | 4,211 | 64 | 32 |
| 128 | 6,765, 10,946 | 17,837 | 256 | 128 |
| 512 | 28,657, 46,368 | 75,535 | 1,024 | 512 |
| 2,048 | 121,393, 196,418 | 319,857 | 4,096 | 2,048 |

All eleven widths give \(e=d\). For an infinite proof it would
suffice to show that the minimum intersection in (8) misses
unboundedly many dimensions along even a subsequence. The finite
examples alone do not control the intersections at arbitrary scales.

## 8. One finite computation gives a bound at every width

Use the [packed Berlekamp–Massey implementation](../05-knowledge/results/rule30_continued_fraction_2adic_20261113/scripts/bm.c)
from the [earlier continued fraction calculations](../05-knowledge/results/rule30_continued_fraction_2adic_20261113/README.md).
With the same temporary directory and byte file as in §7 run

    cc -O3 -march=native 05-knowledge/results/rule30_continued_fraction_2adic_20261113/scripts/bm.c -o "$d/bm"
    "$d/bm" "$d/bits"

**FINITE-EXACT.** The single-seed prefix of length \(H=2^{23}\)
has \(k(H)=4\,194\,304\). Over all \(1\le t\le H\), the maximum of
\(|2k(t)-t|\) is 25, first attained at \(t=4\,033\,763\).
As a smaller check the same executable with the extra argument
524288 gives order 262143 and maximum deviation 18 at 420934.

**Consequence for the actual seed.** At every width \(d\ge1\)
and every eligible lag pair, including arbitrarily late levels,
\[
       \boxed{e\ \ge\ \min\{d,4\,194\,303\}.}
\]
Indeed if \(m=N-d-3\le H\), we have
\(k(m)\ge(m-25)/2\ge(97d+319-25)/2>d\), so (4)
forces \(e=d\). For \(m>H\), monotonicity gives
\(J(m)\ge k(m)\ge k(H)\). This certifies at least one full
doubled table for **every** width through 4,194,303, without building
all those matrices, and a fixed minimum excess thereafter.
The quantifier over widths is unlimited but the guaranteed
excess is capped. An eventual period with a sufficiently large
onset or complexity could still pass this bound.
