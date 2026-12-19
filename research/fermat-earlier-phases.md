# Earlier Fermat factors determine a full set of tripling phases

**PROVED.** Put \(n\ge3,\ k=2^n,\ P=2^k+1,\ N=(P-1)/(2k)\).
Let \(p(x)\) be signed binary weight modulo \(P\), read modulo two.
Use the [carry formula and rank theorem](fermat-rule90-tripling.md).
Fix
\[
 h,r\ge2,\qquad h+r\le n+1,\qquad m=2^r,\quad L=N/m .
\]
Call a positive odd label admissible if its prime factors divide
\[
                   2^{2^h}-1=\prod_{j=0}^{h-1} F_j .
\]
Repeated factors are allowed. They need not be known individually.
For example the theorem applies to powers of the composite \(F_5\)
when \(h\ge6\).

For **any** set \(\mathcal A\) of \(m\) admissible labels representing the odd classes modulo \(4m\) up to sign once each, put
\[
                 f_j=\bigoplus_{a\in\mathcal A}p(a3^{mj}).
\]
Then
\[
 \boxed{\begin{array}{ll}
 P\text{ prime}:&\rho(f)=L,\\
 P\text{ composite}:&\rho(f)<L/2 ,
 \end{array}}                                                    \tag{1}
\]
where \(\rho\) is binary Hankel rank. At a prime every consecutive
\(L\)-square Hankel block is invertible. A common time shift
\(3^{mj}\mapsto 3^{s+mj}\) for \(s\ge0\) is harmless. The \(m\)
rays can use actual positive Collatz prefixes of any required
length, or odd legs of primitive Pythagorean triples.

This trades \(m\) times as many initial labels for a factor \(m\)
in the number of time indices. It gives **no** reduction of the
total number of sampled states without a way to contract their
XOR. Establishing a compulsory dependence for \(n\ge33\) remains
**OPEN**.

## The low digits of the phase

For odd \(a\) define the additive character of multiplication
\[
              C_r(a)=\frac{a^{m/2}-1}{2m}\pmod m .
\]
Every odd square is one modulo eight, so repeated squaring proves
integrality. Multiplying the two numerators before subtracting one
proves \(C_r(ab)=C_r(a)+C_r(b)\). Also
\(C_{r+1}(a)\equiv C_r(a)\pmod m\) by squaring again.
For unequal positive odd \(a,b\), let
\(d=v_2(a^2-b^2)-3\). Factoring successive differences of squares
gives
\[
 v_2\big((a^{m/2}-b^{m/2})/(2m)\big)=d .
\]
In particular \(C_r(3)\) is odd, and
\(C_r(a)=C_r(b)\) exactly when \(a\equiv\pm b\pmod{4m}\).
Indeed of \(a-b,a+b\) exactly one has valuation one.

**The phase identity.** If \(P\) is prime, for every admissible \(a\)
\[
              a^{(P-1)/m}=(2^{2k/m})^{-C_r(a)}\pmod P .          \tag{2}
\]
This is a simultaneous statement about the actual triplings.
Since 3 generates the units in this case, the phase defined by
\(a\in3^{j_a}\langle2\rangle\bmod P\) is unique modulo \(N\),
and
\[
              j_a\equiv C_r(a)C_r(3)^{-1}\pmod m.              \tag{3}
\]
Thus when \(d<r\) we have the exact rank
\[
           \rho\big((p(a3^j)+p(b3^j))_{j\ge0}\big)=N-2^d .     \tag{4}
\]
In fact the underlying sequence has minimal polynomial
\((X+1)^N\), and the two translates remove precisely the
multiplicity \(2^{v_2(j_a-j_b)}\). For \(d\ge r\) this argument
gives only the upper bound \(N-m\).

### One cocycle for all odd multipliers

We use the proved identities of [early Pépin](fermat-early-pepin.md)
at \(M=2k\). For orders \(s=4,8,\ldots,M\) choose compatible
roots \(z_s\) with evaluation \(z_s\mapsto c_s=2^{M/s}\bmod P\).
Use the order \(s\) character \(\chi_s\) reducing to
\(x^{(P-1)/s}\), the Gauss sum \(g_s=g(\chi_s)\), and
\(\sigma_a(z_s)=z_s^a\) fixing the additive root. Write
\[
 \pi_{s,j}=1-c_s z_s^{-j^{-1}},\qquad
 E_{s,j}(a)=a-1-\lfloor aj/s\rfloor,\qquad
 Q_s(a)=\prod_{0<j<s,\ j\ {\rm odd}}\pi_{s,j}^{E_{s,j}(a)} ,
\]
where \(c_s\) in the cyclotomic field means the displayed integer.
For all odd integers \(a\),
\[
                    g_s^a/\sigma_a g_s=Q_s(a).                 \tag{5}
\]
At the top order the result for 3 is the exact signed factorization
(3) of early Pépin. For \(-1\) the Gauss sum product is \(P\)
since \(\chi_M(-1)=1\), and \(Q_M(-1)=1/P\). Both sides \(H\)
of (5) satisfy
\[
                 H(ab)=H(a)^b\,\sigma_a H(b).
\]
For \(Q_s\) use \(\sigma_a\pi_{s,j}=\pi_{s,j/a}\) and
\(E_{s,j}(ab)=bE_{s,j}(a)+E_{s,[aj]_s}(b)\) with least positive
residues. Translation \(a\mapsto a+M\) multiplies both top-order
sides by the same
\(g_M^M=\prod_j\pi_{M,j}^{M-j}\). This last identity is the
[full Gauss power](fermat-early-pepin.md#a-formula-for-the-full-power-of-the-gauss-sum)
with factors paired recursively at \(j,j+M/2\), also given by
the preceding-level recursion in [double sign](fermat-double-sign.md#doubling-the-character-order).
Since \(v_2(3^{2^b}-1)=b+2\) for \(b\ge1\), 3 has order \(M/4\)
and its powers omit \(-1\) modulo eight. The signed powers of 3
therefore exhaust the units modulo \(M\), proving (5) at the top.

For descent, put \(U_s=\prod_{j<s/2}\pi_{s,j}\) over odd \(j>0\).
The same full Gauss power calculation gives
\(g_s^2=\pm U_s g_{s/2}\). In (5) the sign cancels for odd \(a\).
Squaring the right side and multiplying by \(\sigma_a U_s/U_s^a\)
gives exponent
\[
 2 E_{s,j}(a)+\mathbf1_{[aj]_s<s/2}-a\mathbf1_{j<s/2}
                = E_{s/2,[j]_{s/2}}(a).
\]
Pair the two lifts using
\(\pi_{s,j}\pi_{s,j+s/2}=\pi_{s/2,j}\) to finish the descent.

### Reducing at an earlier prime

For a prime \(\ell\mid 2^{2^h}-1\) other than 3, the order of two
is a power of two at least four, so \(\ell=1\bmod4\).
Reduce (5) for \(s=m,a=\ell\) at a place over \(\ell\).
Frobenius on the Gauss sum gives the left side
\(\chi_m(\ell)^{-\ell}\). The key scale condition gives
\(c_m=2^{2^{n+1-r}}\equiv1\bmod\ell\).
Write \(z=z_m\), \(u_j=1-z^{-j^{-1}}\) after reduction.
All are units there. Use the representatives \(R=\{1\le j<m:
j\equiv1\bmod4\}\) of odd classes up to sign. They are permuted
by multiplication by \(\ell\). With \(f_j=\lfloor\ell j/m\rfloor\),
pairing \(j,m-j\) gives
\[
             u_j^{\ell-1}(-1)^{f_j}z^{j^{-1}f_j}.
\]
The product of the first factors cancels since \(u_j^\ell=u_{j/\ell}\).
Writing \(b_j=\ell j-mf_j\) and \(Q=(\ell^{m/4}-1)/m\),
\[
 \sum_R f_j=\frac{(\ell-1)(m/2-1)}4,\quad
 \ell^{m/4}=\prod_R\frac{\ell j}{b_j}
   \equiv1+m\sum_R f_j b_j^{-1}\pmod{m^2}.
\]
Therefore \(\sum_R j^{-1}f_j\equiv\ell Q\bmod m\).
The reduction is injective on \(m\)-th roots. Solving for
\(\chi_m(\ell)\), its exponent at \(z\) is
\[
          -Q-\frac m2\frac{\ell-1}{4}
          \equiv -Q-\frac m2 Q^2=-C_r(\ell)\pmod m.
\]
Here \(Q\equiv(\ell-1)/4\bmod2\) by repeated squaring.
For \(\ell=3\) the [earlier exact residue](fermat-early-pepin.md)
already gives exponent \(-(3^{k/2}-1)/(2k)\) at order \(2k\), with the integer quotient taken before reduction. Reducing the exponent
modulo \(m\) gives \(-C_r(3)\). Multiplicativity now proves (2).

## The rank gap survives taking every \(m\)-th step

At a prime, (3) gives all phases modulo \(m\) once. Thus for
\(0\le j<L\) and \(a\in\mathcal A\) the phases \(mj+j_a\) cover
the \(N\) phases once. The parity of \(f\) over this period is one
by the [carry rank theorem](fermat-rule90-tripling.md#3-full-period-exact-rank-and-the-actual-squaring-times).
Since \(L\) is a power of two, the period polynomial is a unit
modulo \(X^L-1\). This proves the prime row of (1).

At a composite, \(R=\operatorname{ord}_P(3)<N/2\) by the same
theorem. Each sampled row has period dividing \(R/\gcd(R,m)\).
When \(m\mid R\) this is less than \(L/2\). Otherwise it is the
odd part of \(R\). There are at least two distinct prime divisors
of \(P\), since an odd exponent divisor \(v>1\) in a perfect power
would put an odd factor \(1+x+\cdots+x^{v-1}>1\) in \(P-1\),
and \(P\) lies strictly between squares. Every prime divisor is
one modulo \(2k\) by the order of two. Hence the odd part of \(R\)
is at most \(\varphi(P)/(2k)^2<N/(2k)\le L/2\).
This proves (1). It is essential to control the odd part when
sampling before dividing the rank.

There is also a simultaneous two-axis version. The \(N\)-square
matrix indexed on both sides by \(\mathcal A\times[0,L)\), with entries
\[
                        p(ab\,3^{m(i+j)}),
\]
is invertible at a prime by permuting the indices into all phases.
At a composite its rank is below \(N/2\), by the row repetition
bound just proved for each fixed \(a\). Replacing the two-axis
reading by a **single** sampled ray need not have full rank even
at a prime. At \(P=257,m=4,a=5\) the sampled period is \(0101\), of rank two.

## Actual tree marks and actual Collatz steps

Every odd \(a>1\) is the odd leg at \(U^{(a-3)/2}\) in the
[Pythagorean tree coordinates](fermat-spine-twins.md#the-tree-isomorphism-and-the-squaring-operation).
The spine coordinate moves by \(s\mapsto3s+3\) under tripling
the leg. This is generally many tree edges. For any prescribed
length take an integer \(B\) larger than the last time needed.
From \(z_0=1+4^B a\) the positive Collatz map stripping all
powers of two after each odd step realizes
\(z_j=1+4^{B-j}3^ja\) through that time. Every used valuation
is exactly two. Then \(p(z_j-1)=p(3^ja)\). This realizes each
finite block with one initial value per ray, without claiming an
infinite constant-valuation trajectory.

For \(m=4\) the actual marks \(3,5,15,9\) are respectively the
root, the \(U\) and \(B\) children, and the squared root. Their
odd classes modulo 16 up to sign are \(3,5,1,7\). They work for
every \(n\ge3\). For \(n\ge33\), the pairs of adjacent spine
vertices \(a=2^{2^j}-1,\ b=2^{2^j}+1\), \(1\le j\le4\),
give \(d=2^j-1\) in (4), hence ranks \(N-2,N-8,N-128,N-32768\)
under primality. Against the reference \(1\) the five labels
\(3,5,17,257,65537\) give respectively
\(N-1,N-1,N-4,N-64,N-16384\). These are predictions for a prime
orbit, with no evaluation at \(F_{33}\).

There is a concrete large family for \(n\ge33\). Take
\(h=5,r=29\) and
\[
 5^a17^b257^c65537^d,\qquad
 0\le a<4,\quad 0\le b<16,\quad 0\le c<256,\quad 0\le d<32768.
\]
The four \(C_r\)-values of the bases have valuations \(0,2,6,14\).
Hence each exponent selects a consecutive group of \(2,4,8,15\)
bits, in increasing order. At each stage the preceding choices
are known, and the current odd multiplier is invertible on its
group. This proves coverage of all \(2^{29}\) phases, without
enumerating them. A common factor of three places even the
reference label on the tree. The shorter horizon is still
\(L=2^{2^{33}-63}\) at \(n=33\).

**Boundary.** The smoothness condition cannot be dropped.
At \(P=257\), \(r=h=2\), label 13 satisfies \(13\equiv-3\bmod16\)
yet the two actual phases modulo four are 2 and 1 respectively
(as checked below). Distinct vertices also need not give independent
phases. Replacing 5 by 45 in the four marks above duplicates the
class of 3. The two-axis matrix then has repeated rows after a
phase permutation even at \(P=257\). Thus a deficient matrix built
from an incomplete family cannot prove compositeness.


## A degree test and the exact rank of adjacent spine reads

These conclusions also apply directly to the field version of
tripling. Put \(q=2^k\), choose a root \(\zeta\) of order \(P\)
in \(\mathbb F_{q^2}\), and write \(x_a=(\zeta^a+\zeta^{-a})^{-1}\)
for \(a\ne0\bmod P\). The map identifies the pairs \(\pm a\)
with the trace-one elements of \(\mathbb F_q\). Indeed \(x_a\)
is in this field by the \(q\)-th power. The equation
\(Y^2+x_a^{-1}Y+1=0\) has roots outside the field and rescales
to \(Z^2+Z=x_a^2\), proving the trace condition. Counting proves
the bijection. For **any** trace-one seed \(x_c\) use
\[
                X_j=x_{3^jc},\qquad X_{j+1}=X_j^3/(1+X_j)^2.
\]

**PROVED.** For \(B\in\mathbb F_2[X]\), write \(b_j=\operatorname{Tr}_k B(X_j)\).
At a prime the criterion for \(\rho(b)=N\) is exactly
\[
 [X^{q/2-1}]\left(B\bmod(1+X+X^2+X^4+\cdots+X^{q/2})\right)=1.   \tag{6}
\]
At a composite every such sequence has rank less than \(N/2\).
Thus lower degree alone guarantees a deficiency even for primes.
For the reciprocal read \(\operatorname{Tr}_k(1/(1+X_j))\)
the polynomial \(B=(1+X)^{q/2-1}\) works by squaring inside
the trace, and reaches the threshold.

At a prime, \(j=0,\ldots,N-1\) gives one seed per Frobenius class,
since doubling the exponent squares \(x_a\) and \(\{\pm1\}\subset\langle2\rangle\).
Every class has size \(k\). Hence the XOR of the traces over a
period equals the sum of \(B\) over all roots of the modulus in
(6). Its derivative is 1. Lagrange interpolation gives precisely
the coefficient in (6). The odd-parity periodic rank criterion
proves the assertion. At a composite use period \(R<N/2\).

There is a sharp example of losing just **one** rank even at
degree \(q/8-1\):
\[
                  \rho\left((\operatorname{Tr}_k X_j^{q/8-1})_j\right)
                        =N-1\qquad (P\text{ prime}).
\]
To see this, let \(t_j=\operatorname{Tr}_k(X_j^{-1})\), which
has rank \(N\) by (6) and the polynomial \(X^{q/2-1}\).
The exponent \(q/8-1\) is equivalent inside the trace to \(-7\).
Expanding \((z+z^{-1})^7\) for \(z=\zeta^{3^jc}\) gives the pairs
of exponents \(\pm1,\pm3,\pm5,\pm7\). Thus the read is the sum
of four translates of \(t\) with phases \(j_a\) for
\(a=1,3,5,7\). Exactly three phases are odd. Indeed 3, 5 and 7
are nonsquares by quadratic reciprocity since \(P\equiv5\bmod12\),
\(P\equiv2\bmod5\), and \(P\equiv3\) or \(5\bmod7\).
Thus \(\sum_a Z^{j_a}\) has a simple zero at 1, as desired.

For \(Y=2^{2^a}\), \(1\le a<h\), \(2^a-1<r\), the same argument
gives the **adjacent** spine pair exactly:
\[
        \rho\left((\operatorname{Tr}_k X_j^{-(Y+1)})_j\right)
                     =N-2^{2^a-1}\qquad (P\text{ prime}).
\]
By Frobenius, \((z+z^{-1})^{Y+1}\) has just the exponent pairs
\(\pm(Y-1),\pm(Y+1)\). Apply (3) to these two addresses, with
\(v_2((Y+1)^2-(Y-1)^2)-3=2^a-1\). These ranks distinguish
losses caused by the read itself from any additional deficiency
that would exclude a prime.


## Compulsory rank loss for the 32 Pascal masks

For \(0\le e<2^h\), let
\[
             a_e=\prod_{i:\ e_i=1}F_i
                  =\sum_{b\subseteq_{\rm bit} e} 2^b,\qquad
             M_h(j)=\bigoplus_{e<2^h} p(a_e3^j).
\]
These labels read the actual Pascal rows modulo two as binary
integers. Include the empty label \(a_0=1\), or multiply all labels
by 3 to put them on the tree and move time by one.

**PROVED.** At every hypothetical prime \(P\) with \(n\ge33\),
\[
                 \boxed{\rho(M_5)=N-16\,454.}
\]
At a composite the rank is below \(N/2\). Indeed take \(h=5,r=29\)
in (3). The translate polynomial on the original sequence is
\(\prod_{i=0}^4(1+Z^{j_{F_i}})\), with multiplicity at one
\[
                         1+1+4+64+16384=16454.
\]
This follows by applying the phase valuation formula to \(F_i,1\).
The composite case uses the common period \(R\). Consequently a
single **additional** lost rank would suffice, whereas these
16,454 dimensions are lost by the choice of reads itself.

There is also a direct cancellation at the start of the actual
orbit, independent of primality. For \(1\le h\le n-3\),
\[
               M_{h+2}(j)=M_h(j)
               \quad\text{whenever }3^{j+1}\le A=2^{2^h}.       \tag{7}
\]
More generally \(3^j\) may be replaced by any odd \(x\) with
\(3x\le A\). To see this, denote binary digit parity by \(t\).
For odd \(y\) with \(3y<P\) the carry formula gives
\(p(y)=t(y)+t(3y)\) over the binary field. All products here are
below \(A^5<P\). For a label \(a_e\) in the smaller family put
\(z=a_ex\) or \(z=3a_ex\), so \(z\le A(A-1)\).
The three extra labels in the larger family multiply \(z\) by
\(A+1,A^2+1,(A+1)(A^2+1)\). The middle product has digit parity
zero since it is two disjoint copies. For the others write
\(z=d(A-1)+s,\ 0\le s<A-1,\ d\le A\). If \(s=0\), both products
are \(d(2^v-1)\) for even \(v\) with \(d\le2^v\), and have parity
zero by the complementary blocks \(d-1,2^v-d\). Otherwise put
\(b=s(A+1)\). The two products are
\[
                   dA^2+(b-d), \qquad dA^4+bA^2+(b-d).
\]
Here \(0<b-d<b+1\le A^2\) and \(t(b)=0\). Their parity is the
same. This proves (7) separately for each old label.

For \(n\ge33\), the 32 and 128 reads agree over at least the
first 20 triplings. The larger read has **strictly smaller**
predicted rank at a prime. It contains the previous five translate
factors and two more, all since \(P\) prime makes every nonzero
label a power of 3. The latter two can only increase multiplicity
at one, possibly killing the whole sequence. Thus the recursive
carry cancellation gives real initial agreements, but a proof of
rank deficiency must control the actual orbit past the boundary
where those disjoint copies meet.


## Three more phase bits, reaching the composite sixth level

**PROVED.** At \(n\ge33\) take \(r=n-2,\ m=2^r\). Then (2) and
(3) hold on **all products of powers of \(F_0,\ldots,F_5\)**.
This is three more bits than the bound \(r+6\le n+1\) for
individual prime factors. In particular
\[
             \boxed{\rho(M_6)=N-1\,073\,758\,278}
                  \qquad(P\text{ prime},\ n\ge33).
\]
Indeed \(d=v_2(F_5^2-1)-3=30<r\). The sixth factor costs
\(2^{30}\) additional dimensions, even though \(F_5\) is composite.

Here \(c_m=2^8\). At any prime factor of \(F_0,F_1,F_2\) this
still reduces to 1, so use the previous proof. For a prime
\(\ell\mid F_j,\ 3\le j\le5\), the order of two is \(2^{j+1}\).
Since \(\ell\equiv1\bmod8\), two is a quadratic residue, so
\(2^{j+2}\mid\ell-1\). The order of \(2^8\bmod\ell\) is
\(w=2^{j-2}\in\{2,4,8\}\). In a reduction over \(\ell\), write
\(2^8=z^d,\ d=mD/w\) with \(D\) odd and \(0<d<m\).

The crucial change is a translation of the odd indices. For
every odd \(a\), we have \((a+d)^{-1}\equiv a^{-1}-d\bmod m\),
since \(a^2\equiv1\bmod8\) and \(m\mid d^2\).
Thus the factors \(1-c_m z^{-a^{-1}}\) are exactly
\(u_{a+d}\) with \(u_i=1-z^{-i^{-1}}\). Denote by \(Q^0\)
the product in (5) with multiplier \(\ell\) and \(c_m\) replaced
by 1. Its value \(z^{\ell C_r(\ell)}\) was computed by pairing
opposites. Since \(\ell d\equiv d\bmod m\),
\[
 E_{m,[i-d]_m}(\ell)-E_{m,i}(\ell)
   =(\ell-1)d/m-\ell\mathbf1_{i<d}+\mathbf1_{[\ell i]_m<d}.
\]
The two boundary products cancel by \(u_i^\ell=u_{i/\ell}\).
As \(\prod_i u_i=2\), the remaining correction is
\[
           Q_m(\ell)/Q^0
       =2^{(\ell-1)d/m}
       =z^{mD^2(\ell-1)/(8w^2)}.
\]
The last equality uses \(2^8=z^d\) and \(8\mid(\ell-1)d/m\).
The correction has order at most four by \(2^{j+2}\mid\ell-1\).
Thus \(D^2\) and the inverse of \(\ell\) can both be replaced
by 1 in its exponent. Solving (5) for the character gives
\[
         \chi_m(\ell)=z^{-C_r(\ell)-m(\ell-1)/(8w^2)} .
\]
All involved roots lift uniquely because \(\ell\) is odd.

On multiplying over the prime factors of \(F_j\) with multiplicity,
the sum of their \(\ell-1\) is \(F_j-1\bmod 8w^2\), since products
of two such differences vanish modulo \(8w^2=2^{2j-1}\).
But \(2^{2j-1}\mid F_j-1=2^{2^j}\). This cancels the correction
for the **whole label**. Dropping this step can change the answer.
For example at \(641\mid F_5\) the correction exponent is
\(-5m/4\), which is nonzero modulo \(m\).

## The full earlier-factor correction, independent of the new rung

Fix \(j\ge2,\ w=2^{j+1}\) and \(n\ge2j+1\). Take \(m=2k\)
and write \(z=z_m\). Then \(w^2\mid m\). For each prime
\(\ell\mid F_j\) define \(s_\ell\bmod w\) by
\[
 2^{s_\ell}=\prod_{\substack{1\le b<w\\ b\ {\rm odd}}}
   (1-2^b)^{((\ell-1)/w)[b^{-2}]_w}\pmod\ell .
\]
It exists uniquely since 2 has order \(w\) and the right side
is a \(w\)-th root. Let \(S_j=\sum_{\ell\mid F_j}v_\ell(F_j)s_\ell\bmod w\).
Then at a prime \(P=F_n\),
\[
 \boxed{\displaystyle
 F_j^{(P-1)/m}=2^{-C_{n+1}(F_j)-(m/w)S_j}\pmod P .}             \tag{8}
\]
Use the same finite quotient \(C_{n+1}\) as above. This formula
uses the full order \(2k\) even though the earlier small-scale
hypothesis \(h+r\le n+1\) is absent.

**Proof.** Choose the reduction over \(\ell\) with
\(z^{m/w}=2\). This is possible since a primitive \(w\)-th root
admits such a primitive \(m\)-th root above it. Partition odd
indices \(a\) modulo \(m\) by \(a\equiv v\bmod w\). In each class
put \(d_v=(m/w)[v^2]_w\). Since \(w\mid d_v\) and \(m\mid d_v^2\),
\[
              (a+d_v)^{-1}\equiv a^{-1}-m/w\pmod m .
\]
Thus the true factor \(1-2z^{-a^{-1}}\) is the translated
\(u_{a+d_v}\) with \(u_i=1-z^{-i^{-1}}\). Translation and
multiplication by \(\ell\) preserve this class. The same boundary
cancellation as above applies class by class, since
\(\ell d_v\equiv d_v\bmod m\). Its correction relative to the
product with scalar 1 is
\[
       \left(\prod_{i\equiv v\bmod w}u_i\right)^{(\ell-1)d_v/m}
            =(1-2^{[-v^{-1}]_w})^{(\ell-1)[v^2]_w/w}.
\]
The equality follows by taking the product of \(1-z^t\) over
one class \(t\equiv-v^{-1}\bmod w\). Substitution
\(b=[-v^{-1}]_w\) gives exactly the defining product for \(s_\ell\).
As \(\ell\equiv1\bmod w\), solving for the character multiplies
this correction exponent by \(-1\bmod w\). Multiplication over
the factors gives (8).

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_phase_corrections.py)
certifies each prime factor by trial division or a recursive
element-of-order-\(\ell-1\) certificate, checks the products and
computes all corrections for \(2\le j\le8\). Run

    python3 -B 04-computation/experiments/fermat_phase_corrections.py

| \(j\) | \(w\) | \(s_\ell\) in increasing prime order | \(S_j\) |
|---:|---:|---:|---:|
| 2 | 8 | 2 | 2 |
| 3 | 16 | 0 | 0 |
| 4 | 32 | 0 | 0 |
| 5 | 64 | 58, 6 | 0 |
| 6 | 128 | 126, 2 | 0 |
| 7 | 256 | 54, 202 | 0 |
| 8 | 512 | 116, 396 | 0 |

The whole-label correction can be posed as one power residue symbol. Let \(\theta\) be a
primitive \(w\)-th root, and put
\[
             V=\prod_{b\ {\rm odd}\bmod w}(1-\theta^b)^{[b^{-2}]_w}.
\]
In the cyclotomic ring the quotient by \(2-\theta\) is
\(\mathbb Z/F_j\), via \(\theta\mapsto2\). Thus the multiplicative
\(w\)-th power residue symbol of \(V\) at the ideal \((2-\theta)\)
is exactly \(\theta^{S_j}\), directly by the prime-by-prime
definition and the Chinese remainder theorem. Each factor
\(1-\theta^b\) has norm two. This isolates a reciprocity question
supported at two and the named principal ideal. The computation
by itself supplies no uniform reciprocity evaluation.

## All earlier Fermat labels, without a separation assumption

**PROVED using Hilbert reciprocity.** For every \(3\le j<n\),
if \(P=F_n\) is prime then
\[
               \boxed{ F_j^N=2^{-C_{n+1}(F_j)}\pmod P.}          \tag{9}
\]
Neither primality nor squarefreeness is required of \(F_j\).
For \(n\ge2j+1\) this says the correction \(S_j\) in (8)
vanishes identically. At \(j=2\) the preceding table gives a
nonzero correction, so the lower threshold is sharp.

### The correct symbol when the two rungs are close

Keep \(m=2k,\ w=2^{j+1}\) and put \(d=m/w\), an even integer.
At each prime \(\ell\mid F_j\) choose a reduction with \(z^d=2\).
The change of indices from (8) now has to be a permutation.
For an odd index \(a\bmod m\), put
\[
 i=(a^{-1}-d)^{-1},\qquad a=i/(1+di),\qquad
             \lambda_i=[i^2/(1+di)]_w .
\]
All divisions are by odd units. The index \(a\) is
\([i-d\lambda_i]_m\), and \(1-2z^{-a^{-1}}=u_i\).
Since \(\ell\equiv1\bmod w\),
\[
 E_{m,a}(\ell)-E_{m,i}(\ell)=
 (\ell-1)\lambda_i/w-\ell\mathbf1_{i<d\lambda_i}
                         +\mathbf1_{[\ell i]_m<d\lambda_i}.
\]
The last two products cancel by \(u_i^\ell=u_{i/\ell}\) and
\(\lambda_{\ell i}=\lambda_i\). Group the remaining product by
\(b=[-i^{-1}]_w\). Each class gives
\(\prod u_i=1-2^b\), with \(\lambda_i=[1/(b(b-d))]_w\).
As before the correction in the character uses the inverse
of this residue symbol, since \(\ell=1\bmod w\). Therefore
the only assertion needed for (9) is
\[
  \left(\frac{V_d}{\,2-\theta\,}\right)_w=1,\qquad
  V_d=\prod_{0<b<w,\ b\ {\rm odd}}
             (1-\theta^b)^{[1/(b(b-d))]_w},                    \tag{10}
\]
where \(\theta\) has order \(w\). The quotient by \((2-\theta)\)
is \(\mathbb Z/F_j\), so the symbol multiplies exactly the
prime contributions just obtained, with multiplicities.

### A fourth-power reduction

We use the local Hilbert symbol of order \(c\), with the Artin
map in the first slot. We use its norm criterion, bilinearity,
the tame formula and the product law
([Columbia algebraic number theory notes, §§16.30–16.33](https://www.math.columbia.edu/~gyujinoh/Spring2024/ANT.pdf#page=155)).
In a totally imaginary dyadic cyclotomic field containing
\(\mu_c\), with \(c\) a power of two, an element \(U\) supported
only above 2 and an integral \(y\) prime to 2 satisfy
\[
                         (U/y)_c=(y,U)_{c,2}^{-1}.             \tag{11}
\]
The left side is the power residue symbol at \((y)\). Indeed
the odd places dividing \(y\) give exactly that symbol by the
tame formula, and other odd places pair trivially. The dyadic
place is unique by the Eisenstein polynomial of \(1-\theta\).
Powering the radical in the local Artin definition gives
\((y,U)_{c,2}^{c/a}=(y,U)_{a,2}\) for \(a\mid c\);
transporting the reciprocity map gives Galois covariance.

The expansion \(1/(b(b-d))=\sum_{t\ge2}d^{t-2}b^{-t}\bmod w\)
terminates since \(d\) is even. We show the symbol is trivial
for each term separately. In fact take any \(t\ge2\), and
a positive integer \(A\) which is even if \(t\) is odd.
The term with weights \(A b^{-t}\) contributes the symbol of
\[
    2^A E_w^4,\qquad
    E_v=\prod_{0<b<v,\ b\ {\rm odd}}(1-\theta_v^b)^{e_b},
 \quad e_b=A([b^{-t}]_w-1)/4,\quad \theta_v=\theta^{w/v}.
\]
The exponents are integral since \(b^2=1\bmod8\) and the
factor 2 comes from the product over all odd \(b\).
The symbol of 2 at \(2-\theta\) has exponent
\(\sum_{\ell\mid F_j}v_\ell(F_j)(\ell-1)/w\bmod w\) in base
\(\theta\), since \(\theta\) reduces to 2. This sum is
\((F_j-1)/w\bmod w\) as \(\ell\equiv1\bmod w\), and vanishes
by \(w^2\mid F_j-1\). It suffices to prove
\((E_w/(2-\theta))_S=1\) at order \(S=w/4\).

For \(v=w,w/2,S\) put \(y_v=1-2^{w/v}\theta_v^{-1}\).
The quotient of \(\mathbb Z[\theta_v]\) by \((y_v)\) is
\(\mathbb Z/F_j\), by setting \(\theta_v=2^{w/v}\).
Each odd prime occurs over \(\ell\mid F_j\) with residue field
\(\mathbb F_\ell\) and multiplicity \(v_\ell(F_j)\).
Since \(S\mid v\), for a numerator from the next lower field
the order \(S\) symbols at \(y_v\) and \(y_{v/2}\) agree by
definition. All reductions of \(\theta_S\) there equal \(2^4\).

For \(v=w,w/2\), pair the indices \(b,b+v/2\) in \(E_v\).
With equal exponents each pair contributes
\((1-\theta_{v/2}^b)^{e_b}\). The difference of exponents satisfies
\[
               e_{b+v/2}-e_b\equiv -A t b^{-t-1}v/8\bmod S .
\]
Indeed \((v/2)^2\) is a multiple of \(w\) even at \(w=16\).
At \(v=w\) this error is zero modulo \(S\) since \(At\) is even.
At \(v=w/2\) it is a constant zero or \(S/2\bmod S\), since
\(b\) is odd. In the latter case we need the quadratic symbol
of \(\prod_{b<v/2,\ b\ {\rm odd}}(1-\theta_v^{b+v/2})\)
at \(y_v\). This product has even valuation as there are
\(v/4\) uniformizers. Locally the square root of
\(y_v=1-4\theta_v^{-1}\) generates the unramified quadratic
extension. Indeed \(Z^2-Z+\theta_v^{-1}\) reduces to
\(Z^2+Z+1\) over \(\mathbb F_2\). Local reciprocity acts there
by Frobenius raised to the valuation, so this error symbol is
trivial by (11) and skew symmetry. Consequently the only
remaining symbol is \((E_S/y_S)_S\) in \(\mathbb Q(\theta_S)\).

### The last dyadic pairing

Write \(\xi=\theta_S\), \(E=E_S\), and let \(B(Y,U)\in\mathbb Z/S\)
be the exponent at \(\xi\) of \((Y,U)_{S,2}\).
For any odd \(a\), let \(\sigma_a\xi=\xi^a\). We have
\[
          \sigma_a(E^2)\equiv(E^2)^{a^t}
                   2^{A(a^t-1)/2}\pmod{(K^\times)^S},
       \qquad K=\mathbb Q_2(\xi).
\]
Indeed \(2e_b=A(b^{-t}-1)/2\bmod S\) depends only on \(b\bmod S\)
since \(At\) is even. Reindex and use the product of all
\(1-\xi^b\) again.

For \(0<l<S/4\) set \(Y_l=\exp(4\xi^{-l})\) and
\(a=1+S/2^{1+v_2(l)}\). Then \(a\equiv1\bmod4\) and
\(\sigma_a Y_l=Y_l^{-1}\). The covariance
\(B(\sigma_a Y,\sigma_a U)=a B(Y,U)\) applied to \(U=2\)
shows \(2B(Y_l,2)=0\), since \(v_2(a+1)=1\). Applied to \(E^2\)
it gives
\[
        2(a^t+a)B(Y_l,E)=-\tfrac12 A(a^t-1) B(Y_l,2)=0.
\]
As \(a^t+a\equiv2\bmod4\), this yields \(4B(Y_l,E)=0\).

Finally \(y_S=1-16\xi^{-1}\). Expand its logarithm and
exponentiate, normalizing \(v(2)=1\), to write
\[
 y_S=\prod_{l\ge1}Y_l^{-2^{4l-2}/l},
      \qquad Y_l=\exp(4\xi^{-l}).
\]
The exponents are dyadic integers interpreted by continuity,
with valuations \(4l-2-v_2(l)\), always at least two and for
\(l\ge S/4\) at least \(\log_2 S\). Thus every factor pairs
trivially with \(E\), by the preceding bound for small indices
and by the symbol order for all larger indices. Equation (11)
proves (10), and hence (9).

The mechanism requires the whole ideal \((2-\theta)\). The two
nonzero contributions at \(F_5\) demonstrate why cancellation at
each prime separately would be too strong. Uniform cancellation
still gives a necessary phase for a prime, without forcing the
actual orbit to miss that phase.

The [extra sign calculation](fermat-earlier-signs.md) gives one more bit for every earlier label and an explicit set of tree marks for stride \(4k\).

## Reproduction

**FINITE-EXACT.** Run the [checker](../04-computation/experiments/fermat_earlier_phases.py)
with Python 3.10 or later.

    python3 -B 04-computation/experiments/fermat_earlier_phases.py

It tests (2) and (3) on every product of the first \(h\) Fermat
numbers with exponents in \(0,\dots,3\) in the four rows below.
Both ranks are computed by binary elimination. Use the four tree
marks for \(m=4\) and the first eight powers of 3 for \(m=8\).

| \(P\) | \(h\) | \(r\) | Products | Aggregate rank | Two-axis rank |
|---:|---:|---:|---:|---:|---:|
| 257 | 2 | 2 | 16 | 4 | 16 |
| 65537 | 2 | 2 | 16 | 512 | 2048 |
| 65537 | 3 | 2 | 64 | 512 | 2048 |
| 65537 | 2 | 3 | 16 | 256 | 2048 |

It checks (4) on all pairs of marks, the 16-step integer Collatz
lifts and both hostile rank examples at 257 (the duplicate has rank
12), and all 12,400 cocycle coefficient identities at orders
8 through 128 dyadic with odd multipliers from \(-1\) through 17.
For \(F_5\) it checks the sampled state periods
\(2791840,1395920,697960\) at strides \(4,8,16\). At \(n=33\)
only the four small phase-code valuations are evaluated.
