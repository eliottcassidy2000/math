# Keeping the same free register through a three-tenths crossing

**PROVED with FINITE-EXACT inputs.** For every sufficiently large
prescribed prime, synchronize the binary or full 65-letter address,
the whole sequence of nested brackets, and a three-tenths error
bound on a selected side of the final bracket. The bound applies
even to the **joined answer**. This uses much smaller left ports
and a fixed square modulus in the ordinary corrections. The number
of left ports and the extra 65-power precision here are subpolynomial.

**OPEN.** The new construction gives a nearby nonzero error on a
prescribed side. It does not give exact attainment of the chosen prime.

A [one-level variant](torus-neutral-digits.md#prescribing-the-prime-first)
uses the same crossing with an extra binary choice in every digit.
It gives a growing interval of consecutive integer quotients while
retaining the joined error bound.

## Statement

Take $N=\log p$ and choose $t$ with
$\sqrt N\le t\le N/(\log N)^2$. Put
$$
 m=1597^2,\quad K=189m,\quad
 B=7m\ \text{or}\ K,\qquad 1\le d\le t,\quad D=65^d.
$$
Use the raw twelve-flip version for $B=7m$ and the compensated
version with at most 54 flips for $B=K$.
Prescribe a normalized left address extending 23 modulo 27
through $8\le j\le t$ ternary places. Also prescribe the $d$
initial switch letters of the [shared prefix](torus-curved-prefix.md#statement),
including any of its mixed alphabets with $s$ binary sites followed
by $d-s$ [full digits](torus-full-digits.md#compact-alphabet).
Finally choose a sign.

There are $\exp(\Omega(t))$ distinct primitive paired left ports
$(a,c)$ of size $\exp(O(t))$ after one common left word. Each has
a primitive arithmetic partner $(b,V)$ with
$$
 ab+2cV=p,\quad b\equiv V\equiv1\bmod m,\quad b\equiv1\bmod27,
 \qquad b+4V\equiv5\bmod7,\qquad .50<b/V<.53 .
$$
Here $V$ is odd and $V=p^{1-o(1)}$.
For each such partner there are paired physical ports $(b_i^\pm,V)$
at $0\le i\le k=\lfloor\sqrt t\rfloor$, on the **same integer** $V$,
satisfying
$$
 b_i^-<b<b_i^+,\qquad e_i^\pm=(b_i^\pm-b)/(2B)\in D\mathbb Z.
$$
Every next closed interval lies in the open gap between marks
268 and 269 of the preceding geometric 576 subdivision. Flip bounds
apply to the two endpoints at one depth. At the **chosen sign**
of depth $k$, with $e$ its error, we have
$$
 \boxed{\quad 0<2aB|e|\le p^{3/10}\exp(O(t\log t)).\quad}       \tag{1}
$$
The joined outputs are $p+2aBe$ and $7p+14aBe$.
Thus at $t=\sqrt{\log p}$ even the absolute joined error for
both targets is at most $p^{3/10+o(1)}$. Choosing the opposite
sign afresh can change the partner and the left port.

The match of the two metrics uses the following older facts.

* In the [curvature argument](torus-curved-prefix.md) both endpoints
  have a common compulsory factor $D$ in their errors, but the number
  of points expected in a small interval for one frozen earlier
  prefix eventually falls below one.
* The [three-tenths crossing](chan-pak-uniform-three-tenths-window.md)
  varies sum lines before crossing and avoids the boundaries of
  complementary binary blocks. Its height model used a literal
  single-arc edit. Here the observable is a product of two different
  port readings. The crossing has to respect the earlier exterior
  meshes and the arithmetic partner.
* The [359-digit threshold](torus-curved-prefix.md#8-exact-zeros-and-a-sharp-one-unit-miss)
  makes the strict endpoint test essential. The change here is to
  choose the last singleton mask and earlier scales together.
  There is no assertion of extending an already frozen numerical $V$.

## 1. Choose the right layout

Use the profile conventions of the
[shared-prefix construction](torus-curved-prefix.md#1-tracking-the-common-offset).
Use its $A_0$ with $T=2^{\lceil t\rceil}$, the first ten tags
giving 522 and last singleton untagged. Adopt the
[exterior recursion](torus-changing-tail.md#the-exterior-recursion)
$$
 A_{i+1}=A_i J U_{\ell_i}(z_i),\quad
 X_i=W\mathcal B^r C^n D_{17}^{u-w_i}D_{37}^{w_i-i},
 \qquad A_i X_i U_{s_i}(q_i).
$$
Write $M_i=f_{A_i X_i}$. The ordinary product
$g=g_{A_i X_i}=D\,65^{1+r+n}23^u$ is independent of $i$.
Use its $d_i,h_i,w_i$ and take $u=w_k$ or the next even number.
Take $r,n$ in $[\sqrt t,\sqrt t+36]$, with residues 0 and 22
respectively modulo 36, allowing a further bounded nonnegative
multiple of 36 in $n$. Take all $\ell_i=\lceil C_1\sqrt t\rceil$
for a sufficiently large constant $C_1$.
Thus $\log M_i,\log g=O(t)$ and $\log f_{X_i}=O(\sqrt t)$.
Each transition modulus in the
[adjacent compatibility equation](torus-changing-tail.md#adjacent-compatibility-suffices)
has log bounded by $O(\sqrt t)$ independently of $C_1$, so these
lengths suffice. Choose lengths backwards by $s_i=s_{i+1}+\ell_i+h_i$
once $s_k$ is chosen. The ratios of $M_i2^{s_i}$ and their
congruences modulo 13 are unchanged. In particular any two such
products have ratio between $.947$ and $1.056$.

Write $Y=A_k X_k$, $M=M_k$, $P=P_Y$, $Q_*=Q_{*,Y}$.
The terminal raw bit in $X_k$ is zero for the lower sign and
one for the upper. Keep all its wrapped choices fixed, say zero.
The $n$ neutral choices will be used only after the last suffix
is fixed. These choices do not change $M,g,P,Q_*$.
From the initial ten bits,
$$
                 .509<P/M<.511 .
$$
The following choices put the target at an interior tangency for
a split of the last suffix into lengths $r_1,r_2$ with
$U=2^{r_1}$ and $L=2^{r_2}$, $s_k=r_1+r_2$. These letters $U,L$
denote the two new binary scales.

## 2. Calibrate both directions before rounding

Use the [square lift](torus-swap-lift.md) and
[moving root](torus-port-bridge.md#fixing-the-moving-root-first).
Fix the returned word with the prescribed address, normalized
value $x$, scale $q=25366448111847648^j$ and
$A=1+4x$, $B_0=1+6x$. For the primitive input $(h,v)$
with residues (8) of the [vector proof](torus-vector-fano.md#4-realizing-the-centers-by-paired-tournaments)
the output is
$$
 a=v\,a_*(h/v),\quad c=v\,c_*(h/v),\quad
 a_*(z)=2q(z+3)-(Az+2B_0),\quad c_*(z)=2(Az+2B_0).
$$
The word gives $a+2c\equiv p\bmod m$ by the $42DQ^i$ swaps
in the earlier notation. In particular both $a,c\bmod K$ are
fixed before calibrating. Require in addition
$$
 f_{\rm left}\equiv1\bmod13,\qquad
 h/v\equiv33/64\bmod65 .
$$
Here $f_{\rm left}$ is the body factor before the returns.
Consequently $v\equiv49\bmod13$ and $a,c\bmod13$ are known.
The pair up to a unit at five is known as well.
As before $a$ is coprime to $13\cdot17\cdot37\cdot61$, $v$ is a unit
at five, and $\gcd(a,2c)=1$. The flexible precision in these
assertions is proved below.

Put $z_*=33/64$, $C_*=2c_*(z_*)/a_*(z_*)$,
$\alpha_*=.510$ and $R_*=55.5/13$.
By changing $n$ by a bounded multiple of 36, choose an integer $b_0$
so that
$$
  \left| 2^{-b_0}\frac M g(C_*+\alpha_*)-R_*\right|<.001.
$$
Indeed the irrational rotation has step $36\log_2(976/65)$
modulo one, so one bounded initial segment suffices uniformly.
Neither $P$ nor the masks need to be known here.
We have $b_0>0$ eventually and $b_0=O(t)$.
Choose the dyadic $U$ so
$$
 a_{\rm coarse}=\frac{p}{13g(R_* U)^2}
             \in [\exp(C_2 t),4\exp(C_2 t))
$$
for a sufficiently large fixed $C_2$. Set $L=2^{-b_0} U$.
Both scales satisfy $U,L=p^{1/2+o(1)}$, so these are positive integer scales.
This fixes all lengths.

Now choose the masks $A_i$. The argument of
[§2 of the curvature proof](torus-curved-prefix.md#2-all-but-the-last-variable-word)
applies verbatim to the congruences with $K$ in place of $K'$.
Indeed the arithmetic relation $ab+2cV=p$ has a chosen class
of its solution parameter modulo $K$ giving the stated residues
of $b,V$. The resulting $V\bmod K$ uses only $a,c\bmod K$.
This sets $Q_{*,A_0}\bmod B$ and, at each later level, $z_i\bmod B$.
For $\alpha=P_{A_0}/f_{A_0}$ require in addition
$$
 a\alpha+2c\equiv p/(49MUL)\bmod13,\qquad
 a\alpha+2c\not\equiv0\bmod5 .
$$
These conditions use only the already known residues and ratio,
and can be imposed by choosing the initial singleton slope
reading modulo 65. The joint binary reversal estimate in the
curvature proof applies. Later $z_i$ satisfy the adjacent
compatibility equations as well as the $B$ classes with high
bit one. All of $P/M$ is now determined.

Set
$$
 C_0=(M/g)(C_*+P/M),\qquad
 T_*=(C_0+1/2)L,\qquad a_{\rm aim}=p/(13gT_*^2).
$$
Then $|T_*/U-R_*|<.005$ eventually. Indeed
$C_*>2$ by the moving root bounds, so
$2^{-b_0}M/g<2$, and $2^{-b_0}\to0$.
Thus $a_{\rm aim}\asymp a_{\rm coarse}$.
We can calibrate the left port at
$$
 v_{\rm aim}=a_{\rm aim}/a_*(z_*),\qquad
 |h/v-z_*|+|v/v_{\rm aim}-1|\le\exp(-C_3 t),                 \tag{2}
$$
where $C_3$ is chosen larger than the bound on
$t^{-1}\log(M/g)$ by at least two, and $C_2$ is taken last.
It follows that with
$$
 R=\sqrt{p/(13ag)},\qquad C=(M/g)(2c/a+P/M)
$$
we have
$$
 |R/U-R_*|<.006,\qquad |R-(C+1/2)L|<.01 L .                 \tag{3}
$$
The second estimate uses $U/L=O(M/g)$.
Thus $R-49U/13$ and $R-CL$ are strictly inside $[0,U)$ and
$[0,L)$, respectively, with fixed proportional margins.

### Proof of the left calibration

Take the bounded-composition free blocks and sieve of
[§4 of the vector proof](torus-vector-fano.md#4-realizing-the-centers-by-paired-tournaments),
with the following explicit changes. Extend the initial six
singletons with $l=\lceil 3 C_3 t/\log 2\rceil$ fully tagged
singletons, before the three fixed guards. Their joint
$Q_*$ is still 62 and the singleton prefix has
$(P+1)/f=33/64$. The first fully tagged 65 guard gives the
same ratio modulo 65 in the full $P/f$, since $911\equiv976$
there and the ordinary factor kills all further terms.
Cutting the word after the first fixed guard gives
$h/v\equiv33/64\bmod65$. In detail the prefix ending at the first
guard has ordinary factor 65, and the remaining body has both
$g,T_*$ divisible by 65 from the many later neutral sites.
Thus the possible nonzero $S_*$ of the prefix causes no error.
The prefix $Q_*$ condition keeps the three exclusions at
$17,37,61$ unchanged.

Take $\lfloor t\rfloor$ free blocks, the original neutral count
$r_0=\lceil\lfloor t\rfloor/\sqrt{\log\lfloor t\rfloor}\rceil$,
and the original final guards. Use the bounded even shift in
the number of 272 guards and a binary suffix of length $s$,
taking $s$ in one class modulo 12 to ensure
$f_{\rm left}\equiv1\bmod13$. Use the irrational rotation there
with fixed relative tolerance $10^{-5}$ at
$v_{\rm aim}/55.5$. Since $q=\exp(O(t))$, taking $C_2$
sufficiently large gives $3C_3t<s\log 2=O(t)$.
Pick the suffix mask $w$ a multiple of $5\cdot19\cdot23$
with
$$
 w/2^s=(v_{\rm aim}/f_{\rm left}-49)/13+O(2^{-s}) .
$$
Its fraction is strictly between .499 and .501. Earlier
letters affect $v/f_{\rm left}$ by only $O(2^{-s})$.
The extended initial singletons fix the slope with error
$O(2^{-l})$, and the ordinal defect $O(tg_{\rm left}/f_{\rm left})$
is smaller than the required tolerance. This proves (2)
uniformly before sieving.

The fixed residue sieve of the vector proof is unchanged.
The new powers of two are units on its odd moduli. The
length is $O(t)$ and $\log v=O(t)$, so primes larger than
the number of free blocks cost $O(1/\log t)$ in the
reciprocal sum. Their count is $O(t/\log t)=o(r_0)$ by
the factorial bound. Thus the same positive fraction survives,
including the extra exclusions from $a$ at $17,37,61$ as
$1/17+1/37+1/61<1/4$. Its first-difference decoder still
separates $\exp(\Omega(t))$ ports. All these choices have
the same already used residues.

## 3. The exact mask progression

Let $z$ be the terminal singleton mask $q_k$ of length $r_1+r_2$.
The common $V$ is
$$
            V=49M U L+13(g+Q_*+M z).                         \tag{4}
$$
The earlier levels are compatible exactly on one class of $z$
modulo $17^{w_k}$ by the [simultaneous mesh](torus-changing-tail.md#controlling-the-simultaneous-mesh).
Fix now one actual calibrated left port. As in the curvature proof,
impose $b\equiv\alpha V\bmod D$ on the arithmetic solution parameter
in addition to its original class modulo $K$. The coefficient is
a unit, so the result fixes $V\bmod aKD$, guarantees
$V\equiv49M U L\bmod13$ and makes $V$ a unit at 5 and 13.
The simultaneous mesh $13M17^{w_k}$ has gcd 13 with $aKD$,
and the readings at 13 agree. Thus (4) reduces all these
conditions to **one** class
$$
       z\equiv z_0\bmod W,\qquad W=17^{w_k}aKD/13 .
$$
Here $W$ (now denoting the modulus) is odd and $\log W=O(t)$.
The remaining task is to cross the real target inside this exact
class.

## 4. A crossing whose mirrored changes fill the class

Write $r(n)$ for reversal of the low bits after the binary point,
$r(n)=\sum_{i\ge0}n_i 2^{-i-1}$.
Split
$$
 z=L u+L-1-\operatorname{rev}_{r_2}(v),\qquad
        0\le u<U,\qquad 0\le v<L .
$$
Here $u,v$ are local indices, distinct from the guard count
and earlier left register.
Writing $x_0=49U/13$, $y_0=CL$, $c_*=(g+Q_*)/M$, we get
$$
 \frac{a b'+2cV}{13ag}
  = xy+O(N),\quad
 x=x_0+u+1-r(v)+(c_*-1)/L,\quad
 y=y_0+v+1-r(u)-1/U .                                      \tag{5}
$$
Indeed $V=13MLx$ and the final singleton slope is
$(v+1-r(u)-1/U)/L$. Equation (5) follows from
$b'=(P_{\rm full}/f_{\rm full})V+O(Ng)$.
It is uniform in the neutral counter. The target on this scale is
$R^2$ of §2.

Take a power $H$ of two in $[R^{1/5}/2,R^{1/5}]$.
On a sum line $u+v=m_0$ with $H\mid m_0+1$, the low $\log_2 H$
bits of $u,v$ complement. Thus, with
$X_0=x_0+u+1$, $Y_0=y_0+v$,
$$
 x+y=X_0+Y_0+O(1/H),\qquad x-X_0,Y_0-y=O(1).
$$
Here $1/L,1/U=o(1/H)$ by (3). Near the crossing let
$J=\lceil\exp(20(\log\log R)^2)\rceil$ and $Z_*= \sqrt{R H J}$.
When $|X_0-Y_0|\ll Z_*$,
$$
                        xy=X_0Y_0+O(R/H+Z_*).                \tag{6}
$$
Within a fixed $H$-block of consecutive $u$ on the line,
the higher bits of both $u$ and $v$ stay fixed, so $x+y$ is
constant. The product $xy$ therefore varies by $O(Z_*)$ per
step since $x-y$ changes by $O(1)$.

There is one congruence to impose **before** choosing the line.
Modulo three, $\operatorname{rev}_{r_2}(v)\equiv
2^{r_2-1}v\equiv-Lv$, so $z\equiv L(m_0+1)-1$ there.
Choose $m_0$ in the unique class modulo $3H$ giving
$z\equiv z_0\bmod3$ and $H\mid m_0+1$. Here $3\mid W$.

Use the [square-root crossing lemma](chan-pak-uniform-three-tenths-window.md#a-crossing-lemma-for-the-square-root)
with step $3H$. For clarity start with the least allowed $m_*$
such that $m_*+x_0+y_0+1\ge2R$. For the line
$m_0=m_*+3Hj$ the smaller root in $u$ of $X_0Y_0=R^2$,
in units of $H$, is
$$
 \frac{m_0+y_0-x_0-1}{2H}
 -\sqrt{\frac{3R}{H}}\sqrt{j+\theta}
 \sqrt{1+\frac{3H(j+\theta)}{4R}},
 \quad
 \theta=\frac{m_*+x_0+y_0+1-2R}{3H}\in[0,1).
$$
Only the affine summand and the harmless bounded dyadic
rounding of $H$ change from the lemma with its $X=R$
and odd step coefficient three. The moment cancellation there
annihilates that entire summand, so the same proof is uniform
here. For some $J\le j\le2J$ the root has distance at least
$\nu H$ from the two block boundaries with
$\nu\gg(\log R)^{-3}$. The derivative has order $Z_*$
throughout that block. All indices in it are legal by the margins
(3), because $H,Z_*=o(\min(U,L))$.
At $\nu H/2$ to either side, the proxy brackets the target with
margins $\gg\nu H Z_*$, dominating $R/H+Z_*+N$ since
$\nu\sqrt J\longrightarrow\infty$.

### Matching the odd modulus in each small subblock

Inside each aligned subblock of $2^{\ell_*}$ consecutive sites, with
$\ell_*=\lceil C_4 t\log(2t)\rceil$ and $C_4$ large enough, the low
$\ell_*$ bits of $u$ are free. We have $\ell_*=o(\log H)$.
The changes in $z$ have coefficients
$L 2^i+2^{r_2-1-i}$, $0\le i<\ell_*$, since the low bits on the
opposite side are complementary. These choices cover *every*
residue modulo $W$ with the chosen class modulo three.

To see this, use the
[binary reversal estimate](torus-joint-addresses.md#a-binary-reversal-estimate)
with its Fourier proof. At frequency $j$ modulo $W$ put
$\phi_i=j(L2^i+2^{r_2-1-i})/W$. Since
$2\phi_{i+1}-\phi_i=3jL2^i/W$, the absolute normalized Fourier
coefficient is bounded by
$$
 \prod_{i<\ell_*}|\cos(\pi\phi_i)|
 \le \exp\left(-\frac19\sum_{i<\ell_*-1}\|2^i(3jL)/W\|^2\right),
$$
where $\|\cdot\|$ means distance to an integer. The Hölder block
estimate of that proof, with block length
$\lceil\log_2(2W)\rceil$, bounds the sum of these estimates
over $3j\ne0\bmod W$ by less than $1/2$ for large $C_4$.
The map $j\mapsto3jL$ has multiplicity three.
The three remaining characters give exactly the already prescribed
modulo-three condition. Fourier inversion proves the coverage.

Select one matching site in each successive subblock. The displacement
of $O(2^{\ell_*})$ in rounding costs $O(2^{\ell_*} Z_*)=o(\nu H Z_*)$, so
the true readings still bracket the target by much more than
one such step. At each selected site independently, vary the
neutral count to impose $b'\equiv b\bmod B$. A unit step
$-26g/65$ modulo $K$ suffices, as $n$ eventually exceeds the
fixed $K$ with room for the fourteen-edit compensation. This
preserves $V$ and leaves the proxy unchanged. The opposite raw
or compensated choice has the same congruence by §2. The common
initial address and the two-factor bound of the curvature proof
give $b'\equiv b\bmod D$ on both choices. Oddness supplies the
factor two. Thus (5) and the constant-sum step bound give
physical readings strictly above and strictly below the target
within $O(ag\,2^{\ell_*} Z_*)$ in joined units. For strictness, take
the last strict value below and the next strict value above,
allowing intervening equalities. Choose the sign corresponding
to the fixed terminal switch bit. Since $a,g=\exp(O(t))$,
this proves (1).

## 5. Return to one V

At these crossings $u=R-x_0+O(Z_*)$, hence
$V/(MUL)=13R/U+o(1)$ lies in $(55,56)$.
By the ratio bounds, $52<V/(M_i2^{s_i})<60$ at every earlier
level. All the earlier suffixes given by the simultaneous mesh
are therefore legal. Also $b/V$ is in $(.50,.53)$ by (1) and
the initial ten tags. The arithmetic partner is primitive since
the gcd divides $p$ and $V<p$.

The selected terminal endpoint lies on the prescribed side, while
the other switch has a gap in first-register units comparable to
$Vg_{A_k}/f_{A_k}=p^{1-o(1)}$, by the separated slope intervals
in the curvature proof. Thus the terminal pair straddles $b$.
The earlier pairs can each be corrected independently by their
own neutral counter as above. The
[twenty-bit calculation](torus-changing-tail.md#a-fixed-open-gap-after-reversing-twenty-bits)
applies unchanged, since all terms of the form
$f_{A_i}Ng/(g_{A_i}V)$ are now $p^{-1+o(1)}$.
This gives the claimed nesting with $D\mid e_i^\pm$ at every level.

The limiting obstruction is still visible at the crossing. The
guaranteed bound for $|e|/D$ from the proof is of order at most
$g\,2^{\ell_*} Z_* /(B D)$. The leading factor $g/D$ retains every
ordinary factor outside the selected digit segment, and
$Z_*=p^{3/10+o(1)}$. Neither this estimate nor the availability
of all 65 choices per digit ensures that the integer quotient
falls below one.

## Verification

Run `python3 -B 04-computation/experiments/torus_palindrome_exterior.py`.
The [replay](../04-computation/experiments/torus_palindrome_exterior.py)
checks the exact split identities, the complementary-block
step mechanism, and the odd-class obstruction and coverage.
Its finite crossing test uses scaled register parameters and
does not certify primality or the asymptotic constants.
Compare its [output](../04-computation/experiments/torus_palindrome_exterior.txt).
