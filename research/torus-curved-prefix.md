# Simultaneous divisibility and a power below the square-root error

**PROVED with FINITE-EXACT inputs.** A shared prefix keeps the 5-adic
and 13-adic addresses on both sides of every nested bracket. Varying
the last binary word and using the curvature of $p/(ay+2c)$ breaks the
square-root exponent in the first register.

**OPEN.** The resulting integer quotient can still be large. Section 6
centers the search on a physical slope and gives the remaining
small-interval question.

## Two developments with different choices of the free register

* **Choose the free register with the prescribed prime.** The
  [complementary binary crossing](torus-palindrome-exterior.md)
  gives a joined error at most $p^{3/10+o(1)}$ on a prescribed side
  while preserving nested replacements and divisibility by $65^d$.
  It uses smaller left ports, subpolynomial precision and a fixed
  ordinary modulus.
* **Keep the integer from Section 8.** The
  [exact local spectrum](torus-fixed-spectrum.md) gives just 31
  readings across all six certified types. The
  [divisor test](torus-left-pin.md) also forces the left return.
  [Changing the rooted seed](torus-seed-pin.md) still forces
  $e/65^8=1$ modulo $65^{15}$ near the target under the stated
  deletion and singleton conditions. The
  [padding argument](torus-spectrum-padding.md) transports the
  original gap to unbounded sizes without asserting primality.

## Statement

Use $\delta,c_0$ and the left ports of the
[corrected bridge](torus-port-bridge.md#statement), including its
$42DQ^i$ swap at $m=1597^2$. Below $D$ is reused for a new modulus.
Let $Z$ be dyadic in $[100p^{1/2+\delta},200p^{1/2+\delta})$. Write

$$
 t=\sqrt{\log p},\quad k=\lfloor t/\log t\rfloor,\quad
 K'=189\cdot1597^{\lfloor(\log p)^{1/5}\rfloor},\quad
 \tau=9\delta/8,\quad \beta=\delta/128,\quad
 d=\lfloor\beta\log_{65}p\rfloor,\quad D=65^d .
$$

Take $B=K'/27$ for raw twelve-flip brackets or $B=K'$ for
compensated brackets with at most 54 flips. Choose a binary address
of length $d$ **in advance**, consisting of a raw switch and $d-1$
wrapped switches, separate from the local switches in the brackets.

For every sufficiently large prime $p$ and every normalized ternary
address modulo $3^j$ extending $23\bmod 27$, $8\le j\le c_0\log p$,
there are more than $p^{.629}$ primitive paired left ports $(a,c)$.
For each there are at least $p^{.84\delta}$ distinct arithmetic
partners $(b,V)$ with

$$
 ab+2cV=p,\quad b\equiv V\equiv1\bmod m,\quad b\equiv1\bmod27,
 \quad b+4V\equiv5\bmod7,
$$

$54Z<V<57Z$, $V$ odd, $V\equiv62Z\bmod13$ and $.50<b/V<.53$.
At each partner there are physical paired right ports $(b_i^\pm,V)$
at depths $0\le i\le k$ sharing the prescribed address and the
**same integer** $V$, with

$$
 b_i^-<b<b_i^+,\qquad e_i^\pm=(b_i^\pm-b)/(2B)\in D\mathbb Z .
$$

Each new closed bracket lies strictly between marks 268 and 269 of
the previous geometric 576 subdivision. Flip costs refer to the two
ends of an individual bracket. Orders may change between depths.
The [one-arc join](chan-pak-prime-port-matching.md#a-port-and-a-scale)
gives $p+2aB e_i^\pm$ and $7p+14aB e_i^\pm$ from the same error.
At the final depth,

$$
 \boxed{|b_k^\pm-b|\asymp p^{1/2-\delta/8},\qquad
 |e_k^\pm|/D\asymp p^{1/2-17\delta/128}/B .}
$$

The absolute error of the first joined answer is $O(p^{1-\tau})$.
This differs from the [absolute cube-root window](chan-pak-seven-unrestricted-cube-root.md)
in what is held fixed.

## 1. Tracking the common offset

The closest mechanism is [nested changing tails](torus-changing-tail.md).
For a fixed chain of old prefixes, the
[moving-suffix bound](torus-moving-suffix.md) leaves very few good
partners even with considerable freedom in the last core. The
[earlier synchronization](torus-saturated-errors.md) picked one
side. Put the synchronized switches *before* the nesting starts.
Use the free slope inside the last binary word to select a favorable
progression.

Use the profiles $g,f,P,Q_*,S_*,T_*,E_*$ of the
[ordinal calculus](torus-port-bridge.md#a-switch-that-fixes-the-free-register).
Write $Q_Y$ for $Q_{*,Y}$. In particular an untagged singleton
has $S_*=0$. Put $F=249856$, $G=65$, $L=999424$.
Use $W$ for a raw block and $\mathcal B$ for a wrapped block.
Start with a singleton word $U_{\lceil t\rceil}(q)$ of two-cover
factor $T=2^{\lceil t\rceil}$ and $P=I=T-1-\operatorname{rev}(q)$.
Fix its first ten tags to the binary expansion of 522 and
its last tag to zero. Define

$$
 A_0=U_{\lceil t\rceil}(q)\ W\,\mathcal B^{d-1} U_1(1).
$$

The $d$ choices in $A_0$ are prescribed. Write $H_i=f_{A_i}$,
$g_i=g_{A_i}$. For **any** continuation $Y$ with $g_Y=h$,
the last untagged singleton of $A_0$ gives $S_{*,A_0}=0$.
Thus for $b'=29g+62P-13E_*$ and $V=49f+13(g+Q_*)$ on $A_0Y$,
$$
 b'=g_0 b'_Y+P_{A_0} V_Y-13 E_{*,A_0}h,\qquad
 V=H_0 V_Y+13(g_0+Q_{A_0}-H_0)h .
$$
Eliminate $V_Y$. With $\alpha=P_{A_0}/H_0$ this gives

$$
 \boxed{b'\equiv \alpha V+\chi\pmod D,\qquad
 \chi=-13h\big(E_{*,A_0}+\alpha(g_0+Q_{A_0}-H_0)\big).}       \tag{A}
$$

Indeed $g_0=D$, $H_0=2T F L^{d-1}$ is a unit there.
The ordinary factor $h$ will be *identical* at all depths and
on both branches. It is divisible by 65, so $\chi=0\bmod65$.
We do not need $D\mid h$. This saves the $d$ additional fully
tagged cores that would suffice to annihilate the entire offset.

Write
$$
 H_0/g_0=p^{\rho+o(1)},\qquad
 \rho=(\log_{65} L-1)\beta,\qquad .0180\delta<\rho<.0181\delta .
$$

Both $\alpha=(I+\alpha_*)/T$ and $Q_{A_0}=D q+T Q_{\rm rest}$
will matter. Here $\alpha_*$ and $Q_{\rm rest}$ are the slope
and complementary reading of all of $A_0$ following the initial
singletons.

## A two-factor bound for the offset

The [ordinal defect identity](torus-exterior-grid.md#3-replacing-the-entire-wrapped-run)
actually forces $\chi=0\bmod D$ throughout this proof. This explains
why a second bank of $d$ guards can be removed even when the later
ordinary factor varies.

**Lemma.** Suppose a prefix $A$ consists of letters with $g=1$ or
65, with all $f$ units at 5 and 13. Suppose $d$ of them have
$g=65$. Write
$\mathcal D_A=P_A-E_{*,A}-P_AQ_A/f_A$.
In the ring of rationals whose denominator is prime to 65,
$$
 65^{\max(d-2,0)}\mid\mathcal D_A .
$$
Indeed for any two subwords $U,V$ the exact formula is
$$
 \mathcal D_{UV}=g_V\mathcal D_U+g_U\mathcal D_V
 -S_{*,U}(g_V-T_{*,V})-g_U g_V(Q_U/f_U)(P_V/f_V).
$$
The individual defects are integral in this ring. If $U$ has
$i$ factors of 65 then $S_{*,U}$ has at least $\max(i-1,0)$,
since only its last letter can be missing from the ordinary
product. Similarly $T_{*,V}$ can miss only the first letter.
The cross term therefore loses at most two factors. Induction
gives the lemma. It works for any odd base in place of 65 with
the same unit and factor hypotheses.

For $A=A_0$, formula (A) reads
$\chi=13h(\mathcal D_A-\alpha g_0)$. Hence **just two factors**
of 65 in $h$ suffice at every depth, even for unbounded $d$.
For this statement the vanishing last tag is retained.
One factor cannot suffice uniformly. For
$A=C C U_1(1)$ with the neutral $E_*=40$ letter,
$h=65$ gives $\chi=845\bmod4225$ while $h=4225$ gives zero.
The obstruction is exactly the boundary term in the defect.



## 2. All but the last variable word

Use the [sieved left ports](torus-changing-tail.md#the-new-letter)
with $a$ prime to $2,13,17,37,61$, $\gcd(a,2c)=1$,
$a,c\asymp p/Z$ and the same real calibration. Fix a lift of the
bridge parameter $v$ modulo $K'$ for
$(b,V)=(b_* - 2cv,V_*+av)$. This fixes $V\bmod aK'$.
In the notation of the [exterior recursion](torus-changing-tail.md#the-exterior-recursion)
take exactly its $J$, $r,n$, calibration guards, $d_i,h_i,w_i$ and
$$
 A_{i+1}=A_i J U_{\ell_i}(z_i),\quad
 X_i=W\,\mathcal B^r C^n D_{17}^{u-w_i}D_{37}^{w_i-i},
 \quad N_i=f_{X_i},\quad M_i=H_iN_i .
$$
The body at level $i$ is $A_i X_i U_{s_i}(q_i)$.
The $W$ in $X_i$ is the local switch. The factors $g_i=D 23^i$.
The same calibration of $u,s_0$ works since the new factors of
$H_0$ are units at 13. The ratios of successive products are unchanged.
All $N_i$, $17^{w_k}$ and the local mesh moduli $e_i^*$ (called
$e_i$ in the adjacent compatibility formula) are $\exp(O(t))$.
The $f$ factors use only $2,17,37,61$ and the $g$ factors only
$5,13,23$. In particular the extra common prefix cancels from the
[adjacent compatibility equation](torus-changing-tail.md#adjacent-compatibility-suffices).
Every $S_{*,A_i}$ is zero by the last tag.

To retain the [two-endpoint congruence](torus-changing-tail.md#keeping-the-physical-congruence-at-all-depths),
write $U$ for the part after the local $W$. Prescribe
$V_U=13(y/x)g_U\bmod B$ with $(x,y)=(27792,26071)$
or $(193,181)$ respectively. Since
$$
 V=H_i F V_U+13\big((g_i+Q_{A_i})G+H_i(15210-F)\big)g_U,
$$
this specifies $Q_{A_i}\bmod B$. The coefficients of the unknowns
are units there. Thus $q$ is prescribed modulo $B$.
This step only uses $V\bmod K'$.

In addition choose $I\bmod65$ so that
$$
 a\alpha+2c\equiv p/(62Z)\pmod {13},\qquad
 a\alpha+2c\not\equiv0\pmod5 .
$$
This is possible by the conditions on $a,c$.
The [binary reversal estimate](torus-joint-addresses.md#a-binary-reversal-estimate)
applies since $\log B=O(t^{2/5})$ and the reversed modulus is 65.
Fix one such $q$. Impose $b\equiv V\alpha+\chi\bmod D$ in the
parameter $v$. We know $h=65^{1+r+n}23^u$ already, since each inserted $J$
replaces one guard in the ordinary product. The coefficient is a unit, so this gives one class
modulo $D$ in addition to the one modulo $K'$. It guarantees
$V\equiv62Z\bmod13$ and $\gcd(V,D)=1$. Thus both ends of **all**
brackets meet the divisibility test once their physical corrections
modulo $2B$ are made.

For $i<k-1$ take $\ell_i=\lceil C t\rceil$ with a sufficiently large
absolute $C$. Choose one allowed $z_i$ at each step by the old
rule, a single class modulo $e_i^* B$ and high bit one.
This is possible since $2^{\ell_i}>8e_i^*B$. The total log cost
$O(kt)=o(\log p)$ leaves room for the final word. Write
$A=A_{k-1}J$, $H=f_A$, $g=g_A$, $P=P_A$ and $R=H/g$.
Then $R=p^{\rho+o(1)}$. Choose $X=2^\ell$ maximal with
$RX\le p^\tau$, taking $\ell_{k-1}=\ell$. Thus

$$
 X=p^{\tau-\rho+o(1)},\quad H_k=HX,\quad
 g_k=g=p^{\beta+o(1)},\quad H_k/g_k\asymp p^\tau.
$$

Every $s_i$ is positive since $M_i\le p^{\tau+\beta+o(1)}\ll Z$.
The scale choices can all be made before choosing the masks.

## 3. A mesh that moves with the binary mask

The last $z=z_{k-1}$ runs through the high half of $[0,X)$ in
one class modulo $E=e_{k-1}^* B=p^{o(1)}$. For such $z$ the
$k+1$ free-register prescriptions are
$$
 V\equiv 49M_i2^{s_i}+13(g_{\rm full}+Q_{A_i X_i})
 \pmod {13M_i}.
$$
They are compatible by construction. Only the last right hand side
depends on $z$, and it is affine since $Q_{A_k}=Q_A+Hz$.
The simultaneous modulus is $13 M_k17^{w_k}$ by monotonicity
of the valuations. Combine with the class modulo $aK'D$ from §2.
The gcd is exactly 13 and the readings there agree. Therefore
the allowed $V$ have step

$$
 \mathcal L=aK'D M_k17^{w_k}
 =p^{1/2-\delta+\tau+2\beta+o(1)} .
$$

On the indicated progression the class modulo $\mathcal L$
has an affine representative $V_*(z)=u_0+u_1(z-z_0)/E$.
Indeed solve once at $z_0$ and once for the change after a step
of $E$, then add multiples of that change. The class only matters
modulo $\mathcal L$. Every such $V$ in $[54Z,57Z]$ determines
legal $q_i$ by the [suffix bounds](torus-changing-tail.md#controlling-the-simultaneous-mesh).

With $j=X-1-\operatorname{rev}_\ell(z)$ (a local index), put
$$
 y_\theta(j)=\frac PH+\frac{j+\theta}{RX},\quad
 f_\theta(j)=\frac{p}{\mathcal L(2c+a y_\theta(j))},\quad
 \Delta=\frac{Z}{\mathcal L RX}=p^{-\eta+o(1)},\quad
 \eta=2\tau-2\delta+2\beta .
$$

These slopes lie strictly inside $(.50,.53)$ for $0\le\theta\le1$.
The original high ten tags and the bound $0\le P_Y\le f_Y-g_Y$
give this even over the whole continuous range $0\le j\le X-1$.
The absolute derivative of $f_\theta$ in $\theta$ is comparable
to $\Delta$. For each $j$ the interval in $V$ has length *less*
than a mesh step eventually, even using all $0<\theta<1$.
This is why counting one prefix at a time stops too soon.

Fix a real interval $J_0\subset(0,1)$ of length $w=p^{-o(1)}$
and midpoint $\theta$. Write $\|\cdot\|$ for distance to the
nearest integer. For a sufficiently small constant $c_1>0$,
$$
 \| f_\theta(j)-V_*(z)/\mathcal L\|<\omega,\qquad
 \omega=c_1 w\Delta                                            \tag{1}
$$
suffices for a solution with
$\theta_k(b/V)=(H_k b/V-P_{A_k})/g_k\in J_0$.
This follows by continuity and strict monotonicity as the angular
variable varies. Real calibration gives $54Z<V<57Z$ for the
resulting point. Distinct $j$ yield disjoint angular intervals.

## 4. Cancellation with reversed digits

For $f=f_\theta$ the second derivative is positive decreasing and
$$
 X^2 f''(x)\asymp\Lambda=\frac{Z}{\mathcal L R^2}
 =p^{\lambda+o(1)},\qquad
 \lambda=2\delta-\tau-2\beta-2\rho .
$$
This follows by differentiating the reciprocal twice, since $a,c$
are comparable. Take $\epsilon=.001\delta$. The strict inequalities
used below are
$$
 \lambda>0,\qquad
 4\eta<\lambda+\eta=\tau-2\rho,\qquad
 \lambda+\eta+\epsilon<\tau-\rho .                             \tag{2}
$$

Let $\mathrm e(x)=\exp(2\pi i x)$. For integers
$1\le h\le p^{\eta+\epsilon}$ and arbitrary real $\xi,\zeta$ we claim
$$
 \left|\sum_{0\le j<X}
 \mathrm e\big(h f(j)+\xi j+\zeta\operatorname{rev}_\ell(j)\big)\right|
 \ll X(h\Lambda)^{-1/4}\sqrt{\log X}.                            \tag{3}
$$

Choose dyadic $U\asymp\sqrt{h\Lambda}$, put $Y=X/U$ and split
$j=Yu+v$ with $0\le u<U$, $0\le v<Y$. Reversal and ordinary
linear phases both separate into a function of $u$ and a function
of $v$. Cauchy–Schwarz in $v$ removes its weight. The square is
at most $Y$ times a sum over $u,u'$ of absolute inner sums over $v$
with phases $h(f(Yu+v)-f(Yu'+v))$.

The diagonal contributes $UY$ inside that sum. Off the diagonal
the phase derivative has constant sign, is monotone and has
absolute value comparable to
$h\Lambda Y|u-u'|/X^2\asymp |u-u'|/Y$.
Its upper bound is $O(h\Lambda/X)=o(1)$ by (2).
Thus each inner sum is $O(Y/|u-u'|)$. For the elementary bound,
if adjacent phase increments are monotone with absolute values
between $s$ and $1/2$ and fixed sign, write the summands as
successive differences divided by $\mathrm e(\text{increment})-1$.
Summing by parts costs $O(1/s)$ since the reciprocals lie on a
vertical line with monotone imaginary part of that order.
Summing the harmonic series now gives (3).

The sum in (1) at frequency $h$ over the allowed indices has the
same bound. Indeed the phase from the affine representative is
linear in $z=X-1-\operatorname{rev}_\ell(j)$. Expand the restriction
modulo $E$ by characters, with total absolute coefficient sum one.
The high bit of $z$ being one just imposes even $j$, another such filter.

For completeness use a nonnegative smooth bump of height at most
one supported in $(-1,1)$ and of positive integral. Periodize its
rescaling to $(-\omega,\omega)$. Its Fourier coefficients satisfy
$|\widehat b(h)|\ll_A\omega(1+\omega |h|)^{-A}$ by repeated
integration by parts, and $\widehat b(0)\asymp\omega$.
The test statistic is the sum over $X/(2E)+O(1)$ allowed indices.
Frequencies above $p^{\eta+\epsilon}$ contribute
$O_A(X(\omega p^{\eta+\epsilon})^{1-A})=o(X\omega/E)$ for
sufficiently large fixed $A$. By (3), the remaining nonzero
frequencies contribute in absolute value at most
$$
 O\big(X\sqrt{\log X}\,\Lambda^{-1/4}\omega^{1/4}\big)
 =o(X\omega/E)
$$
by the middle inequality of (2). In the first bound we summed
$h^{-1/4}(1+\omega h)^{-A}$, which is $O(\omega^{-3/4})$.
Thus (1) holds on at least a constant times
$$
 X\omega/E=p^{\tau-\rho-\eta+o(1)}>p^{.84\delta}
$$
distinct indices, uniformly in the placement of $J_0$.
All resulting partners are primitive since their gcd divides $p$
and $V<p$. Partners for different left ports are disjoint since
$a$ is determined modulo $2V$ and $0<a<2V$.

## 5. Physical corrections and the size of the quotient

Use $J_0=(.40,.50)$. For each partner, complete the ordinary
congruence modulo $2B$ at each depth independently using the
[neutral step and later wrapped pairs](torus-changing-tail.md#keeping-the-physical-congruence-at-all-depths).
Every change acquires the prefix multiplier $g_i$ which is a unit
modulo $K'$. The step $-26g_{\rm full}/65$ is a unit modulo 189,
and the geometric coefficient test modulo 1597 still has readings
300 or 53. The corrections use $O(\log^2 K')=o(r)$ pairs.
The additional fourteen counter changes apply only in the
compensated version. These operations leave the first cut
untouched and retain $V$. The initial tagged singleton ensures
strong boards as in the bridge.

In the coordinates $\theta_i(y)=(H_i y-P_{A_i})/g_i$ the
[twenty-bit identity](torus-changing-tail.md#a-fixed-open-gap-after-reversing-twenty-bits)
is unchanged. In fact
$$
 \theta_i(y)=\frac{113+
  23(P_{U_{\ell_i}(z_i)}+\theta_{i+1}(y))/2^{\ell_i}}{296}.
$$
For $0\le\theta_{i+1}\le1$ this puts
$F\theta_i-53711-193\cdot268$ between 66.66 and 66.68.
The ordinal defect in these coordinates is uniformly
$O(p^\tau g_{\rm full}\log(p)/Z)=o(1)$, since
$g_{\rm full}=p^{\beta+o(1)}$. The two physical local slopes
are in $(.21,.22)$ and $(.65,.67)$. At the geometric marks
the residual after subtracting $53711+193j'$ is in
$[0,65]+o(1)$, by the identical continuation. This gives the
strict nested location. The last gap from either endpoint is
bounded above and below by positive constants in local coordinates.
Multiplying by $Vg_k/H_k\asymp p^{1/2-\delta/8}$ proves the
two-sided magnitude estimate. Both endpoints have nonzero errors
despite $D$ dividing each one.

## 6. Centering on a physical slope

Remove the requirement that the **last** bracket straddle the target.
All preceding brackets still do. At depth $k$ fix the local raw bit
and $\lfloor r/2\rfloor$ following wrapped bits arbitrarily.
Let $\sigma$ be $P/f$ of that fixed local word.
For the selected final endpoint $b'$ after the corrections,
$$
 \theta_k(b'/V)=\sigma+O((65/L)^{\lfloor r/2\rfloor})
 +O(p^\tau g_{\rm full}\log(p)/Z)=\sigma+o(e^{-2t}).
$$
Indeed the remaining slope can vary by at most the product
of the preceding $g/f$ factors, and enough sites are still free.
The endpoint still lies inside the penultimate gap, with
$D\mid e=(b'-b)/(2B)$. For any $|\kappa|\le .1$ choose $J_0$
of width $e^{-t}$ about $\sigma-\kappa$. The same proof supplies
at least $p^{.84\delta}$ partners with
$$
 \left|\frac{2B H_k e}{Vg_k}-\kappa\right|<e^{-t}.
$$
Thus positive and negative neighborhoods can be selected, or an
interval centered at zero. The partners can vary with the request.
At $\kappa=0$ this saves the extra factor $e^{-t}$ over the first
bound. No fixed sign is imposed by this interval.

The remaining scale is explicit. On an actual selected word the
test $|e|<D$ is equivalent to
$$
 \left|\theta_k(b'/V)-\theta_k(b/V)\right|
 <\frac{2BD H_k}{Vg_k}=p^{-1/2+17\delta/128+o(1)} .
$$
Since $D\mid e$, this test is equivalent to $e=0$.
At that scale the unknown continuation of the local word matters
and the estimate (3) no longer pays for the required frequencies.
Even replacing the physical angle by a known center, the count
$X\omega/E$ for this one frozen earlier prefix would tend to zero
at that width. Repeating the divisibility at more levels does
not multiply the modulus on the selected endpoint.

## 7. All the later lifts at the very same V

There is a second version of §§1–6. Use $\beta=\delta/1024$
and the corresponding $d,D$ and quotient exponent
$1/2-\delta/8-\beta$. For any $0\le s\le d$ keep the first $s$
binary switches of $A_0$ and replace the following $d-s$ switches
by the [compact 65-letter alphabet](torus-full-digits.md#compact-alphabet).
For $s=0$ replace the entire string including its raw site.
Prescribe all $d$ choices. Keep $U_1(1)$ after this string.

The proof goes through with $f_0=976\cdot2^{114}$ for a new digit
and with
$$
 \rho=\left(\frac{s}{d}\log_{65}L+
 \frac{d-s}{d}\log_{65} f_0-1\right)\beta .
$$
The single raw factor $F/L$ when $s>0$ only costs a constant.
Now $.0022\delta<\rho<.0192\delta$ uniformly, sufficient for
(2), $\rho>\epsilon$ and $\tau-\rho-\eta>.84\delta$.
All factors needed to calculate $Q_{A_0}$ and $H_0$ remain fixed
over the choices. The untagged last singleton still gives
$S_{*,A_0}=0$, and (A) holds as before.

For each constructed partner, at **each level**, allow the
$d$ switch letters of $A_0$ to vary, with the same value of $s$ and
the same initial singletons. The exact integer $V$ stays fixed.
The local ordinary congruences can be restored on either branch
for every such string, since the change to the local switch
and the corrections use only the earlier $g,f,Q$ and terminal
$S_*$, which are unchanged. For each branch the resulting support
of $e\bmod D$ has exactly
$$
                         2^s65^{d-s}
$$
classes. In fact two different binary prefixes first differing
at site $i<s$ have slope differences of valuation $i$ at both
5 and 13, by the unit changes 111168 and 222336.
For a first difference at a later digit $i$, the change in $\alpha$
is $65^i$ times a unit multiple of the digit difference modulo
$65^{i+1}$, as in [full support](torus-full-digits.md#full-support-at-fixed-v).
The offset vanishes by the two-factor lemma, and the slope
term retains its order since $V$ is a unit. This proves every
lift is realized in the final $d-s$ digits.
Translation by $-b$ and division by $2B$ preserve the number
of classes. In particular **all** residue pairs are present for
$s=0$. Only the original selected string gives residue zero
among these strings, and only that string was required to have
the real angular placement. The other choices need not bracket
the target.

This separates two distinct issues. A common free register can
support every local residue and even the centered small interval
of §6 for the selected residue. We still need a zero of the
integer quotient within that residue.

## 8. Exact zeros and a sharp one-unit miss

**FINITE-EXACT.** In the examples here the prime is selected by
search. The only objects measured are the certified registers and
their compositions. In particular no metagraph node's tilings
are enumerated to obtain its path total.

Use the two-switch squares A and B of the
[earlier exact examples](torus-exterior-hits.md). Write $Y_{ij}$
for their entire right bodies, without the attachment. Prepend
$$
 R=U_{76}(z)\ W_{\omega_1}
   \mathcal B_{\omega_2}\cdots\mathcal B_{\omega_l}
   (C^+)^l U_1(1)
$$
with $C^+$ the fully tagged 65 core. This finite test deliberately
retains the extra full cores. The modulus for the **whole** prefix
is $D=65^{2l}$. Since $g_R=D$ and $S_{*,R}=0$, the four new ports
have one common $V$, and
$$
 b'_{ij}-b'_{01}=D\big(b^{\rm old}_{ij}-b^{\rm old}_{01}\big).
$$
This uses equality of both the old free register and the ordinary
body factor, and works at any length. It preserves the position
strictly between the first two geometric 576 marks. Take $b=b'_{01}$.
The signed errors for all corners are divisible by $D$ for
$B=7m$ in A and $B=189m$ in B. The joined outputs use the same
error for $p$ and $7p$. Each instance has $b\equiv1\bmod189m$,
$V\equiv1\bmod7m$, $V\equiv2\bmod27$ and left address
$23\bmod3^8$.

| Original square | $\omega$ | $z$ | $2l$ | Exact prime outputs |
|---|---|---:|---:|---|
| A | 10110 | 38003784506168357267134 | 10 | 284 digits, $23\bmod1597^2$ |
| A | 1011010 | 38254243306459624085182 | 14 | two of 302 digits, both $383\bmod864$ |
| B | 1011 | 38381833163542431939262 | 8 | 359 digits, $1113961\bmod1597^2$ |

The two 302-digit prime outputs differ by the swap
$42(2h+6v)Q^7(4V-b)$ using the left seed $(h,v)$ and eight-block
return factor $Q$. For reproducibility, the search for $z$ first
sets its initial ten bits and its high bit. Then $V$ is affine in
$z$ with invertible slope $13g_{\rm rest}$ modulo $189m$.
On the resulting progression retain $b\equiv1\bmod189m$ and
primitivity, then search left words. The replay only needs the
final masks, left words and certified core registers.

**Sharpness at an actual prime.** Use the last row, write $p_0$
for its exact prime, and keep its left port $(a,c)$ and $V$.
With $B=189m$ and $D=65^8$, the smaller integer
$$
                 p_1=p_0-2aBD
$$
is also a 359-digit prime, in the same class modulo $1597^2$.
Its arithmetic partner is $(b-2BD,V)$, still primitive and in the
same real sector and bridge congruences. Consider all settings of
the four initial binary switches, both interior switches, and
the 28 independent neutral letters of B. This gives $2^{34}$
settings with the same $V$. Every neutral change translates the
first register by $-26\cdot65^{37}$, since all 38 ordinary
factors equal 65 and a single neutral change adds two to $E_*$
before multiplication by the other 37 factors. Thus only the
number of high neutral choices matters. The replay tests all
$16\cdot4\cdot29=1856$ resulting cases, with distinct first
registers. Of these exactly four match modulo $2BD$.
Their normalized quotients for $p_1$ are the quotients for $p_0$
plus one. Direct comparison over **all** 1856 readings gives
$$
        \min_{b'} |b'-(b-2BD)|=2BD .
$$
At the four simultaneous residue matches the minimum absolute
error is exactly $D$. This rules out a weak inequality as a
stopping test even at a prime, for this family. It does not
exclude a different realization of $p_1$ or $7p_1$.

## Verification

Run `python3 -B 04-computation/experiments/torus_curved_prefix.py`
with PARI/GP on PATH. The [replay](../04-computation/experiments/torus_curved_prefix.py)
checks strict exponent inequalities using integer powers, the
reciprocal interval test in a finite scaled model, the failure
with one tail factor, two-prime support and the exact physical
examples. It builds and validates all five prime certificates,
including the input labels. The
[output](../04-computation/experiments/torus_curved_prefix.txt)
contains all five prime integers and the quotients.
The scaled model tests the inner sufficient interval against
direct comparisons. The asymptotic cancellation proof uses the
inequalities in §4 independently of this model.
