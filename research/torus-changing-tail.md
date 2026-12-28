# Nested twelve-flip brackets at one exact free register

**PROVED with FINITE-EXACT inputs.** A six-vertex tagged letter
starts a new exterior. A compensating binary word changes the
ordinary slope and the congruence class of the tail. Each new
bracket lies in a gap in the preceding
[576-subdivision grid](torus-port-bridge.md). Every depth keeps
the same **integer** free register $V$.

**OPEN.** The endpoints still straddle the prescribed height
strictly. This gives no common zero of the two join errors.

## Quantifiers

Use the constants of [the moving root](torus-port-bridge.md#fixing-the-moving-root-first).
For every sufficiently large prime $p$, every $8\le j\le c_0\log p$
and any ternary address extending $23\bmod27$, one word and more
than $p^{.629}$ primitive paired left ports $(a,c)$ work below.
We use the $42D$ swap and square lift unaltered. Write

$$
 Z\in[100p^{1/2+\delta},200p^{1/2+\delta})\text{ dyadic},\quad
 m=1597^2,\quad K=189m,\quad
 K'=189\cdot1597^{\lfloor(\log p)^{1/5}\rfloor},\quad B'=K'/27.
$$

Each left port has at least $p^{\delta-o(1)}$ distinct arithmetic
partners $(b,V)$, disjoint across left ports.

* $ab+2cV=p$, $\gcd(b,V)=1$, $b\equiv V\equiv1\bmod m$,
  $b\equiv1\bmod27$ and $b+4V\equiv5\bmod7$.
  They satisfy the [seven-input Fano theorem](torus-vector-fano.md),
  including $54Z<V<57Z$, $V\equiv62Z\bmod13$ and $.50<b/V<.53$.
* At each depth $0\le i\le k=\lfloor t/\log t\rfloor$,
  $t=\sqrt{\log p}$, there are paired physical strong right ports
  $(b_i^-,V),(b_i^+,V)$ with $b_i^-<b<b_i^+$, both first registers
  congruent to $b\bmod 2B'$. Each pair uses the same mark and at
  most twelve arc flips within each lane. Orders may change
  between depths.
* For $i<k$, the entire next closed interval lies in one open gap between
  consecutive points of $b_i^-+j'(b_i^+-b_i^-)/576$,
  $j'\in\mathbb Z$. No tagged middle replacement with the
  preceding exterior fixed can attain it under the same two
  register constraints.
* Initial errors are $O(p^{1/2+\delta/2})$ in the first register,
  final errors $p^{1/2+o(1)}$. Joined heights are $p+2aB'e$
  and $7p+14aB'e$ with a common $e=(b_i^\pm-b)/(2B')$.
  Thus final relative error is $p^{-\delta+o(1)}$. The precision
  exponent $1/5$ is smaller than in the one-level proof, still
  growing and eventually including $1597^2$.

## The new letter

Use the [ordinal selector data](torus-port-bridge.md#a-switch-that-fixes-the-free-register)
$(g,f,P,Q_*,S_*,T_*,E_*)$ and suppress stars on $Q$.
Use $F=249856$, $G=65$, $L=999424$, $R=30420$, raw $W_0,W_1$,
wrapped $B_0,B_1$, and neutral $C$ letters as there.
Write $D_{17},D_{37}$ for fully tagged $(g,f)=(23,272),(23,296)$
guards and $U_l(z)$ for $l$ singletons with $Q=z$, so
$P=2^l-1-\operatorname{rev}_l(z)$. The extra letter $J$ is

$$
 \text{outmasks }(6,60,56,49,33,1),\qquad
 \text{tag mask }56,\qquad (g,f,P,Q)=(23,296,113,86).
$$

This is the 110001111111111 core of the
[156-letter certificate](../04-computation/experiments/chan_pak_primitive_port_growth.py).
The replay checks the marked cover readings directly.
Require $37\nmid a$ on the left in addition to $17,61\nmid a$.
The same neutral sieve applies since $v$ is also a unit at 37 and
$1/17+1/61+1/37<1/4$.

## The exterior recursion

Write $t=\sqrt{\log p}$. Take $r,n$ between $t$ and $t+36$ with
$r\equiv0,n\equiv22\bmod36$. At each transition choose $(d,h)$
from $(164,20),(65,8)$. Let $\rho=(37/34)^d2^{-h}$.
Both ratios are 1 modulo 13. Their real values are $1.004478\ldots$
and $.952231\ldots$. From running product 1 choose the larger
when the product is at most 1, the smaller otherwise. All products
lie in $[.952,1.005]$. Let $d_i,h_i$ denote the choices from depth
$i$ to $i+1$ and put $w_i=\sum_{j<i}d_j$.

Start $A_0$ with the same initial singleton prefix as in the
[one-level construction](torus-port-bridge.md#producing-the-exact-second-register),
$f_{A_0}=T=2^{\lfloor(\delta/2)\log_2 p\rfloor}$, first ten
tags the digits of 522, last tag zero. Recursively set
$A_{i+1}=A_i J U_{\ell_i}(z_i)$, with the high bit of $z_i$ one.
The complete underlying word at level $i$ is

$$
 A_i X_i U_{s_i}(q_i),\qquad
 X_i=W\,B^r C^n D_{17}^{u-w_i}D_{37}^{w_i-i}.
$$

Here $W$ is either raw block, and $B,C$ are independently
marked at each site within their two choices. All choices have
the same $g,f,Q$ at that site. Set $N_i=f_{X_i}$, $H_i=f_{A_i}$,
$M_i=H_i N_i$, and $s_{i+1}=s_i-\ell_i-h_i$.
Take $u$ even in $[w_k,w_k+O(1)]$. Choose $u,s_0$ by the
one-level bounded calibration so that $M_0 2^{s_0}$ is within
$.001Z$ of $Z$ and agrees with $Z\bmod13$. Indeed take $u$ from
the first even integer at least $w_k$ plus a bounded even shift,
using the same irrational rotation and $272^2\equiv1\bmod13$.
The initial product before the suffix is $T\exp(O(t))$.

Each replacement of $d_i$ guards by $J$ and $d_i-1$ guards of
the other type leaves the full $g$ unchanged. Also

$$
 \frac{M_{i+1}2^{s_{i+1}}}{M_i2^{s_i}}=\rho_i,\qquad
 \frac{M_{i+1}}{M_i}
 =2^{\ell_i-d_i}(37/17)^{d_i}.
$$

We take $\ell_i>d_i$. Thus $2,37$ valuations increase, the
17 valuation decreases, and all others remain fixed.

## Adjacent compatibility suffices

Put $D(Y)=Q_Y/g_Y$. It obeys
$D(YU)=D(Y)+(f_Y/g_Y)D(U)$.
Every $g$ is supported on $5,13,23$, coprime to all the $M_i$.
The free register in the body at depth $i$ is

$$
 V_i=49M_i 2^{s_i}+13(g+Q_{A_i X_i})+13 M_i q_i .
$$

Thus we seek one integer in $k+1$ residue classes of moduli
$13M_i$. The first term has the same residue modulo 13 always,
and for neighboring classes it agrees modulo $\gcd(M_i,M_{i+1})$.
Hence compatibility is exactly equality of $Q$ readings modulo
that gcd. By monotonicity of each valuation, compatibility of
neighbors implies compatibility of every pair. Cancel the common
$g$ and remove $A_i$ using $D$. With $D_i=D(X_i)$ and
$E_i=N_i/17^{d_i}$ the resulting equation is

$$
 23 D_i\equiv86+296(z_i+2^{\ell_i}D_{i+1})\pmod{E_i}.       \tag{1}
$$

This is solvable in the single residue class

$$
 z_i\equiv (23D_i-86)/296-2^{\ell_i}D_{i+1}
 \pmod{e_i},\qquad e_i=E_i/\gcd(E_i,296).
$$

Indeed for $i=0$ the gcd is 8 and later it is 296.
The denominators in $D_i$ are units throughout. With
$\Sigma_s(x)=\sum_{j<s}x^j$ we have

$$
 D_i=234+\frac FG\left[
  \frac RG\Sigma_r(L/G)+(L/G)^r\frac{570}G\Sigma_n(976/G)
 \right].
$$

The expression is $234\bmod 2^{12}$, and $23\cdot234-86$
vanishes modulo eight. Modulo 37 the two ratios $L/G,976/G$
are 31 and 19. Neither is one, so blocks of length 36 contribute
zero to their sums. The choices of $r,n$ give
$23D_i-86=0\bmod37$. Division in (1) is therefore legitimate
after cancelling the required factors.

## Keeping the physical congruence at all depths

Use the repaired raw twelve-flip difference $104284$.
For physical brackets write $B'=K'/27$. The arithmetic targets
retain their modulo 27 requirement. The physical bracket agreement
has modulus $2B'$ for the raw switch. A compensated variant below
has modulus $2K'$.

Fix a left port. In the parametrization $(b_0-2c v,V_0+a v)$
of $ab+2cV=p$, take any one lift to $v\bmod K'$ of the
original class modulo $K$ from [the bridge](torus-port-bridge.md).
This specifies $V\bmod aK'$ and $b\bmod K'$ in advance.
Use $U$ for the part after $W$ at level $i$. The full free
register obeys

$$
 V=H_i F V_U+
 13\big((g_{A_i}+Q_{A_i})G+H_i(15210-F)\big)g_U .
$$

As $S_{*,A_i}=0$ by the last untagged singleton, the first-register change under the raw switch is
$g_{A_i}(111168 V_U-13\cdot104284g_U)$. In particular
$E_*(W_0)=50390$, using $T_*(U_8(15))=1$ for its initially
untagged bit. Take $(x,y)=(27792,26071)$ and set
$V_U\equiv13(y/x)g_U\bmod B'$. This is legitimate since
$x$ is coprime to $B'$. It determines $Q_{A_i}\bmod B'$,
as $13Gg_U$ and $H_i F$ are units. All the products used here
are independent of the still unchosen binary suffix.

At depth zero this leaves $\gg T/K'$ choices of prefix by reversing
the complementary bits. At later depths

$$
 Q_{A_{i+1}}=23Q_{A_i}+H_i(86+296z_i).
$$

The new equation specifies $z_i\bmod B'$, independently of (1)
because $e_i$ has prime support in $2,17,37,61$.
Take $\ell_i$ large enough that $2^{\ell_i}\ge 8e_i K'$.
Requiring the high bit one still leaves
$\gg 2^{\ell_i}/(e_i K')$ choices, uniformly for every earlier
choice.

After obtaining a common $V$, choose $q_i$ accordingly, then
correct the first register independently within each word.
The geometric translations of the bridge apply with every change
multiplied by the additional prefix factor $g_{A_i}=23^i$.
In detail, the neutral step $-26g/65$ is a unit modulo 189.
Set the counter in the middle third of its range to achieve the
desired lower residue there. The leading congruence ensures the
same upper residue modulo seven. The coefficient
$(L-G)V_U+13(G+R-L)g_U$ is a unit modulo 1597, since

$$
 (L-G)y+(G+R-L)x\equiv300\bmod1597.
$$

Removing any initial wrapped switches divides this expression
by $L$, also a unit. Use a row of adjacent pairs of wrapped
switches to set the remaining power of 1597 and retain 189.
The required length is $O(\log^2 K')=O(t^{4/5})=o(r)$.
These corrections are common to both branches and preserve $V$.
Oddness supplies the factor two. The twelve-flip labelling
acts at the raw site alone. The initial tagged singleton is unchanged,
so both right boards and their sevenfold copies are strong. As in
the physical Fano trees of the bridge,
the neutral reserve allows $\gg t$ levels at the fixed square modulus.

**Compensated choice.** In a separate construction at each depth
decrease the neutral counter by 14 on the upper branch. This replaces
$104284$ by $104256$ in the raw difference.
Equivalently the upper first register increases by
$364g_{A_i}g_U$. Use $(x,y)=(193,181)$ and replace $B'$ by
$K'$ throughout the congruence argument. The residue 300 becomes
53 and the labelling cost becomes at most $12+14\cdot3=54$.
The middle-third reserve absorbs the adjustment.

## A fixed open gap after reversing twenty bits

The slope coordinate after the prefix is
$\theta_i(y')=(H_i y'-P_{A_i})/g_{A_i}$. For any real $y'$,

$$
 \theta_i(y')=\frac1{296}\left(113+
      23\frac{P_{U_{\ell_i}(z_i)}+\theta_{i+1}(y')}{2^{\ell_i}}\right).
$$

The low twenty bits of $z_i$ are forced by (1). Indeed
$D_i\equiv234+(F/G)R/(1-L/G)=116917398/999359$
modulo $2^{12+14r}$, by the formula above and $\nu_2(L)=14$.
For large $p$, $2^{20}\mid e_i$ and $\ell_i>20$.
Therefore $z_i\equiv190814\bmod2^{20}$. Reversing these bits
to the top of $P_{U_{\ell_i}(z_i)}$ yields, whenever
$0\le\theta_{i+1}(y')\le1$,

$$
 66.66 < F\theta_i(y')-53711-193\cdot268 < 66.68.             \tag{2}
$$

These strict rational bounds need only the twenty bits, with
all lower bits free. In particular $\theta_i(y')\in(.40,.50)$.

Use the ordinal slope estimate of the bridge, uniformly over these
words of length $O(\log p)$ with full $g=\exp(O(t))$ and full
$f\asymp Z$. In local coordinates its error is
$O(H_i\log(p)g/(g_{A_i} Z))=o(1)$, using $H_i\le p^{\delta+o(1)}$
as ensured below. The two physical endpoints at each depth satisfy

$$
 F\theta_i(b_i^\pm/V)=P_{W_\pm}+G P_U/f_U+o(1).
$$

For the compensated version, changing the neutral counter leaves
$P_U/f_U$ unchanged. The normalized heights are in $(.21,.22)$
and $(.65,.67)$ respectively. Thus the intervening points at
subdivision index $j'$ have readings
$53711+193j'+G P_U/f_U+o(1)$ on multiplying by $F$.
Since $0\le G P_U/f_U\le65$, (2) is strictly between subdivisions
268 and 269. Take the arithmetic target $y'=b/V$ with
$\theta_k(y')\in(.4,.5)$. The relation above implies all the
strict bracket inequalities and locations, including for the next
physical endpoints.

The fixed-exterior argument also extends. A tagged middle replacement
preserving $V$ has $f$ bounded by $62F/49$ and must have $f=F$
since $V_U/g_U\to\infty$. The difference equation then gives
$H_i\mid(g_{A_i}+Q_{A_i})(g_{\rm new}-G)$. The multiplier is
odd by the initial tagged singleton. Since $T\mid H_i$ tends to
infinity, $g_{\rm new}=G$, then $Q_{\rm new}=15210$.
Preserving the physical congruence modulo the growing power of
1597 forces
$y\Delta P=x\Delta(E_*+S_*)$ exactly, as in the bridge, since
$S_{*,A_i}=0$ and the wrapped tail starts tagged. The changes in the middle block
are bounded and $g_{A_i},g_U$ are units there. Hence the raw
fixed-exterior grid has four subdivisions, a subset of the 576
geometric subdivisions proved empty at (2). In the compensated
case the primitive direction $(193,181)$ gives the 576 grid
relative to the adjusted endpoints. Here a middle replacement
is measured with the lower exterior fixed.

## Controlling the simultaneous mesh

Here are details ensuring the previous choices can all be made.
For $k\le t$ there is an absolute $C$ independent of $k$
such that $\log N_i$, $\log(8e_i K')$, $\log(17^{w_k})$
and $\log(13K')$ are at most $Ct$ eventually. Indeed $u\le
164t+O(1)$ and $r,n=t+O(1)$. Enlarge $C$ so their sum for
any choice of the indices is at most $Ct$ as well.

Take a common $\ell_i=\ell$ maximal with
$H_k=T(296\cdot 2^\ell)^k\le p^\delta\exp(-2Ct)$.
Then $\ell\log 2\sim(\delta/2)t\log t$, ensuring all length
requirements and $H_k=p^{\delta-o(1)}$. Every $s_i$ is positive
since $H_iN_i\le p^{\delta+o(1)}$ and $M_i 2^{s_i}\asymp Z$.

For fixed prefixes, the final angular interval
$.40<\theta_k(b/V)<.50$ determines a $V$ interval of length
$\asymp Z g_{A_k}/H_k$ in $(54Z,57Z)$, by $V=p/(a(b/V)+2c)$
and the left calibration. For each $i$ the available binary
suffixes cover this interval up to their mesh $13M_i$. Indeed
$49M_i2^{s_i}+13M_i<54Z$ and $62M_i2^{s_i}-13M_i>57Z$
by the real scale bounds and the $\rho_i$ products.
The prescribed residue classes for $V$ have combined modulus

$$
 13\operatorname{lcm}(M_0,\ldots,M_k)=13M_k17^{w_k}.
$$

It is coprime to $aK'$ because its prime factors lie in
$2,13,17,37,61$. Adding the target class modulo $aK'$ still
leaves many choices. The ratio of interval length to mesh is
bounded below by a positive constant times

$$
 \frac{p^{2\delta} g_{A_k}}{13 H_k^2 N_k17^{w_k}K'}
 \ \ge\ \exp(3Ct)
$$

for large $p$. The resulting suffixes have the required residues
and leave $V$ odd. The slope interval lies within $(.50,.53)$
and $V\equiv62Z\bmod13$. Primitivity and disjointness across
left ports follow just as in the one-level proof.

Finally distinct prefix choices yield disjoint final angular
intervals. A first difference in $A_0$ has distinct integer $P$
and continuation in $(0,1)$. At a first difference in $z_i$ the
reversed $P$ values differ by at least one and the remaining
normalized coordinate is again in $(0,1)$. Since $\log e_i\le Ct$,
we have $\sum_i\log e_i=O(t^2/\log t)=o(\log p)$
and the number of distinct choices is

$$
 \gg\frac{T}{K'}\prod_{i<k}\frac{2^\ell}{8e_i K'}
   = p^{\delta-o(1)}.
$$

Alternatively $k=\lfloor\eta t\rfloor$ with any sufficiently
small fixed $\eta>0$ gives $\ell\log2\sim\delta t/(2\eta)$
and at least $p^{\delta-C\eta-o(1)}$ choices by the same bounds.
At either depth the final height errors
are $\asymp Zg_{A_k}/H_k=p^{1/2+o(1)}$, so the simultaneous mesh
limits further iteration of the same argument. Indeed adjacent levels
have exact width ratio in the slope variable of
$23/(296\cdot2^\ell)$ for their full $0<\theta<1$ intervals.
Each factor buys a narrower real interval but raises the required
modulus. An interval shorter than a residue spacing may still contain
a point, and the elementary length argument no longer guarantees it.

The [replay](../04-computation/experiments/torus_changing_tail.py)
checks the marked incidences, scale factors, residues, strict
angular gap and adjacent CRT arithmetic. No tilings are enumerated.
Run from the repository root with Python 3.

    python3 -B 04-computation/experiments/torus_changing_tail.py

See the [expected output](../04-computation/experiments/torus_changing_tail.txt).
