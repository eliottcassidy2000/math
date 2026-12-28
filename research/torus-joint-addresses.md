# Prescribing the common error at every nested depth

**PROVED with FINITE-EXACT inputs.** The same integer $V$ supports
a selected physical word at **every** depth of the
[nested construction](torus-changing-tail.md), with the two
[prime-power addresses](torus-saturated-errors.md) synchronized.
Even after specifying the initial switch bits one can prescribe
the entire vector of error residues across depths.

**OPEN.** Every selected endpoint here has strictly nonzero
error. Repeating divisibility on different errors does not multiply
the modulus of any one error.

## Statement

Use the [moving-root bridge](torus-port-bridge.md), in particular
its $\delta,c_0$, scale $Z$, initial $T$, normalized left address,
and arithmetic conditions on $(a,c),(b,V)$. For every sufficiently
large prime $p$ and any prescribed left address extending 23 modulo
27 through $8\le j\le c_0\log p$, put

$$
 N=\log p,\quad 1\le k\le\sqrt{\eta N/\log N},\quad
 t=\eta N/(k\log N),\quad d=\lfloor t\rfloor,\quad R=65^d
$$

for a sufficiently small absolute $\eta>0$. Take
$K'=189\cdot1597^{\lfloor N^{1/5}\rfloor}$ and either
$B=K'/27$ (raw twelve flips) or $B=K'$ (compensated, at most
54 flips). Choose the version before constructing the partners.
For **every** level $0\le i\le k$ prescribe independently

* a binary word $\omega_i$ of length $d$, starting at the raw
  switch and continuing through $d-1$ wrapped sites,
* any residue $\xi_i\bmod R$.

There are more than $p^{.629}$ primitive paired left ports
after the common return, each with at least $p^{\delta-o(1)}$
primitive arithmetic partners. For each such partner there are
nested physical brackets on **one exact** $V$ as in the nested
construction, with the same gap between marks 268 and 269 at
every transition. In each bracket choose the endpoint $b'_i$
indicated by $\omega_i$, using that word at its first $d$ sites.
Then simultaneously

$$
 e_i=\frac{b'_i-b}{2B}\in\mathbb Z,\qquad
 e_i\equiv \xi_i\pmod R,\qquad i=0,\ldots,k .
$$

Each selected physical join has outputs $p+2aB e_i$ and
$7p+14aB e_i$. In particular all the $\xi_i$ may be zero.
The partner is chosen **after** all these prescriptions.
This makes no assertion of arbitrary residues at a previously
fixed partner. The other endpoint in each bracket need only
match $b$ modulo $2B$.

## A binary reversal estimate

For odd $m,n$ with $3\nmid n$ and $L=\lceil\log_2(2mn)\rceil$,
take $s\ge C L\log(2L)$ independent fair bits and let $x$ be their
integer reading. Uniformly in $u,v$, the number of words with

$$
 x\equiv u\pmod m,\qquad \operatorname{rev}_s(x)\equiv v\pmod n
$$

is at least $2^s/(2mn)$, for an absolute $C$. This also works with
extra specified bits at the two ends, counting only free consecutive
bits toward $s$, since the resulting powers of two are units.

To prove this, the normalized Fourier coefficient at $h\bmod m$,
$j\bmod n$ has magnitude $\prod_{a<s}|\cos(\pi\phi_a)|$, where

$$
 \phi_a=2^ah/m+2^{s-1-a}j/n .
$$

The two eliminations $2\phi_{a+1}-\phi_a$ and $2\phi_a-\phi_{a+1}$
give $3\cdot 2^ah/m$ and $3\cdot2^{s-2-a}j/n$. For
$E_q(b)=\sum_{a<s-1}\|2^ab/q\|^2$, where the norm denotes distance
to an integer, this implies

$$
 E_m(3h)+E_n(3j)\le18\sum_{a<s}\|\phi_a\|^2 .
$$

Indeed the sum of the two adjacent squared bounds is at most nine
times the sum of the input squares. Since
$|\cos(\pi x)|\le\exp(-2\|x\|^2)$, each coefficient is at most
$\exp(-(E_m(3h)+E_n(3j))/9)$.

For $q=m$ or $n$, divide the first $s-1$ orbit positions into
$r_*=\lfloor(s-1)/L\rfloor$ full blocks of length $L$, ignoring
any leftover positions. Hölder across blocks, using the permutation
$b\mapsto 2^Lb\bmod q$, gives

$$
 \sum_{b=1}^{q-1}e^{-E_q(b)/9}
 \le \sum_{b=1}^{q-1}
     \exp\left(-\frac{r_*}{9}\sum_{a<L}\|2^ab/q\|^2\right)
 \le 2\big((1+e^{-r_*/144})^{L-1}-1\big).
$$

Indeed the first $L$ binary digits of $b/q$ are distinct as $b$
varies and neither constant word occurs. Each change of digit costs
at least $1/16$ in the inner sum since the shifted fraction starts
with 01 or 10. Counting words by their changes gives the last bound.
It can be made uniformly less than $1/100$ by taking $C$ large.
Multiplication by three has multiplicity at most three in the first
coordinate and is invertible in the second. The at most two nonzero
frequencies with $3h=3j=0$ in the respective rings have magnitude
$2^{-s}$ directly. The sum of all nonconstant magnitudes is less
than $1/2$, proving the estimate by Fourier inversion. If both
moduli are multiples of three, reversal modulo three is determined
by the forward reading modulo three and the assertion fails.

## Prescribing the whole vector

We use the [exterior recursion](torus-changing-tail.md#the-exterior-recursion)
with $t$ as above. In its notation $r,n_{\rm neutral}\in[t,t+36]$
are the two run lengths with residues $0,22\bmod36$ respectively.
The scale changes, guards, $A_i$, $H_i=f_{A_i}$, $g_i=g_{A_i}=23^i$,
$X_i,N_i=f_{X_i}$ and $M_i=H_iN_i$ are unchanged. We write
$P_i=P_{A_i}$. Take a left port with the original sieve excluding
$13,17,37,61$ from $a$.

**Fix the arithmetic residues first.** Write
$(b,V)=(b_0-2cv,V_0+av)$ for $ab+2cV=p$. As before, take
one lift of the bridge class of $v$ modulo $K'$.
Also fix $v\bmod R$ with $V\equiv62Z\bmod13$ and $5\nmid V$.
Indeed $13\nmid a$ and if $5\mid a$, the equation forces
$5\nmid V$. Otherwise one class modulo five is forbidden.
Thus the following local slopes are determined in advance:

$$
 y_i=(b+2B\xi_i)/V\pmod R.
$$

Let $\beta_i$ be $P/f$ of the $d$ switches in $\omega_i$ alone.
Write $S_i$ for the prefix $A_i$ followed by those switches.
The remaining suffix has ordinary factor divisible by $R$
because it retains all $n_{\rm neutral}$ neutral sites. It begins
with a wrapped switch. Also $R\mid g_{S_i}$, and $f_{S_i}$ is a
unit modulo $R$. Therefore the
[ordinal congruence](torus-saturated-errors.md#1-the-shared-binary-address)
gives
$$
 b'_i/V\equiv P_{S_i}/f_{S_i}
          =(P_i+g_i\beta_i)/H_i\pmod R.
$$
It suffices to make this last slope equal to $y_i$.

**Choose the prefixes.** At level zero prescribe
$P_0\equiv T y_0-\beta_0\bmod R$. This is a complemented
reverse-bit reading, while the usual required $Q_{A_0}\bmod B$
is a forward reading. Keep the first ten tags fixed and the
last untagged. The reversal estimate leaves $\gg T/(BR)$ choices.

Each transition is $A_{i+1}=A_i J U_\ell(z_i)$ with
$(g,f,P,Q)_J=(23,296,113,86)$. Thus

$$
 P_{i+1}=296\,2^\ell P_i+
             g_i(113\,2^\ell+23 P_{U_\ell(z_i)}).
$$

The new requirement is exactly

$$
 P_{U_\ell(z_i)}\equiv
 \frac{2^\ell}{23}\left(296\frac{H_i y_{i+1}-P_i}{g_i}-113\right)
 -\beta_{i+1}\pmod R .                                      \tag{1}
$$

The left side is $2^\ell-1-\operatorname{rev}_\ell(z_i)$.
In the forward direction the
[adjacent compatibility](torus-changing-tail.md#adjacent-compatibility-suffices)
and the [two-endpoint congruence](torus-changing-tail.md#keeping-the-physical-congruence-at-all-depths)
prescribe one class of $z_i\bmod e_i^* B$, where $e_i^*$ denotes
the **mesh modulus** called $e_i$ in the adjacent compatibility
equation of that note. Fix the low $\nu_2(e_i^*)$ bits in this
class and the high bit one. Apply the estimate to the remaining
bits with the odd part of $e_i^* B$ and with $R$. This leaves
$\gg 2^\ell/(e_i^* B R)$ choices for every earlier prefix.
In particular the low twenty bits determining the strict gap
are undisturbed.

After the common $V$ is chosen, the physical corrections to
$b'\bmod 2B$ work beyond the prescribed word. Indeed we need
more than $O(\log^2 K')=O(N^{2/5})$ available wrapped sites.
For this purpose **increase $r$** by $36\lceil t^{9/10}/36\rceil$
from its initial value above. This preserves its class modulo 36,
all bounds $\log N_i=O(t)$, and the first twenty forced bits.
The spare wrapped positions now suffice since
$t\ge\sqrt{\eta N/\log N}$. The neutral reserve is unaffected.
Neither the compensating fourteen edits nor the common correction
pairs change (1). Hence $b'_i-b\equiv2B\xi_i\bmod R$, which gives
the asserted error residues since $2B$ is a unit modulo $R$.

## Size and remaining obstruction

For clarity the estimates are uniform even when $k$ grows.
Here $k\le t$, $t=o(N)$, and the initial number of calibration
guards is $O(k+1)$. Choose an absolute $C_0$ large enough to
bound
$$
 \log N_i+\log(17^{w_k})+\log(13K'R)+\log(8e_i^* K'R)
 \le C_0 t
$$
for every transition and also with $N_k$ in place of $N_i$.
Use a common maximal $\ell$ with
$H_k=T(296\cdot2^\ell)^k\le p^\delta e^{-2C_0t}$.
Then $\ell\log2\sim\delta N/(2k)$ and
$H_k=p^\delta\exp(-O(t))$ because $k\le t$.
Both in the initial prefix and at each transition the reversal
estimate needs only $O(t\log t)$ free bits. The hidden constants
are uniform for fixed small $\eta$ and can be taken independent of
$\eta$ by taking $p$ sufficiently large, since
$N^{2/5}=o(t^{9/10})$. Thus choosing $\eta$ small gives enough
bits, using $t\log t\le\eta N/k$ and $\nu_2(e_i^*)=O(t)$.

The new target mesh is $aK'R$. It shares exactly a factor 13
with $13M_k17^{w_k}$, the simultaneous suffix mesh. Its reading
there already agrees by construction. The same
[interval-to-mesh computation](torus-changing-tail.md#controlling-the-simultaneous-mesh)
now bounds the number of solutions per prefix sequence from below
by a constant times
$$
 \frac{p^{2\delta}g_k}{13 H_k^2 N_k 17^{w_k}K'R}
 \ge e^{3C_0 t}.
$$
All slope, suffix and primitivity tests in that computation are
unchanged. The disjoint final angular intervals give at least
$$
 \frac{T}{C_1 B R}
 \prod_{i<k}\frac{2^\ell}{C_1 e_i^* B R}
 = p^{\delta-o(1)}
$$
choices for some absolute $C_1$, since $(k+1)t=O(N/\log N)$.
This proves the assertion.

On the selected side $|e_i|\asymp Zg_i/(2BH_i)$ because the
target remains strictly between the two separated endpoint
ranges in local coordinates. In particular for $\xi_i=0$ at
every level, even the last normalized magnitude satisfies
$$
 \log(|e_k|/65^d)=\tfrac12\log p+O(t).
$$
Thus the same-board divisibility can persist through all the
replacements here while the final quotient remains large.
The construction alone gives no zero.

Run `python3 -B 04-computation/experiments/torus_joint_addresses.py`
for the [arithmetic replay](../04-computation/experiments/torus_joint_addresses.py)
and compare its [output](../04-computation/experiments/torus_joint_addresses.txt).
It checks reversal support and obstruction, forward and reverse
residues, nested CRT compatibility, and slope congruences.
It uses formal target registers and no node-tiling enumeration.
