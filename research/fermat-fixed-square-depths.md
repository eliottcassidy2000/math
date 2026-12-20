# The low bits at every depth and a ternary read at 1 and 27

**PROVED.** At the [fixed square counts](fermat-fixed-square-counts.md)
one can transport the two marks through *every* later squaring.
At a fixed low binary precision, the entire resulting sequence is
determined by its first reading. Moving the binary window up with
the depth recovers new information. Alternatively, changing the
second polynomial and working modulo three gives a one-round
primality criterion with **27 joint counter states**, even with
repeated prime factors.

Use \(n\ge3,\ k=2^n,\ P=2^k+1\). For \(p^e\Vert P\) put
\(d_p=v_2(p-1)\). We use \(d_p\ge n+2\) from the
[order of 2](fermat-carry-moment-ranks.md#1-the-block-recursion-and-the-two-lifts).
Write \(r=\omega(P)\). At a composite \(r\ge2\) by the
[one-round argument](fermat-nim-counter.md#one-round-already-detects-something-weaker-than-an-odd-marked-cycle).

## A ternary Pascal digit in one round

Use every residue \(y\), including zero. Set \(x=y^2\bmod P\) and count
\[
 A=\#\{y:x(x-1)=0\},\qquad
 B_v=\#\{y:x(x-1)(x-v^2)=0\}.
\]
Take \(v=27\) or \(v=27/8\). The second choice uses the displacement
after three steps of the affine Collatz rule, since \(u\mapsto(3u+1)/2\)
multiplies \(u+1\) by \(3/2\). No condition on integer itineraries is
assumed. The local nonzero starts for the second polynomial are
\(\pm1,\pm v\). Both choices give exactly the same count.

\[
 \boxed{\qquad -B_v\binom A3\equiv [P\text{ prime}]\pmod3.\qquad}      \tag{1}
\]

**Proof.** The three target differences are units, since
\(27^2-1=2^3\cdot7\cdot13\), \(27^2-8^2=5\cdot7\cdot19\) and
\(p\ge 4k+1\). Locally just one polynomial factor can be divisible
by \(p\). Thus the target at \(p^e\) must equal one of the listed
values modulo the whole prime power. The zero target has
\(z_p=p^{\lfloor e/2\rfloor}\) starts, and each nonzero target has
two. Therefore
\[
                 A=\prod_p(z_p+2),\qquad B_v=\prod_p(z_p+4).
\]
The product polynomial permits *different choices at different
coordinates*. Taking the union of three global solution sets would
lose those mixed choices.

Every \(z_p\) is 1 or \(-1\) modulo three. In the latter case
\(3\mid B_v\). If all are 1, then \(3^r\mid A\). In particular
\(3^r\mid A B_v\) always. At a composite, either \(3\mid B_v\)
or \(9\mid A\). At a prime \((A,B_v)=(3,5)\). Since
\(\binom A3\bmod 3\) is the second ternary digit of \(A\), (1)
follows. Equivalently, expand \((1+T)^A\) modulo three and use
\((1+T)^3=1+T^3\).

For the original half-count array \(H\), one can accumulate
\(A=1+2H(0)+2N_1\), and similarly for \(B_v\) using the new
polynomial. Only \(A\bmod9\) and \(B_v\bmod3\) are needed.
The second count serves a particular purpose. Its vanishing modulo
three detects exactly the presence of \(p\equiv2\bmod3\) with
\(e\equiv2,3\bmod4\). This is where the first count can fail to
receive a factor of three per prime coordinate.

**State bound.** For a stream of arbitrary nested event indicators
\([A]\le [B]\), meaning per-symbol increments \((0,0),(0,1),(1,1)\),
the residue in (1) takes exactly 27 states to compute deterministically
with an output available at any stopping time. All counter pairs in
\(\mathbb Z/9\times\mathbb Z/3\) are reachable, as are all shifts
by a common suffix. A pair of indistinguishable states would give a
translation period of \(-b\lfloor a/3\rfloor\bmod3\) on these pairs.
Taking a first difference in \(b\) shows the first translation must
preserve the block \(\{0,1,2\}\) in \(\mathbb Z/9\), so it is zero.
Then the second translation must also vanish. This lower bound is for
the specified statistic on arbitrary such streams. It does not bound
the cost of recognizing primality on just the arithmetic inputs.

## Why all transported lower bits can coincide

For a unit \(s\), let \(a_s\) count the distinct primes at which \(s\)
is a square. For \(j\ge1\) let \(N_{j,s}\) count half starts
\(1\le y\le(P-1)/2\) with
\[
         x=y^{2^j}\ne0,\qquad x^2=s^{2^{j-1}}x\pmod P.
\]
These are the [original readings](fermat-fixed-square-counts.md)
at \(j=1\). The mark is squared along with the positions. At all depths
\[
        \boxed{1+2N_{j,s}\equiv (1+2^j)^{a_s}\pmod{4k}.}          \tag{2}
\]

**Proof.** Locally write \(Z_{j,p}=p^{e-\lceil e/2^j\rceil}\) for
the number of zero starts and \(q_p(s)\) for the square indicator
of \(s\bmod p\). The other target has
\[
 U_{j,p}=
 \begin{cases}
 2^j q_p(s)& j\le d_p,\\
 2^{d_p}&j>d_p
 \end{cases}
\]
starts. In the cyclic local unit group the exponent of the target
is \(2^{j-1}\) times that of \(s\). Divisibility by
\(2^{\min(j,d_p)}\) is precisely the displayed condition for
solvability. Removing the all-zero target and pairing opposite starts
gives
\[
         2N_{j,s}=\prod_p(Z_{j,p}+U_{j,p})-\prod_p Z_{j,p}.       \tag{3}
\]
Now \(Z_{j,p}\equiv1\bmod 4k\) and
\(U_{j,p}\equiv2^j q_p(s)\bmod 4k\), giving (2).
In particular \(N_{j,27}=N_{j,27/8}\) exactly, since 2 is a square
at every coordinate.

For \(2\le b\le n+1\) the readings \(N_{1,s},N_{2,s}\bmod2^b\)
each determine precisely \(a_s\bmod2^{b-1}\) in (2).
Indeed 3 and 5 both have order \(2^{b-1}\) modulo \(2^{b+1}\),
by squaring and tracking valuations. For \(j\ge2\) the order of
\(1+2^j\) there is \(2^{\max(0,b+1-j)}\) by the same argument.
Thus the first reading determines **all** the later low readings,
including any geometric subsequence. At \(b=28\) the first two
depths retain the same 27 bits of the exponent. Depth 29 and
beyond have zero in all 28 low positions of the count. This is a
forward determination for actual moduli. It does not presume that
all formal values of the exponent occur.

## A moving window recovers the missing profile

At \(j\ge n+2\) the shift gives
\[
 D_{j,s}=\frac{N_{j+1,s}-N_{j,s}}{2^{j-1}}\in\mathbb Z_{\ge0},
 \qquad
 D_{j,s}\bmod4k=
 \#\{p:d_p>j,\ q_p(s)=1\}
 +\#\{p:d_p=j,\ q_p(s)=0\}.                                  \tag{4}
\]
Indeed \(Z_{j,p}=p^{e-1}\) is now stationary, and the increase of
\(U_{j,p}\) is \(2^j\) exactly on the two indicated sets and zero
elsewhere. In the product difference in (3) divide by \(2^j\).
Every term with two or more changes vanishes modulo \(4k\), and
each unchanged factor is one modulo \(4k\). The sum on the
right of (4) is less than \(4k\), so the residue gives the count
itself.

For \(s=1\), these are the tails of the depth distribution. For
general \(s\) subtract \(D_{j,1}\bmod4k\) from \(D_{j,s}\bmod4k\)
as integers. The result is the number of nonsquare components at
depth \(j\) minus the number strictly above it. Descending from
\(j=k\) recovers every nonsquare count by depth. Only the window
from digit \(j-1\) through \(j+n\) of two adjacent readings is
needed at each step, since all lower digits agree.

For \(n\ge5\), take \(j=k/4-1\). The
[deep-factor cutoff](heraclitus_fermat_deep_2adic_factors_classical_cutoff_20261215.md)
puts every component of a composite at depth at most \(j\), while
a prime has depth \(k\). Thus
\[
 [P\text{ prime}]
 =\binom{N_{j,1}}{2^{j-1}}+\binom{N_{j+1,1}}{2^{j-1}}\pmod2 .
\]
These are two bits of raw counts with multiplicity. The
[occupied-site argument](fermat-four-bits.md#a-single-parity-of-distinct-positions)
uses distinct positions instead.

## A shallow two-depth ternary version

One can also keep just the idempotent target and vary the number of
squarings. Let \(A_i\) count all starts whose \(2^i\)-th power is
idempotent, including the zero target. Throughout
\(n-2\le i\le n+2\) this is \(\prod_p(p^{e-1}+2^i)\) since
\(e\le k/(n+2)<2^{n-2}\). Pick neighboring \(u,v\) in this range
with \(u\) odd and coprime to three, \(v\) even. Such neighbors
always exist among five consecutive indices. For each \(p\) one
local factor in \(A_u A_v\) vanishes modulo three, according to
the sign of \(p^{e-1}\). Hence a composite gives
\(3\mid A_v\) or \(9\mid A_u\). At a prime
\(A_u=1+2^u\) is divisible by three exactly once and
\(A_v=1+2^v\) is prime to three. Therefore
\(A_v\binom{A_u}{3}\) is nonzero modulo three exactly at primes.

**OPEN.** Neither the moving binary digits nor the ternary reads
force failure of the prime pattern at \(n\ge33\). A small
counter does not make the population being counted small.

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_fixed_square_depths.py)
directly enumerates starts at \(F_3,F_4\) and the auxiliary controls
\(17\cdot97,17^2\cdot113,17^3\cdot97,17\cdot97\cdot193\). At each
it runs to two steps beyond the largest depth, using the minimum
local depth for the low congruence precision on auxiliary moduli.
It checks the nested-stream state count by all 27 suffix translations.

    python3 -B 04-computation/experiments/fermat_fixed_square_depths.py

<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
different response rows 27
257 h 8 last depth 10 A,B 3 5 read 1 adjacent 5
65537 h 16 last depth 18 A,B 3 5 read 1 adjacent 9
1649 h 4 last depth 7 A,B 9 25 read 0 adjacent 1
32657 h 4 last depth 6 A,B 57 105 read 0 adjacent 1
476561 h 4 last depth 7 A,B 57 105 read 0 adjacent 0
318257 h 4 last depth 8 A,B 27 125 read 0 adjacent 1

8376370eab6c50a112c5d5f8b25928a15f187d82a721c745068a0075fc5de453 fermat_fixed_square_depths.py
1e168d9c9de87c183797ab85be9b0d8e3a94bc50f656b215a44d0657d091147d stdout
```

</details>
