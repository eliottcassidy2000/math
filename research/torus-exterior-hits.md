# Exact paired hits at six primes by changing the exterior

**FINITE-EXACT.** Two primes of 217 digits occur before and after a
single $42D$ swap in the eighth ABBJJ block. Both are $383\bmod864$.
A third prime has 301 digits and is $23\bmod1597^2$. The other three examples
use a [single new exterior](torus-exterior-hits.md#an-interior-hit-by-a-different-exterior)
between marks 300 and 301 of a geometric 576 subdivision.
They give a second prime pair separated by one swap and a second
prime $23\bmod1597^2$. All six have zero common error in both
lanes $p,7p$ at exactly fixed $V$ within each bracket.

**OPEN.** These are primes found by searching physical words, with
congruences prescribed in advance. The integer prime itself was free.
The first three lie near the lower end of the bracket, outside the
earlier rescaled $(.40,.50)$ window. None of the examples imposes the
whole asymptotic calibration or treats an arbitrary prescribed prime.

## Two distinct grids

Use the [29-seed attachment](torus-vector-fano.md#4-realizing-the-centers-by-paired-tournaments),
[ordinal formulas and neutral 65 pair](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md),
and [raw switches](torus-port-bridge.md). Each tuple is in the order
$(g,f,P,Q_*,S_*,T_*,E_*)$. A singleton with complementary bit $z$
has tuple $(1,2,1-z,z,1-z,z,0)$. Write $U_k(z)$ for $k$ such
singletons reading the bits of $z$ low first. Composition must start
at the first actual singleton. A formal empty tuple with $T_*=0$
would erroneously erase the first complementary bit because
$T_{*,AB}=T_{*,A}g_B$.

Take $C=(65,976,206,570,28,52,40)$, $D_0$ its neutral alternative
ending in 42, and $C^+$ the fully tagged $C$. The two switches are

$$
\begin{aligned}
W_0&=C U_8(15)=(65,249856,53711,15210,65,52,50390),\\
W_1&=U_8(234)C^+=(65,249856,164879,15210,65,0,154674).
\end{aligned}
$$

The raw difference in $(P,E_*)$ is $(111168,104284)$ of gcd **4**.
In particular $T_*(U_8(15))=1$. Using zero instead would give
50418 and a spurious gcd of 576.

Form four bodies indexed by $i,j\in\{0,1\}$,

$$
 U_{76}(x_R)\ W_i\ U_{38}(z)\ W_j\ N_{ij}\ U_{42}(w).
$$

In version A omit $N_{ij}$. In version B use
$N_{ij}=C^{14(i+j)}D_0^{28-14(i+j)}$. Each change of a switch
from 0 to 1 in B removes fourteen neutral alternatives. This adds
$14\cdot26g/65$ to the first register of the whole body. Thus
the two versions use effective differences $d=104284$ and
$d=104284-28=104256$ respectively. Only the latter has gcd 576
with 111168. In the metagraph one raw change costs at most twelve
flips. The compensated change costs at most 54, since each neutral
change costs three flips. For the latter bound place the first 65
core in order $(0,3,1,2,5,4,6)$ against the second in its given
order. The tag masks then coincide and three comparisons differ.

For any tail $Y$ put $V_Y=49f_Y+13(g_Y+Q_{*,Y})$. In each version
all four full bodies have the same $V$ because $g,f,Q_*$ are
unchanged. With $b_{ij}=29g+62P-13E_*$, the two increments are

$$
\begin{aligned}
 b_{1j}-b_{0j}&=111168 V_{Y_1}-13d g_{Y_1},\\
 b_{i1}-b_{i0}&=65(111168 V_{Y_2}-13d g_{Y_2}).
\end{aligned}
$$

Here $Y_2=N_{00}U_{42}(w)$ and $Y_1=U_{38}(z) W_0 Y_2$.
Both singleton strings immediately preceding the switches end
untagged. This removes the cross term involving the change in $T_*$.
Each switch can therefore be used independently and the four
readings form an additive square.

In both examples the **exact** right partner is $b=b_{01}$, with

$$
 0<576(b_{01}-b_{00})<b_{10}-b_{00}.
$$

Thus the change in the exterior lands strictly between the first
two grid points even on the finer 576 subdivision. It also misses
the raw quarter grid. The essential freedom is that the change
$00\to01$ is outside the fifteen positions of the first switch.
In B the compensation bank also changes.

## Exact integer data

Put $m=1597^2$ and $K=189m$.

| Version | $x_R$ | $z$ | $w$ | $x_L$ |
|---|---:|---:|---:|---:|
| A | 37885306088706108715710 | 137453989856 | 2199076275974 | 38190418927132653588158 |
| B | 37863517286160830006974 | 137510028426 | 2199178150376 | 38672080869886644452030 |

The right partner is primitive with $b\equiv1\bmod K$,
$V\equiv1\bmod7m$, $V\equiv2\bmod27$. Write $s=7m$ in A and
$s=K$ in B. Every corner has $b_{ij}\equiv b\bmod2s$.
In A the first switch cannot preserve even the residue modulo three.
For search, prescribe the free residue of $Y_2$ and then of $Y_1$
using the displayed increment formulas. For A invert 111168 modulo
$7m$. For B divide both coefficients by nine, then invert modulo
$21m$. A string of $k$ singletons in front of a fixed tail $Y$
changes the free register to
$2^k V_Y+13(1+z-2^k)g_Y$, so the choices are linear congruences.
Prescribe the final $V$ the same way and vary the remaining prefix
bits to select $b$. All these choices are checked directly below.

The left starting port $(h,v)$ uses the same attachment with body
$U_{76}(x_L)$. Both entries are 1 modulo $27m$ and 3 modulo seven.
Use [the eight-block return](torus-swap-lift.md), with $x$ its
normalized chronological address and $Q=25366448111847648$.
The three words are respectively

    ABBJJ-family A1    BAJBJ JBAJB ABJBJ AJBBJ JBAJB BBAJJ JBABJ BABJJ
    ABBJJ-family A2    BAJBJ JBAJB ABJBJ AJBBJ JBAJB BBAJJ JBABJ ABBJJ
    ABBJJ-family B     ABBJJ BJBJA ABJBJ BJBJA ABJJB JAJBB JBABJ BAJJB

Set $D=2h+6v$, $H=h+2v+2Dx$, $(a,c)=(Q^8 D-H,2H)$ as in the
[moving-root theorem](torus-vector-fano.md#5-expose-a-new-root-after-the-swap).
These ports are primitive and paired. Put $p=ab+2cV$.
The A addresses are both $23\bmod3^8$. Their primes differ by
$42D Q^7(4V-b)$, with residues 649775 and 2078426 modulo $m$.
The B address is $2210\bmod3^8$, hence $23\bmod3^7$, and its prime
is $23\bmod m$. For each word and $e=(b_{ij}-b)/(2s)$ the
[one-arc join](chan-pak-prime-port-matching.md) gives simultaneously

$$
 p+2as e,\qquad 7p+14as e.
$$

The error vanishes exactly at corner 01 among these four choices.

## An interior hit by a different exterior

**FINITE-EXACT.** Use the raw switch as the outside bracket and put

$$
 Y=U_{16}(0)\, C^+\,J_7 J_{11} J_{13}^4,\qquad
 X_i=U_8(158) W_i Y,\qquad z=18448219879493998298.
$$

Here $J_j$ is the fully tagged order on $j+2$ points with its
extreme comparison reversed, with the
[selector factors](torus-exterior-address.md#1-a-factor-preserving-the-first-bits)
$g=1+2^j$, $f=4\cdot2^j+2(3^j-1)$. Its last five entries are
$(f-g,0,g,0,f-2g)$ by full tagging. Denote the ports from
$X_i U_{65}(z)$ by $(b_i,V)$. The exterior giving the exact
interior hit consists **entirely of singletons**. With
$N=234$ the free register forces the mask below.

$$
 w=\frac{V-49\cdot 2^N}{13}-1,\qquad (b,V)=\operatorname{port}(U_N(w)).
$$

Direct substitution yields $0\le w<2^N$, $\gcd(b,V)=1$,

$$
\begin{aligned}
 b_0&\equiv b\equiv b_1\pmod{14m},&
 (b,V)&\equiv(1783194,64594)\pmod m,\\
 111707&<249856(256b/V-134)<111708,&
 300&<576\,\frac{b-b_0}{b_1-b_0}<301 .
\end{aligned}
$$

This lands inside the narrow interval $(111691,111711)$ and
strictly off both grids. Here 576 is a **geometric** subdivision
of the raw bracket. Its raw move still costs at most twelve flips.
The change to $U_N(w)$ is an exterior replacement with no such flip
bound. This example uses different right residues from A and B.
In particular $(b_0,b,b_1)\equiv(0,5,0)\bmod27$.
The tail includes a factor $129$ in $g$, so it lies outside the
unit hypothesis for the raw modulo-three obstruction.

### Finding the interior mask

The two ordinary and two-cover factors of $X_i$ agree. Write them
$G_0,F_0$ and write $R_0=Q_{*,X_i}$. Then

$$
 w(z)=49(F_0\,2^{65}-2^{234})/13+G_0+R_0-1+F_0z .
$$

Choose the guards so $F_0\equiv2^{169}\bmod13$ and $2^{24}\mid F_0$.
The first 24 bits of this mask are independent of $z$. In this
example $w\bmod2^{24}=158+256\cdot53681$. Reversing the first
eight complemented bits gives 134. The next sixteen put the
slope inside the desired small interval. The inequalities above
are checked with the exact first register, including its end correction.

The change $b_1-b_0$ is affine in $z$ with coefficient
$111168\cdot13 f_Y$, a unit modulo $7m$. Solving its congruence
leaves the progression

$$
 z=18446744073698833667+7m\,i .
$$

Testing $b_0\equiv b\bmod 7m$ by the ordinal recurrences gives
the displayed solution at $i=82664937$. Oddness gives the factor
two. We additionally require $\gcd(4V-b,Q)=1$ because every common
prime factor divides $Q^8Db+(4V-b)H$. In fact an earlier collision
at $i=25741892$ passes the grid and primitivity tests and forces
divisibility by 13. This is a local obstruction on the **joined**
answer invisible to the two separate gcd tests.

### Three prime outputs from this one interior point

Use the left rule above on these words.

    C1    AJBJB BJJBA BABJJ AJBJB JBABJ JBJBA JAJBB BABJJ
    C2    AJBJB BJJBA BABJJ AJBJB JBABJ JBJBA JAJBB ABBJJ
    C3    ABBJJ BJJAB JBBAJ ABJBJ JBAJB JBBAJ BJBJA AJJBB

C1 and C2 use the A prefix, have address $23\bmod3^8$, and yield
230-digit primes $845\bmod864$ separated by $42DQ^7(4V-b)$.
Their residues modulo $m$ are 1823805 and 2369552. With left
prefix 38357383502314372254398, C3 has address $23\bmod3^7$
and yields a 230-digit prime $23\bmod m$. The common signed
errors for the three right choices in each case are

$$
 (b_0-b)/(14m),\quad 0,\quad (b_1-b)/(14m).
$$

## Verification


Run `python3 -B 04-computation/experiments/torus_exterior_hits.py`
with PARI/GP on PATH. The [replay](../04-computation/experiments/torus_exterior_hits.py)
uses only certified register algebra and checks full primality
certificates with GP. The [output](../04-computation/experiments/torus_exterior_hits.txt)
includes all six integers. It does not enumerate paths in tilings.
