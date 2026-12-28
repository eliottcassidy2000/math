# Five exact tests for a common zero at fixed V

**PROVED with FINITE-EXACT inputs.** Give each of the 65 digits a
binary choice which changes the integer reading at fixed slope.
For any fixed outer singleton words and an odd prescribed reading,
the full family of $130^d$ marked words reduces to at most five
binomial coefficients for the exact number of hits. The five tests
are necessary and sufficient in this family. Even the choices used
to encode the residue now supply independent corrections. An extra
bank of ordinary factors would multiply the correction step.

For every sufficiently large prescribed prime the
[three-tenths construction](torus-palindrome-exterior.md) can be
adapted to give a growing interval of consecutive signed integer
quotients at one $V$. This version uses one exterior level.
The first part below is exact for any size and any outer words
satisfying the hypotheses.

**OPEN.** The interval can lie far from zero. The construction
costs 770 singleton positions per digit. Even one such digit
cannot fit the [671-bit free register](torus-fixed-spectrum.md)
at the 29-seed. The finite computation there rules out that
specific repair also with the shorter alphabet.

## Giving each digit two realizations

Use the [full digit notation](torus-full-digits.md), the
[selector profiles](torus-port-bridge.md#a-switch-that-fixes-the-free-register)
and the [neutral choices](torus-vector-fano.md#4-realizing-the-centers-by-paired-tournaments)
$$
 C_\epsilon=(65,976,206,570,28,52,40+2\epsilon),\quad
 A=U_{12}(202),\quad B_*=U_{12}(2405).
$$
The seven coordinates are $g,f,P,Q_*,S_*,T_*,E_*$.
Drop the stars on the readings. For $0\le i<65$ and
$\epsilon\in\{0,1\}$ take
$$
 L_{i,\epsilon}=U_1(0)\, A^i C_\epsilon B_*^{64-i}\, U_1(1).
$$
The move $C_\epsilon B_*\to A C_\epsilon$ preserves $Q$ since
$$
 570+976\cdot2405=65\cdot202+4096\cdot570 .
$$
Thus all letters have the same $g=65$, $f=f_0=976\cdot2^{770}$,
and $Q$. All have $S=T=0$ by the outer singletons. Also
$$
                 P(L_{i,\epsilon})\equiv24+9i\pmod{65}.
$$
Indeed $4096\equiv976\equiv1$, $P(A)=2767\equiv37$ and
$206\equiv11$ modulo 65. The left pad adds one and the right pad
doubles. The choice of $\epsilon$ changes only $E$, by exactly two,
since the padding has ordinary factor one.

## Exact membership and multiplicity

Fix any singleton prefix $I$ ending untagged and any singleton
suffix $U$, possibly empty. Use the 29-seed and its sevenfold
partner. Put
$$
 X=I L_{i_1,\epsilon_1}\cdots L_{i_d,\epsilon_d},\qquad
 D=65^d,\qquad d\ge1,\qquad \alpha=P_X/f_X .
$$
Use the body $XU$. Its $V$ is independent of **all** $i_j,\epsilon_j$.
Suppose $\gcd(V,65)=1$. For a fixed digit string let $y$ denote
the first reading when every $\epsilon_j=0$. The first reading with
$k$ high choices is exactly
$$
                     y_k=y-\frac{2D}{5}k,\qquad 0\le k\le d.       \tag{1}
$$
In the ordinal product each change in $E$ is multiplied by
$65^{d-1}$, irrespective of position. The attachment subtracts
13 times that change. All choices are independent.

We need one more factor beyond the general
[two-factor bound](torus-curved-prefix.md#a-two-factor-bound-for-the-offset).
Every partial product through a whole digit, including $I$ itself,
has $S=0$. Thus in the defect
$\mathcal D_X=P_X-E_X-P_XQ_X/f_X$ the lost boundary term
$S_{\rm left}(g_{\rm right}-T_{\rm right})$ vanishes at every
cut used to append a digit. The other cross term is a multiple
of the entire ordinary product in the ring with denominators
prime to 65. Induction gives $65^{d-1}\mid\mathcal D_X$.
Writing $h_U$ for the ordinary reading after attaching just $U$,
the exact subtraction is
$$
 y-\alpha V=D h_U+13(\mathcal D_X-\alpha D)
                  \equiv0\pmod{D/5}.                            \tag{2}
$$
Here $g_U=1$ and $S_X=0$. The factor 13 converts $65^{d-1}$
to $D/5$, exactly the half-step in (1).

**Five tests.** For any odd target $b$ first solve
$\alpha\equiv b/V\bmod D/5$. There are five lifts of this
class modulo $D$. Each lift gives exactly one digit string,
since
$$
 f_I\alpha-P_I
       =\sum_{j=1}^d 65^{j-1}P(L_{i_j,0})/f_0^j .
$$
Multiply the current residue by $f_0$, read $24+9i_j$ modulo
65, subtract the actual $P(L_{i_j,0})$ and divide by 65,
losing one place. The five strings agree through $d-1$ places.
For each let
$$
                        R_i=\frac{y_i-b}{2D/5}.
$$
These are integers by (2) and oddness. Equation (1) proves the
exact fixed-$V$ formula
$$
 \boxed{\quad \#\{\text{marked words with first reading } b\}
          =\sum_{i=1}^5 {d\choose R_i}.\quad}                     \tag{3}
$$
Use zero for a lower index outside $[0,d]$. These are labelled
choices before any isomorphism quotient. In particular there is
a common zero for $ab+2cV=p$ and $7ab+14cV=7p$ in this family
if and only if at least one of the five integers lies in $[0,d]$.
If $|2R_i-d|\le1$ one term alone gives at least $2^d/(d+1)$.

## The quotient itself

Let $B$ be a positive integer and set $e=(y_k-b)/(2B)$.
Within these five strings, the **entire** support of the integer
quotient $q=e/D$ consists of the five intervals
$$
       \left\lceil\frac{R_i-d}{5B}\right\rceil
             \le q\le
       \left\lfloor\frac{R_i}{5B}\right\rfloor .                 \tag{4}
$$
No other strings can have integer quotient by (2). The multiplicity
at any integer $q$ is (3) with indices $R_i-5Bq$.
Each interval contains at least $\lfloor(d+1)/(5B)\rfloor$
integers. Every step of one quotient unit can be realized by
changing exactly $5B$ binary choices while retaining the entire
digit string. These are changes of marked cores, with no asserted
single-arc cost. In particular $q=1$ can be repaired if there
are $5B$ unused high choices and $q=-1$ if there are $5B$ high
choices to reset. For $B=189\cdot1597^2$ that cost is
2,410,136,505 sites. It is independent of $d$ and of the target.

**All remainders at one integer $V$.** For $d+1\ge5B$ fix
the target $b$ just once. Apply (3) and (4) with $b+2Bs$ in place
of $b$ for each $0\le s<D$. The physical errors $e$ in each
class $s$ include at least $\lfloor(d+1)/(5B)\rfloor$ consecutive
terms $s+Dq$ on each of five strings. The entire calculation uses
the same two outer words and the same $V$. The real location of
the interval can change with $s$. For $s=0$ it is exactly the
location tested above.

## Prescribing the prime first

**PROVED.** Let $N=\log p$, $\sqrt N\le t\le N/(\log N)^2$,
$B=189\cdot1597^2$ and choose a sign. For every sufficiently large
prime $p$ prescribe a normalized ternary address extending 23 modulo
27 through $8\le j\le t$ places. Prescribe also the first $d$
digits $i_j$ above with $1\le d\le t$. One can extend by a bounded
number of digits to $n=d+O(1)$ and find physical paired left
ports and primitive arithmetic partners as in the
[complementary crossing](torus-palindrome-exterior.md#statement).
For each of these partners, at the same exact $V$ and on the
prescribed string with its extension, there is an interval of at
least $\lfloor(n+1)/(5B)\rfloor$ consecutive integers $q$ of
the chosen sign with physical joined values
$$
        p+2aB65^n q,\qquad 7p+14aB65^n q,\qquad
        0<2aB65^n |q|\le p^{3/10}\exp(O(t\log t)).             \tag{5}
$$
The extension can be chosen so the displayed lower bound is at
least one. The sign and the string precede the choice of $V$.
The length grows without bound when $d$ does. This version does
not claim the nested brackets of the earlier result.

**Proof.** Here are the changes to the
[calibration](torus-palindrome-exterior.md#2-calibrate-both-directions-before-rounding)
and [binary crossing](torus-palindrome-exterior.md#4-a-crossing-whose-mirrored-changes-fill-the-class).
Use $X$ above with $n$ sites and all binary choices zero, and
$I$ of length $\lceil t\rceil$ with the same ten initial tags
and untagged last singleton as in that proof. There are no other
letters before the terminal binary suffix. Write
$$
       M=f_X=2^{\lceil t\rceil} f_0^n,\qquad g=D=65^n .
$$
Take $n\ge\max(d,5B)$ and use digit zero in extra positions.
In the phase choice for $b_0$ in that proof vary $n$ by a bounded
nonnegative integer. This works because $\log_2(f_0/65)$ is
irrational. The floor $5B$ and the number of required rotations
are constants. We have $\log M,\log g=O(t)$ and $M/g\to\infty$.
The coarse and fine choices of the dyadic scales $U_1,U_2$
(called $U,L$ in the crossing proof), $a_{\rm aim}$ and the
left ports therefore apply with the same estimates. Here the
slope $P_X/M$ still lies between .509 and .511 by the first ten
tags. The [return word](torus-vector-fano.md#5-expose-a-new-root-after-the-swap)
acts by the $42D_{\rm left}Q^i$ swaps with $D_{\rm left}=2h+6v$,
independently of this reuse of $D$.

In choosing $I$ only the conditions on $\alpha$ modulo 65 are
needed. The $Q_X$ restriction for an opposite raw switch is absent.
Indeed $P_I$ runs through consecutive even integers with the high
bits fixed. The arithmetic solution parameter is still chosen
modulo $B$ for the original bridge residues and modulo $D$
for $b\equiv\alpha V\bmod D$. As in the calibration proof, the
modulo-13 choice forces $V\equiv49MU_1U_2\bmod13$ and the
modulo-5 choice makes $V$ a unit at five. With no earlier mesh,
the exact terminal mask $z$ is in a single class modulo
$aBD/13$, using
$$
              V=49MU_1U_2+13(g+Q_X+Mz).
$$
Indeed $\gcd(13M,aBD)=13$ by the left guard at 61 and the
unit condition at 13. The modulus is odd, divisible by three
and of log size $O(t)$. This is precisely the modulus allowed by
the complementary subblock proof. In particular each selected
site has a legal arithmetic partner, with $V$ odd by the first
tag. The letter profiles remain a fixed finite set. Thus the
product approximation with error $O(N)$ in units $13ag$ and
the bound on neighboring selected values apply unchanged.

For completeness, let $Z_*$ and $\ell_*$ be the distance scale
and number of free low bits there. Across the selected sites
the baseline value $ay+2cV$ crosses $p$ with successive differences
$O(ag\,2^{\ell_*}Z_*)$ and margins much greater than that step.
For the positive sign cross $p+2ag(n+1)$ and take the first
strict value above it. For the negative sign take the last
strict value below $p-2ag(n+1)$ before the crossing.
The shifts are smaller than the available margins since
$Z_*=p^{3/10+o(1)}$. At this single selected site every
one of the $n+1$ binary counts retains the chosen sign by (1).
Our string is one of the five by the arithmetic parameter condition.
Equation (4) now gives the asserted interval, and
$ag\,2^{\ell_*}Z_*\le p^{3/10}\exp(O(t\log t))$ gives (5).
As in the earlier proof the arithmetic partner is primitive by
$p$ prime and $V<p$. This finishes the construction.

What remains is to bring an interval in (4) across zero. Even with
$n$ growing, (5) allows an interval displaced by a positive power
of $p$. The five tests identify exactly where a stronger estimate
has to apply.

## Verification

Run `python3 -B 04-computation/experiments/torus_neutral_digits.py`.
The [replay](../04-computation/experiments/torus_neutral_digits.py)
checks all 130 profiles, all 4,225 two-site slopes with every
binary choice, and the full five-test decoder at lengths 13 and
75. The [output](../04-computation/experiments/torus_neutral_digits.txt)
includes exact positive multiplicities and empty fibers one
step past each endpoint of those examples. They are constructed
targets without a primality assertion.
