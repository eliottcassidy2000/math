# The 359-digit prime fixes the entire return word

**PROVED with FINITE-EXACT inputs.** Take the smaller 359-digit prime
$p_1$ of the [one-unit miss](torus-curved-prefix.md#8-exact-zeros-and-a-sharp-one-unit-miss),
its original seed $(h,u)$ and the original integer $V$.
Allow any number of ABBJJ blocks, in any order within each block.
Allow every new exterior, even a formal integer first register
$1\le b'\le V$. An exact join for $p_1$ forces **the original left
word** and the original *arithmetic* target $b_1$. No congruence
at $1597^2$, ternary address, or closeness hypothesis is needed.

There are two further conclusions.

* If both right coordinates are allowed to move within $10^{70}$
  of $(b_1,V)$, an exact join in the same return family still forces
  equality of both coordinates.
* If the right register lies among the original 1,856 readings
  or in the [31-point local spectrum](torus-fixed-spectrum.md),
  even arbitrary positive integer left coefficients cannot hit
  $p_1$ or $7p_1$.

**OPEN.** These statements leave the physical realization of
$(b_1,V)$ in a different exterior, and the possibility of changing
both the left seed and the right reading.

## Even an unrestricted integer return parameter is pinned

Keep the notation here local. With $K=189\cdot1597^2$, set
$b_1=b_0-2K65^8$, where $b_0$ is the exact interior hit for
$p_0$. Write $p_i=ab_i+2cV$. Use $D=2h+6u$ and
$Q=25366448111847648$. The [return and moving root](torus-port-bridge.md#fixing-the-moving-root-first)
at length $j$ have
$$
 T_j=Q^jD,\qquad H'=h+2u+2Dx',\qquad
 a'=T_j-H',\quad c'=2H'.
$$
Allow every integer $x'$ for which $0<a'\le c'$. This includes
every iteration of the $42DQ^i$ swaps. A formal right port
$1\le b'\le V'$ satisfies
$$
 \frac43 T_j V'<a'b'+2c'V'=4T_j V'-a'(4V'-b')<4T_j V'.
$$
Indeed $a'\le 2T_j/3$. With $V'=V$ the only length for $p_1$
is eight. The sevenfold target lies above the upper limit at eight
and below the lower limit at nine. Its paired realization by scaling
a port by seven reduces to the same $p_1$ equation.

**General divisor test.** At a fixed length let $p=ab+2cV$ for
a reference return with integral $x$, $0<a\le c$,
$a+c/2=T_j$, $0<b\le V$ and $\gcd(a,2D)=1$. Set $N=4V-b$.
Any other solution at the same $V$ must satisfy
$$
 a'(4V-b')=aN,\qquad a'\equiv a\pmod{2D}.
$$
Write $a'/a=v_*/u_*$ in lowest terms. Necessarily
$$
 v_*\mid N,\quad v_*<T_j,\quad u_*\mid a,\quad
 u_*\equiv v_*\pmod{2D},\qquad
 3Vv_*\le Nu_*<4Vv_* .                                      \tag{1}
$$
The congruence follows by cancellation of $a$ modulo $2D$.
Conversely, for a pair meeting (1) form
$a'=av_*/u_*$ and $b'=4V-Nu_*/v_*$. These are integral and
give an allowed formal solution if $a'\le 2T_j/3$. Indeed
$x'=x+(a-a')/(2D)$ is then integral. One must additionally
test its word digits for a physical return. In particular any
prime divisor of $N$ above $T_j$ can be dropped from the search
for $v_*$.

**Application.** Here $T=T_8$, $N=4V-b_1$ and
$$
 N=5\cdot227\cdot5749\cdot1060057875119321030258491169\cdot R ,
$$
with $R$ a 169-digit prime greater than $T$. The
[arithmetic replay](../04-computation/experiments/torus_left_pin.py)
obtains $R$ by exact division and verifies primality of all five
distinct factors by PARI/GP. The 16 choices of $v_*$ leave
40,506,670 integers in the intervals and residue classes of (1).
Testing $u_*\mid a$ leaves only $(u_*,v_*)=(1,1)$. Thus $x'=x$
and $b'=b_1$. The 30 one-block digits are distinct in $[0,Q)$
by the [digit certificate](torus-swap-lift.md), so the physical
word itself is unique.

## A box allowing simultaneous changes of V and the first register

Use the same length test, now with
$|V'-V|,|b'-b_1|\le r$ where
$$
 r=\left\lfloor\frac{6DN-1}{14T}\right\rfloor >10^{70} .
$$
The extreme values $V\pm r$ still force length eight.
Subtract the join equations. Then
$$
 (a'-a)N=a'(b'-b_1)+2c'(V'-V).
$$
Its right side has magnitude at most $(14/3)Tr<2DN$ by the
bounds on $a',c'$. But $a'-a$ is a multiple of $2D$.
Consequently $a'=a$, $c'=c$. Now $a\mid V'-V$ because
$\gcd(a,2c)=1$. Since $r<a$, both coordinates must stay fixed.
This argument works at any scale satisfying the same inequalities.

## Arbitrary left ports against both finite families

Take the original 1,856 distinct readings at $V$ together with
the [local spectrum](torus-fixed-spectrum.md) of 31 points
$b_0+j\cdot26\cdot65^{37}$ for $-16\le j\le14$.
Their intersection has size 29. On the resulting 1,858 readings $y$
there is no restriction on the left except positive integer coefficients.
For $p_0,p_1,7p_0,7p_1$ test the equation $A y+2CV=n$.
Exactly 1,807 readings are units modulo $2V$. The others have
gcd 41 or 443 and neither divides any target. For a unit reading,
the least positive $A$ in the class $n y^{-1}\bmod 2V$ is the only
candidate since the next lift already exceeds the target after
multiplication by $y$. Among the failed unit tests, even this least
candidate overshoots by a factor greater than $10^{39}$. The only
hits are $(A,C,y)=(a,c,b_0)$ for $p_0$ and $(7a,7c,b_0)$ for $7p_0$.
The first statement of this note permits unrestricted right readings
at a fixed left seed. This last test permits unrestricted left
coefficients on a finite set of right readings. Neither claim extends
to unrestricted variation of both sides together.

Run `python3 -B 04-computation/experiments/torus_left_pin.py` with
PARI/GP on PATH. The [output](../04-computation/experiments/torus_left_pin.txt)
records the prime factors, candidate counts, radius and positive
controls. The [original replay](../04-computation/experiments/torus_curved_prefix.py)
certifies primality of the targets themselves. Both use register
identities without measuring path totals in node tilings.
