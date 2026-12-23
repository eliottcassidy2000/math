# Terminal failure of the seven-cut bound on actual words at odd targets

**PROVED for the odd-integer extension. OPEN for prescribed primes.**
Use exactly the [seven-cut comparison](chan-pak-centered-comparison-rank.md)
with $\alpha=1/4$, allowing $N$ to be any odd integer while keeping
the **entire** specified left library and every other filter.
For $X=2^{192m}$ and every sufficiently large integer $m$, there are
$\gg X^{0.3145}$ different odd $N$ in $[X,2^{192}X]$ coprime to 70 with
$$
                W_{t-1}>\frac{48}5 W_t .
$$
Thus $252Q_{t-1}>W_{t-1}^2$ regardless of the Hadamard labeling.
This does not answer whether the bound holds on $p,7p$. Its failure
on full families of actual surviving words means that an argument
for the proposed estimate would have to distinguish the targets or
modify the digit windows.

## Why the last digit matters

Write $D=2^{\lfloor\log_2 N/64\rfloor}$, $R=N^{3/4}/D^2$ and
$8^{t-1}\le R<8^t$. Consider the windows where
$7\le R/8^{t-1}<8$. Put $L=D8^{t-1}$, constant within each window.
In the penultimate count the possible errors are exactly the
**allowed values** $e=Lj$, $-7\le j\le7$, of which only $j=0$
survives the next digit. Even the ideal uniform distribution gives
a retention of $1/15<5/48$. We prove failure by counting the shifts
that survive the actual primitivity and tournament constraints.

Let $Y=X^{3/4}$. Constants may depend on the fixed factor $2^{192}$.
For each left port $(h,u)$ in range, and each canonical strong
right address $v$ with count $b=b(v)$, put
$$
         b_j=b-2Lj,\qquad N_j=hb_j+2uv .
$$
All $N_j$ are odd. Keep $G=1$ on both inputs and $\gcd(h,u)=1$,
with the prescribed slope $0.8\le h/u\le0.9$. For a shift to count
at its target it must pass $\gcd(v,b_j)=1$ and the real and size
tests. No requirement is placed on $\gcd(v,b)$ for nonzero $j$.

## A moving-prime estimate using four blocks

On the canonical word for $v$ let $x_i$ be the bits of $v-1$, low
first. Suppose at least $0.96\log_2 Y$ contiguous bits are free and
fair, with all other bits fixed arbitrarily and $v\asymp Y$. For any
residues $a_\ell$ at odd primes we have, uniformly for large $P$,
$$
 \sum_{P<\ell\le Y^{0.23}}
       \Pr(\ell\mid v,\ b\equiv a_\ell\bmod\ell)\ll P^{-0.05}.
                                                               \tag{1}
$$
For a dyadic band $M\le\ell<2M$ take successive low-to-high blocks
$A,B,C,E$ with one frozen bit between adjacent blocks. Give $A,E$
length $\lceil\log_2(2M)\rceil$ and $B,C$ each length
$w=\lceil1.05\log_2 M\rceil$. This fits since $4.1\cdot0.23<0.96$.
Freeze other bits. On each block $J$ let
$q_J=\sum_{i\in J}2^i x_i$ and $p_J=\sum_{i\in J}2^{-i} x_i$
in the residue field. By the [one-apex formula](chan-pak-prescribed-partner-density.md#2-working-backwards)
the mixed part of $b$ on two distinct blocks $I<J$ is $-p_I q_J/2$.
The intervening bit removes all extra adjacency terms.

Fix the two sums $q_A+q_C=\lambda$, $q_B+q_E=\mu$ needed for
$\ell\mid v$, with $\ell$ possible choices for $\lambda$. Use
unnormalized restrictions of the original probability. Between
the two sides $(A,C)$ and $(B,E)$, the cross part up to the factor
$-1/2$ is
$$
   p_A(q_B+q_E)+p_B q_C+p_C q_E
       =\mu(p_A+p_C)+p_B q_C-p_C q_B .
$$
Everything except the last alternating form is a function of one
side. For a nonzero frequency on $b$ the phase matrix of that form
has operator norm $\ell$ by character orthogonality on two coordinates.
After collecting the left weights by $(p_C,q_C)$ their absolute
values are bounded by $2/\ell$ times that pair's unconditioned
probabilities, because the $q_A$ restriction costs at most $2/\ell$.
The same argument holds on the other side with $E$.
Let $c_\ell$ be the collision probability modulo $\ell$ of the
pair $(x,\operatorname{rev}_w x)$ for a uniform $w$-bit integer $x$.
This is also the squared probability norm for each of the two
middle blocks, since the scalings are units. The nonzero-frequency
bound is $4c_\ell/\ell$ per $\lambda$. Summing over $\lambda$ and
inverting in $b$ gives $O(\ell^{-2}+c_\ell)$, the first term
coming from frequency zero.

Set $H=2^w$. The sum of $c_\ell$ in this band has diagonal term
$O(M/H)$. A nonzero pair of integer differences in the reversal
graph divisible in both coordinates by such an $\ell$ can occur
for only one $\ell$, since $H<M^2$ for large $M$. There are
$O(H^2/M)$ possible such difference pairs, by counting multiples
for each prime. By [THM-5141, reversal graph energy, (A)3](../01-canon/theorems/THM-5141-one-apex-counts-three-quarters-exponent-reversal-graph-energy.md)
the sum of squared multiplicities is $6^w$. Thus Cauchy–Schwarz
bounds the off-diagonal contribution by
$O(6^{w/2}/(H\sqrt M))=O(M^{-0.19})$.
Together this gives $O(M^{-0.05})$ and proves (1).

## Counting the lost shifts

On such a free interval write
$\rho=\prod_{\ell>2}(1-\ell^{-(\ell-1)/2})>0.638$ for the
[content survival law](chan-pak-universal-content-density.md).
At a fixed list of odd primes the residue of $v$ is jointly uniform
with all independent slot coordinates. Indeed the fixed-place
switches with gaps divisible by every $\ell-1$ keep $v$ fixed
modulo those primes while contracting every nonzero profile character.
A pure $v$ character is a progression sum. The moving content tail
permits conditioning on $G=1$ by truncation. In particular at $\ell$
the $d=(\ell-1)/2$ profile entries, starting with $b$, are uniform
outside the zero vector, independently of $v\bmod\ell$.

The expected number of nonzero shifts lost to any fixed initial list
of odd primes conditional on $G=1$ is at most
$$
 \sum_{\ell>2}
   \frac{14-2\lfloor7/\ell\rfloor\ell^{1-d}}
        {\ell^2(1-\ell^{-d})}+o(1)< 3.01+o(1).                \tag{2}
$$
Here and below sums of this type are over primes. Indeed the target
$2Lj$ vanishes precisely for the multiples of $\ell$, which lose one
possible profile vector. This is a union bound. For a rational
check the partial sum through 500 is less than 2.946, and the rest
is bounded by $15\sum_{n>500}n^{-2}\le0.03$. For $\rho$, the
factors through 13 give a product above 0.6381 and the tail loss
is bounded by $\sum_{n\ge14}n^{-6}$. By (1), the remaining primes
through $Y^{0.23}$ cost $o(1)$ in the iterated limit taking the
fixed list arbitrarily large. Apply (1) to each of the fourteen
residues separately before conditioning.

We can also demand $\gcd(N_j,70)=1$. At $\ell=5,7$ this
automatically makes the shifted formal port primitive locally.
Conditional on $G=1$ the probability of $\ell\nmid N_j$ in the
limiting model lies between
$$
       1-\frac{\ell^{d-1}}{\ell^d-1}
 \quad\hbox{and}\quad
       1-\frac{\ell^{d-1}-1}{\ell^d-1}.
$$
Indeed if $\ell\nmid u$ the probability is $1-1/\ell$ by
uniformity of $v$. Otherwise $h$ is a unit and one prescribed
first coordinate of the nonzero profile is forbidden. Thus the
joint probability lies in $[A,B]$ with
$$
             A=\frac{19}{24}\frac{293}{342},\qquad
             B=\frac{20}{24}\frac{294}{342}.
$$
For other fixed primes the losses are independent of these two
events in the limit. Removing the 5 and 7 terms of (2) leaves a
sum less than $2.16$. Therefore the expected number of nonzero
shifts passing the two unit tests and all the primitivity tests
through $Y^{0.23}$ is at least $11.84A-o(1)$, conditional on $G=1$.
As usual take a fixed truncation first and then let it grow in (1).

### Large prime divisors after the content test

Each $\ell>Y^{0.23}$ dividing $v$ can eliminate at most one shift,
since $2L$ is a unit and the shifts are distinct modulo $\ell$.
We need a bound on the number of such divisors **conditional** on
$G=1$. Write $\mathcal E_P$ for passing the content tests through
a fixed $P$, with limiting probability $\rho_P$.

For every odd prime $\ell\le Y^{0.47}$, uniformly over the cylinder,
$$
            \Pr(\ell\mid v,\ \mathcal E_P)=(\rho_P+o_P(1))/\ell ,
                                                               \tag{3}
$$
where $o_P(1)$ tends to zero for fixed $P$. Here is the detail
making the relative error possible. Reserve endpoint runs of
$\lceil\log_2\ell\rceil$ bits in the free interval. Leave one
frozen site next to each endpoint and a central run of at least
$0.02\log_2Y-O(1)$ bits. For a fixed nonzero profile character,
Fourier-expand the cross terms between runs through the fixed
list of geometric sums as in the
[three-run calculation](chan-pak-prescribed-partner-density.md#3-fourier-estimate-with-an-exact-linear-restriction).
This costs a constant depending on $P$. Fourier invert the
condition on $v$ modulo $\ell$. Each endpoint average has
squared norm at most two summed over the progression frequencies
by Parseval, since the largest mass of an endpoint residue is
at most $2/\ell$. The central nonzero profile phase contracts
exponentially in its length uniformly in the additional linear
twist, by the mixed switches in that calculation. Cauchy–Schwarz
on the endpoints leaves $o_P(1)/\ell$ after normalization.
The trivial profile character gives $1/\ell+O(Y^{-0.96})$ by
progression counting. This proves (3).

By summing (3), conditional on $G=1$ the mean number of prime
divisors between $Y^{0.23}$ and $Y^{0.47}$ is
$\log(0.47/0.23)+o(1)$, and the mean log contribution of
distinct primes through $Y^{0.47}$ is
$(0.47+o(1))\log Y$. Indeed both statistics, with the latter
divided by $\log Y$, are bounded pointwise since $v\asymp Y$.
Thus replacing $\mathcal E_P$ by $G=1$ costs $o(1)$ in the
iterated limit by the content tail. The prime sums used here
follow from $\sum_{\ell\le x}\log\ell/\ell=\log x+O(1)$ and
partial summation. For an elementary proof, primes in $(m,2m]$
divide $\binom{2m}m$, giving $\sum_{\ell\le x}\log\ell=O(x)$
by dyadic summation. Expand $\log(\lfloor x\rfloor!)$ by prime
powers. The terms of exponent at least two cost $O(x)$ by
$\sum_{j\ge2}\log j/(j(j-1))<\infty$, and the exponent-one
floor errors are $O(x)$ by the preceding bound. Division by
$x$ gives the asserted estimate by integral comparison.

After subtracting that log contribution from $\log v$ and dividing
by $0.47\log Y$ we obtain a total large-prime cost at most
$$
            \log(47/23)+53/47+o(1)<1.85
$$
for large $Y$. This cost is charged just once per prime over all
14 nonzero shifts, without conditioning on the two unit tests.
The surviving expected nonzero count is thus at least
$11.84 A-1.85-o(1)$, while the central shift contributes at most
$B+o(1)$. There is strict slack since
$$
             11.84 A-1.85-(43/5)B>0.019 .
$$
The bounds are uniform in the fixed exterior bits.

## Keeping the full moving left library

Put $x=\log_2(N/X)\in[0,192)$ and
$w_*=(4/3)\log_2(8/7)$. On this scale
$\log_2 R=138m+3x/4-2\lfloor x/64\rfloor$. Thus there are 48
half-open windows $I_i=[a_i-w_*,a_i)$ with the requested terminal
range. The successive right endpoints in the three 64-unit ranges
are
$$
 4j,\qquad 4j+64-4/3,\qquad 4j+128-8/3,\quad 1\le j\le16
$$
in the respective ranges. In particular successive gaps are 4 or
$8/3$. The size condition on any fixed left port is precisely an
interval $J_u=[4\log_2 u-\log_2 X,4\log_2 u-\log_2 X+4]$.
Write $\lambda_i(u)=|I_i\cap J_u|$ and
$$
               B_i=\sum_{(h,u)}\lambda_i(u)
$$
over distinct primitive strong content-one ports of the indicated
slope. We have $X^{0.3145}\ll B_i\ll X^{1/2}$ uniformly in these
48 windows. The upper bound counts integer pairs. For the lower
bound take a fixed relative subbox of $u\asymp X^{1/4}$ covering
the whole window in the size test, for example
$0.7(X2^{a_i})^{1/4}\le u\le0.8(X2^{a_i})^{1/4}$, and apply
the [fixed-modulus box result](chan-pak-realization-at-a-prescribed-answer.md#the-finite-tests-and-the-real-box)
at modulus one.

For a fixed left port and window let $\lambda=\lambda_i(u)$.
Take $\tau=Y^{-1/60}$. For $\lambda\ge\tau$ the contribution of
this port to
$$
       C_i=\sum_{N:\ x\in I_i,\ \gcd(N,70)=1}
           \big(W_{t-1}(N)-(48/5)W_t(N)\big)
$$
is $\gg Y\lambda$. For $\lambda<\tau$ when the intervals touch or
intersect it is bounded below by $-O(Y\tau)$. Here is the
real-window verification.

Let $z=v/Y$, let $\theta$ be the low-first complemented binary
fraction of $v-1$, and set
$H'=(2u+h\theta)v$. The slope formula gives
$b/v=\theta+O((\log Y)/Y)$, so $N_j=H'+O(X/D)$ uniformly for all
15 shifts where $v\asymp Y$. Every possible hit has $v\asymp Y$
from the specified size and right window. The conditions up to
an $O(1/D)$ boundary in the $(z,\theta)$ plane are
$$
  (2u/h+3/4)/(1+1/200)-2u/h\le\theta\le 3/4,\qquad
  \log_2(H'/X)\in I_i\cap J_u .
$$
Indeed the original right window is exactly the first inequality
with $b_j/v$ in place of $\theta$. These conditions also guarantee
$b_j>0$ and $h<2v$ for large $X$. The displayed region has area
comparable to $\lambda$, with uniformly bounded boundary length,
because at each slope the admissible $z$ interval has length
comparable to $\lambda$.

Subdivide $v-1$ by fixing its high bits down to intervals of length
$2^{\lfloor(1-1/56)\log_2 Y\rfloor}$ and its low
$\lceil(\log_2 Y)/56\rceil$ bits. The resulting rectangles in the
plane have both widths comparable to $Y^{-1/56}$. They fix the
high and low bits and leave at least $0.96\log_2 Y$ free contiguous
bits for large $Y$. Their counts equal $Y$ times their area,
using the $z$ interval from the aligned block of consecutive $v$.
They tile the relevant region, with the shift by one in $v-1$
absorbed in the boundaries. The leading bit and oddness are
automatic there, since the top position of $v-1$ is fixed on each
aligned block and $\theta>1/2$. Boundary rectangles including a
margin $O(1/D)$ cost $O(Y(Y^{-1/56}+D^{-1}))=o(Y\tau)$, since
$D\asymp Y^{1/48}$. This estimate holds also at a point intersection.
On every interior rectangle all shifts pass all real and size tests.
The previous calculation gives a strictly positive expected surplus
conditional on $G=1$, after subtracting the charge of $48/5-1=8.6$
for each surviving zero shift. The content probability is
$\rho+o(1)$. This proves the two bounds.

For $2\le i\le47$, any port whose overlap is below $\tau$ but
nonempty contributes at least $w_*/2$ to one of $B_{i-1},B_{i+1}$.
Indeed $J_u$ is four units long and the next or previous window is
at most four units away, with gap much larger than $w_*$. Thus for
constants $c,C>0$ we have
$$
           C_i\ge Y\big(cB_i-C\tau(B_{i-1}+B_{i+1})\big).
$$
Some interior $i$ must have $C_i\ge cYB_i/2$. Otherwise iterate
$B_i\le(2C/c)\tau(B_{i-1}+B_{i+1})$ from $i=24$ twenty times.
This yields $B_{24}\ll X^{1/2}\tau^{20}=X^{1/4}$, contradicting
the lower bound.

Finally $W_{t-1}(N)=O(Y)$ since each $v$ and $j$ specify $b_j$
and then $h\equiv Nb_j^{-1}\pmod {2v}$ uniquely by primitivity
and $h<2v$. This recovers $u$. Therefore $\gg B_i\gg X^{0.3145}$
odd targets must have positive discrepancy $W_{t-1}-(48/5)W_t$.
Only the fixed coprimality restriction was used on the targets. The off-center
translates need not preserve primality or sevenfold primality.

## What this rules out

Every near-center mass satisfying the proposed estimate on those
windows would require the mean occupancy of the 14 nonzero terminal
errors to be at most $43/70$ times the central occupancy.
The averaging shows why uniformity of errors would go the wrong
way here. A possible repair is a half-open symmetric initial
error range containing exactly an octal power of multiples of $D$.
That removes this specific ideal-model imbalance. It does not by
itself prove the cut estimate or produce any new prime witness.


## Reproduction

Run the [finite controls](../04-computation/experiments/chan_pak_seven_cut_terminal.py)
from the repository root.

    python3 -B 04-computation/experiments/chan_pak_seven_cut_terminal.py

These verify the rational loss bounds, all 48 windows, the reversal
energy through eight bits and the alternating form for four two-bit
runs with every choice of the three spacers at 3, 5, 7 and 11.
The asymptotic claim uses the proof above.

Source SHA-256
`f2f2086d6f79f4c6928a2f4e5a89c057c93c182df048dc5e4846098c4096d3c5`.
Standard output SHA-256
`4efeaf1d028645c97d02737f6681c1ef5147c59a833f9c7da2d3b800c17814c9`.
