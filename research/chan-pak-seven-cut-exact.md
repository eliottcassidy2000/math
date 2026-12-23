# Many exact zeros in the original seven-cut box

**PROVED.** Fix $0<\alpha<1/3$ and take $c=1$ or $7$. There
is $\eta>0$ such that for all sufficiently large real $X$ there
are at least
$$
            X^{3(1-\alpha)/4+0.129\alpha-o(1)}
$$
different integers $N\in[X,2X]$ divisible by $c$, with $N/c$
having no prime divisor $\le X^\eta$, such that the
[original unmodified seven-cut ensemble](chan-pak-centered-comparison-rank.md#a-conditional-theorem-for-every-prescribed-prime)
has
$$
                  W_t(N)\ge X^{0.258\alpha} .
$$
Here $W_t$ counts **distinct right addresses at exactly $e=0$**.
Both ports are primitive, both inputs are strong with $G=1$, and
the right one is the prescribed canonical one-apex word. We use
the original size, slope and real-window tests at the resulting
integer $N$, extending the definitions to odd integers. At
$\alpha=1/4$ the exponents are $0.59475-o(1)$ and $0.0645$.

This strengthens the [one-apex target count](chan-pak-zero-fiber.md#many-targets-with-a-large-exact-central-fiber)
in the direction of the actual narrow test, including **full**
right primitivity and a power margin to pay for the logarithmic
loss. We drop that result's separate roughness condition on
the right first coordinate. The two cases of $c$ are separate,
unlike the [paired result with general appendages](chan-pak-paired-central-sieve.md).
The targets need not be prime or seven times prime.

## 1. A positive fraction of fully primitive binary addresses

Set $T=X^\alpha$, $Y=X/T$. Take a full binary cylinder with
$v\in[0.50Y,0.52Y]$ and the low-first complemented fraction
$\theta(v)$ of $v-1$ in $[0.741,0.743]$. One can choose such
a cylinder leaving $\log_2 Y-O(1)$ contiguous free bits. Split
at a word length boundary if necessary and take an aligned
subinterval of length comparable to $Y$ for $v-1$, then fix a
constant number of low bits for the slope. This forces $v$ odd
and both endpoint conditions. Write $b=b(v)$ and use the
[slope formula](chan-pak-prescribed-partner-density.md#2-working-backwards)
to get $0.74\le b/v\le0.75$ eventually.

First condition on the single fixed progression
$$
         v=0\bmod(5\cdot13\cdot19\cdot23),\qquad v=1\bmod7 .
                                                               \tag{1}
$$
It has fixed positive density. We claim that among these words
a positive fraction have $G=1$, $\gcd(b,v)=1$ and $7\nmid b$.

For fixed $P\ge23$ test content and primitivity through $P$ and
$7\nmid b$. Denote the event by $E_P$. By the
[fixed-place calculation](chan-pak-seven-cut-terminal.md#counting-the-lost-shifts),
the limiting conditional probability $a_P$ of $E_P$ is at least
$$
 \frac23\frac45\frac{12}{13}\frac{18}{19}\frac{22}{23}\frac67
 \left(1-\sum_{m\ge11}(m^{-2}+m^{-5})\right)>0.34 .
$$
Indeed the six explicit factors ask for nonzero $b$ at these
primes. At any other odd prime the zero-vector failure costs
$\ell^{-(\ell-1)/2}$ and the two-coordinate failure costs
$\ell^{-2}$. The sum in parentheses is bounded using the
integrals from 10. Content failures above $P$ cost $o_P(1)$
in the iterated limit by the
[full content law](chan-pak-universal-content-density.md),
since (1) costs a fixed factor.

The remaining common primes of $b,v$ are handled in four ranges.

1. From $P$ through $Y^{0.23}$ use the
   [four-block estimate](chan-pak-seven-cut-terminal.md#a-moving-prime-estimate-using-four-blocks)
   with residue zero. The unconditional cost $O(P^{-0.05})$
   still tends to zero on conditioning on (1).
2. For $Y^{0.23}<\ell\le Y^{0.47}$ charge **all** words in $E_P$
   with $\ell\mid v$. Conditional on (1), their cost summed over
   these primes is at most
   $a_P\log(47/23)+o(1)<0.72a_P+o(1)$.
   Indeed the [relative endpoint estimate (3)](chan-pak-seven-cut-terminal.md#large-prime-divisors-after-the-content-test)
   holds with the additional fixed tests on $v$ and $b$.
   For a nonzero slot character these introduce only linear twists
   beyond the fixed profiles. For a pure address test one counts
   progressions modulo a fixed modulus times $\ell$. The error is
   $O_P(1/Y)$ per class here. This proves the relative estimate
   before summing, with $P$ fixed.
3. For $Y^{0.47}<\ell\le Y^{0.51}$ drop $E_P$ altogether.
   The cost conditional on (1) is at most
   $\log(51/47)+o(1)<0.083+o(1)$ by progression counting.
4. If $\ell>Y^{0.51}$ divides both coordinates, $b/v$ in lowest
   terms has denominator $O(Y^{0.49})$. There are $O(Y^{0.98})$
   such fractions in $[0,1]$. Each is within $O((\log Y)/Y)$
   of $\theta(v)$, and the fractions $\theta(v)$ are **distinct**
   on a grid of spacing $\asymp1/Y$ because the cylinder fixes the
   length. So all these primes together remove $o(Y)$ words.

In particular $0.28\cdot0.34-0.083>0.012$. Choose $P$ sufficiently
large, then $X$ sufficiently large depending on $P$. This proves
the claim. The last range uses equality to the actual $b$, which
is why it does not by itself handle the shifted terminal errors.

## 2. Sieve the left port after fixing the right one

Use the left raw library in the
[paired sieve, §§2–4](chan-pak-paired-central-sieve.md#2-two-large-libraries-with-a-long-free-suffix),
with the following explicit choices. Replace its scale by $T$
and its interval by $[0.80T,0.81T]$, keeping $0.8\le h/u\le0.9$.
There are $L\ge T^{1.258+\xi}$ distinct raw ports for some
fixed $\xi>0$, before filtering. The change to a fixed relative
width costs a bounded factor in the guard scale. We do **not**
append the paired scaling blocks.

Use the same fixed set
$S=\{3,5,7,11,13,17,19,23,37,61,79,131,239\}$, increasing the
precision at seven to 49. Of the $\gg Y$ good right addresses from
§1 keep a most frequent residue pair $(b,v)$ at this fixed modulus.
This retains $\gg Y$ addresses. Prescribe $h,u$ units as follows.

* At $5,13,19,23$ take both equal to one. By (1), $hb+2uv$
  is a unit there.
* At seven take $h=1$ and choose a unit $u\bmod49$ such that
  $hb+2uv$ is a unit for $c=1$ or exactly $7\bmod49$ for $c=7$.
  This is possible since both $v,b$ are units.
* At each remaining prime take $h=1$ and a unit $u$ avoiding
  the at most one forbidden value for $hb+2uv=0$ if $v$ is a
  unit. Otherwise the height is automatically a unit.

All are allowed by the [box construction](chan-pak-realization-at-a-prescribed-answer.md#the-finite-tests-and-the-real-box).
In particular seven is outside the exceptional guard primes and
higher fixed precision there uses just the first slot and address,
with first-slot coefficient a unit. Its bounded-order switch
contracts just as at seven by the adjacency term, or use the
[fixed precision estimate](chan-pak-universal-content-density.md#the-fixed-places).
We need no extra two-slot unit conditions at the fixed primes,
since $h$ is already a unit there.

For precision, here is the neighbor count. Fix $R_0$ large,
containing $S$ below it. An eligible left vertex satisfies those
fixed tests and $h\ne0$ at the other odd primes through $R_0$.
Delete the eligible vertices with common primes above $R_0$ in
$(h,u)$, or common primes above $R_0$ through $k^2$ in $(h,P(2))$,
where $k$ is the number of free alphabet blocks. These deletions
cost at most $(C/R_0+o(1))L$ by the two-row and neutral-edit
bounds in the paired proof. They give primitive strong content-one
left inputs.

Fix a good right vertex. The row $(b,2v)$ is primitive. In
$(h,u)$ the eligibility and height tests at odd primes through
$R_0$ outside $S$ exclude at most two lines through zero, so the
joint local survival is at least $(1-1/\ell)^2$. At higher primes
one line is excluded. The same dimension-one lower sieve as in
[the paired proof](chan-pak-paired-central-sieve.md#4-sieve-the-neighbors-of-a-fixed-vertex-in-both-directions)
gives at least
$$
      c_1 L\,V(R_0,z)/(\log R_0)^2,\qquad
      V(R_0,z)=\prod_{R_0<\ell\le z}(1-1/\ell),\quad z=X^\eta
$$
eligible neighbors with no prime in $(R_0,z]$ dividing $hb+2uv$,
for sufficiently small fixed $\eta>0$. The free suffix has
length $\gg_\alpha\log X$, so its distribution level remains a
positive power of $X$.

Conversely, for any deleted left vertex, bound its degree into
**all** right words in the cylinder, dropping the right tests. If
$(h,2u)$ vanishes at any sieving prime the degree is zero.
Otherwise the [one-apex digit estimate](chan-pak-carry-sieve.md#1-a-digit-estimate-uniform-in-all-the-exterior-bits)
gives uniform pairs $(b,v)\bmod d$ with error $O(Y^{-\kappa})$
per cell for odd $d\le Y^\gamma$ and small fixed positive
$\gamma,\kappa$. A pure address phase uses interval counting.
Thus the normalized remainder for divisibility by squarefree $d$
is $O(d^2Y^{-\kappa})$. Applying the upper half of the same sieve
after decreasing $\eta$ gives degree at most $C_1 Y V(R_0,z)$.
Fix $R_0$ large before $X$. Subtracting these lost degrees leaves
$\gg LY/\log X$ edges. For each, $N=hb+2uv$ and $N/c$ has no
prime divisor through $X^\eta$.

## 3. All original tests and the number of distinct targets

The boxes give
$$
 1.0368X\le N\le 0.81\cdot0.52(2+0.9\cdot0.75)X<1.13X .
$$
Thus $N^\alpha/2\le u\le N^\alpha$. Also
$$
 1\le\frac{v(2u+3h/4)}{N}
   =1+\frac{3/4-b/v}{2u/h+b/v}<1+1/200 .
$$
Consequently every counted edge is in the exact **original**
real window. It satisfies every divisibility and error test since
$b_0=b$ and $e=0$. At a fixed target, $v$ recovers $b$ and the
unique $h\equiv Nb^{-1}\bmod 2v$ since $h<2v$, hence $u$.
No two edges at a fixed target reuse $v$.

For clarity discard the words with a constant run longer than
$\lceil12\log_2 n\rceil$ at cost $O(LY n^{-11})$ for word
length $n=\log_2 Y+O(1)$. The remaining multiplicities $A(N)$
satisfy
$$
  \sum_N A(N)\gg LY/\log X,\qquad
  \sum_N A(N)^2\le L^2 2^{t_0}Y^{1+o(1)},\qquad
  t_0=\lceil n/4-0.129\log_2 T\rceil .
$$
The second estimate is precisely the
[reversal collision bound](chan-pak-zero-fiber.md#the-divisor-forced-by-a-collision).
It needs $L\ge T^{1.258}$ as an upper bookkeeping size, the
run bound, $h,u\asymp T$, primitivity and $h\mid v-v'$ in a
collision at fixed left port. It also holds for subsets of the
allowed pairs. In particular the two contributions before the
last Cauchy–Schwarz are bounded by $L4^w/T$ and
$TY^{1/2+o(1)}2^w$ up to logarithmic factors, with
$2^w\le n^{O(1)}Y^{1/2}T^{0.258}$. Both are at most
$LY^{1+o(1)}$. No roughness assumption on $b$ is used in this
step.

Discarding targets with fewer than $T^{0.258}$ edges costs
$O(X T^{0.258})=o(LY/\log X)$ by the strict power margin.
Cauchy–Schwarz leaves at least $Y^{3/4-o(1)}T^{0.129}$ different
targets. This proves the stated exponents. The argument starts
with addresses and generates targets. It gives no lower bound at
a particular prime chosen in advance, and it says nothing about
the necessity of passing the seven signed tests on the way to
these exact hits.
