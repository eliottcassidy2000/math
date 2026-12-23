# Exceptional intervals with the Chan–Pak transfer kept intact

**PROVED using the linked constructions.** Fix $0<\epsilon<1/2$ and
an integer $d\ge1$. There are a finite set of primes $S_d$ and constants
$\eta,\lambda,c>0$ such that for every sufficiently large real $X$, every
$m\le X^\lambda$ avoiding $S_d$ and every unit class $z\bmod m$, at least
$$
                        \frac{X^{1.258\epsilon}}m
$$
distinct integers
$$
      X\le N\le X+X^{1/2+\epsilon},\qquad N\equiv z\bmod m
$$
have all of the following properties.

1. No prime $\le X^\eta$ divides $N$.
2. At **both** $N$ and $7N$ there are $\gg_{\epsilon,d}(\log X)^{d+1}$
   distinct ordered pairs of primitive tournament ports with content
   $G=1$ on both sides and discrepancy exactly zero. In either lane the
   pairs are obtained by transferring the same blocks across the cut,
   preserving each summand separately.
3. At each answer there are at least $X^c$ nonisomorphic strong tournaments,
   with orders $O_{\epsilon,d}(\log X)$. The inputs to the join need not
   themselves be strong.

The modulus one is allowed. Thus in this regime **no interval lies wholly
in the exceptional set**, even after restricting the candidates to an
allowed progression and requiring the indicated multiplicity. The number
of types is fixed before taking $X$ large. Neither the modulus range nor
the roughness exponent is uniform in it. No assertion at an individual
prescribed prime follows.

The [fixed-length sampling application](erdos142-sparse-transferred-lengths.md) uses this gap bound to restrict the lengths queried in the progression problem. It only transfers proximity of integer lengths.

## Inheritance and the change of scale

The [paired central sieve](chan-pak-paired-central-sieve.md) obtains
polynomial multiplicities in a dyadic interval. The [local sevenfold
construction](chan-pak-local-sevenfold-counts.md) controls even
constant multiples of the square-root scale for ordinary counts. Those
counts do not require a large family of transfers at each target.
A large family at a common error [can miss zero entirely](chan-pak-realization-at-a-prescribed-answer.md#three-exact-coordinates-and-every-binary-class-of-the-last-error).
Here the previously unused quantity is the number of **movable singletons**.
It controls the modulus that makes the exact projection injective.
The [finite four-vertex test](chan-pak-movable-four.md) separately
measures the prime exceptions of a small transfer library.

Keep the four appendages in the paired sieve, with $(P(1),P(2))$ as follows.

| answer | left | right |
|---|---|---|
| $N$ | $(1,16)$ | $(2629,41396)$ |
| $7N$ | $(77,1048)$ | $(239,4424)$ |

Their products across the cut are $(A,D)$ and $(7A,7D)$, where
$A=2629=11\cdot239$ and $D=662336=64\cdot79\cdot131$. Start with a
single left root and a variable strong right core of port $(h,u)$.
A port records the Hamilton count and the ordered two-path count with
the first path possibly empty and the second starting at the root.

Take the first $d$ [independent strong blocks](chan-pak-independent-movers.md)
of counts $(H_i,K_i)$ and $L$ singletons of counts $(1,2)$.
Write $t_i$ for their nonsingleton multiplicities. Put
$$
        a=A\prod_i H_i^{t_i},\qquad
        b=2D\,2^L\prod_i K_i^{t_i}.                              \tag{1}
$$
Ordinally append the assigned blocks and then the fixed appendage to
each core, keeping the original root. The [one-edge join](chan-pak-prime-port-matching.md#a-port-and-a-scale)
adds a left sink, places the converse of the right input after it and
reverses the edge between the roots. Its Hamilton count is the sum of
the product of first coordinates and twice the product of second
coordinates. A block multiplies a port by its two counts componentwise.
Consequently the two **actual integer** answers are
$$
       N=ah+bu,\qquad 7N=7ah+7bu                                 \tag{2}
$$
for every allocation. In particular $e=0$ in the final ports, even
when all movable blocks start on one side.

## 1. Use the free scale to recover the right core

Let $S_d$ consist of 2, the fixed primes $S$ of the independent-block
lemma and the prime factors of the $H_i,K_i$. Take every $t_i$ a
positive multiple of $396=\operatorname{lcm}(4,12,18,22)$, of size
$\asymp_{\epsilon,d}\log X$, small enough that
$$
        \prod_i H_i^{t_i}\le X^{\epsilon/8},\qquad
        \prod_i K_i^{t_i}\le X^{\epsilon/8}.
$$
Choose $L$ the smallest nonnegative multiple of 396 making $b\ge2\sqrt X$.
Then $L\asymp\log X$ and $2\sqrt X\le b<2^{397}\sqrt X$.
The constants are immaterial for this asymptotic claim.

The coefficients are coprime, $a$ odd, $b$ even. At $5,13,19,23$,
if neither vanishes then $a+b\equiv A+2D\ne0$, by the multiple of 396
and direct reduction. If either vanishes the other is a unit.
Write $H=X^{1/2+\epsilon}$ and choose
$$
                       U=X/b,\qquad W=H/(3b).
$$
We have $U\asymp \sqrt X$, $W\asymp X^\epsilon$ and eventually
$X^{\epsilon/2}\le W\le U$. Apply the
[one-sided sieve](chan-pak-fixed-coordinate-edits.md#a-single-varying-port-with-a-power-sized-modulus)
with $\delta=\epsilon/2$, $S'=S_d\setminus\{2\}$ and residue $z$.
It yields at least $W^{1.258+\xi}/m$ distinct primitive right ports
for fixed $\xi>0$, with $U\le u\le U+W$ and $0.8\le h/u\le0.9$.
Here $h,N$ are rough through $X^\eta$, $u$ is a unit at $S'$ and the
ordinary right two-slot count is a unit at $S'$ outside $3,17,37,61$.

For every such port,
$$
 X\le bu\le X+H/3,\qquad 0<ah\ll X^{1/2+\epsilon/8}=o(H).
$$
Moreover $0<h<b$ since $u\le2X/b<b$. Given $N$, reduce (2) modulo
$b$ to obtain the unique possible $h$ in this range. Now $u$ is
determined by subtraction. Thus **none of the right ports coalesce
upon projection**. The strict exponent margin absorbs the constant in
$W\asymp X^\epsilon$. Reduce $\lambda$ if necessary so that
$\lambda<\epsilon/2$. This proves the lower bound on different targets.

The same argument can be used backwards at any prescribed integer $P$.
Compute $h=[a^{-1}P]_b$ in $[0,b)$ and $u=(P-ah)/b$.
These two numbers are forced for this template. A single failure of
the scale, slope or port test disqualifies this choice of coefficients
only. In particular fixing $u$ modulo the small places in the sieve can
exclude admissible integers. Varying the coefficients or the port
library is essential to any pointwise application.

## 2. What survives every transfer

All $H_i$ are coprime to all $K_j$ and to the fixed second multipliers.
All $K_i$ avoid the fixed first multipliers on **both** sides. Within
each fixed appendage the two counts are coprime. The variable first
count $h$ avoids every fixed prime for large $X$, and $u$ avoids all
odd first multipliers. Both final port gcds are therefore one.
For ordinary content, any prime dividing $G$ divides both ordinary
counts and is at most the order by the
[content criterion](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember).
The variable $h$ is rough beyond the order. Every prime acquired in
the first count by appending blocks avoids the second count, by the
unit tests above and the avoidance of $3,17,37,61$ by all first
multipliers. The left root alone starts with ordinary counts $(1,2)$.
This proves $G=1$ throughout.

At each answer choose independently how many copies of each type and
how many singletons go left. Divide the first left coordinate by the
known fixed multiplier. Private prime valuations read off all $d$
nonsingleton choices, and the second coordinate then determines the
singleton count. This gives
$$
                    (L+1)\prod_i(t_i+1)
$$
distinct ordered port pairs in each lane. The opposite port recovers
the complementary choices too, with the core held fixed.

The left root reaches every vertex, using the extra sink to reach the
right root. Every other vertex can reach the right root and cross back,
since the right strong core is last after taking converse. Thus the
output is strong. Put all movable blocks on the left, vary the order
of the singletons and copies of type one, and keep the remaining
types in a fixed suffix. Deleting the original left root recovers the
ordered strong components, hence the word before that suffix. In the
unmarked host this root has indegree one. There are at most three
such vertices since $r$ of them support $\binom r2$ internal arcs.
Thus at least
$$
                     \tfrac13\binom{L+t_1}{t_1}
$$
isomorphism classes occur. This exceeds $X^c$ for some fixed $c>0$,
since both counts are $\gg_{\epsilon,d}\log X$. These host and port
bounds count different objects and are not multiplied.

## 3. Scope of the exceptional-set estimate

Let $E_d$ consist of integers missing the stated simultaneous
multiplicity and host bounds, with constants adjusted to use $N$
in place of $X$. For any fixed allowed modulus and unit class, the
gaps between consecutive successes in $[X,2X]$ are
$O_{\epsilon,d}(X^{1/2+\epsilon})$ in integer height. The same bound
holds uniformly for the allowed growing moduli, by applying the
theorem at each left endpoint. Successful targets may also be
required to avoid primes through $X^\eta$. A dense exceptional set
can still have this gap property. In particular this gives no
$o(\pi(X))$ bound for prime exceptions. At the endpoint
$\epsilon=0$ the free width $W$ is bounded, so the suffix and the
switch estimates give no such conclusion.

**Reproduction.** The analytic part uses the four appendages, ordinary
multiplicative profiles, the equal-weight edits and the one-sided
sieve. The finite inputs are reproducible from the repository root.

```sh
python3 -B 04-computation/experiments/chan_pak_paired_central.py
python3 -B 04-computation/experiments/chan_pak_primitive_port_growth.py
python3 -B 04-computation/experiments/chan_pak_independent_movers.py
python3 -B 04-computation/experiments/chan_pak_fixed_coordinate_edits.py
```
