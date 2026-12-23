# The fifth trace polynomial in a Chan–Pak transfer

**PROVED with finite certificates.** The movable four can be exchanged
for a different factorization of the same two-slot tensor. What changes
at the next slot is measured by the fixed points of the fifth trace
polynomial. One 847-digit prime $p$ and its multiple $7p$ each have at
least **18,338,484 distinct ordered pairs of primitive ports** at zero,
and more than $10^{391}$ nonisomorphic strong tournaments. The latter
count is separate. The two inputs to a join need not themselves be strong.

## A two-slot collision with sharp third reading

Use $P_T(z)$ for the number of covers in $z$ ordered path slots,
empties allowed, and $+$ for ordinal sum. The slot polynomial is integral,
has the parity of the order, vanishes at zero and multiplies under ordinal
sum by concatenation within each slot. See the
[slot conventions](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember).
Take strong blocks with the following polynomials. For the last two rows
there are at least two nonisomorphic choices each.

| block | $P(z)$ | $(P(1),P(2))$ |
|---|---|---|
| singleton $I$ | $z$ | $(1,2)$ |
| movable four $C$ | $z^4+4z^2$ | $(5,32)$ |
| six $D$ | $z^6+16z^4+26z^2$ | $(43,424)$ |
| nine $E$ | $z^9+20z^7+92z^5+94z^3+8z$ | $(215,6784)$ |

The [checker](../04-computation/experiments/chan_pak_golden_quintic_twins.py)
supplies explicit orientations. It counts by subset recursion at
$1,\ldots,|T|$, sufficient with the constant term by interpolation.
The multiset of outdegrees paired with the sums of the outdegrees
of outneighbors separates the two choices within each row.

Both $C+D$ and $I+E$ have profile $(215,13568)$ and order ten.
Define $D_5(z)=z^5-5z^3+5z$. Direct multiplication gives
$$
 \Delta(z)=P_{I+E}(z)-P_{C+D}(z)
 =2z^2(z^2-1)(z^2-4)=2z(D_5(z)-z).
$$
Indeed $D_5(t+t^{-1})=t^5+t^{-5}$ by binomial expansion. The fixed
points are $0,\pm1,\pm2$. The [archived trace polynomial](../05-knowledge/results/golden_quintic_recursive_colors_20261203/QUINTIC.md) places the golden ratio in a different fiber.
$$
 D_5(z)+2=(z+2)(z^2-z-1)^2.
$$
Thus $\varphi=(1+\sqrt5)/2$ is a double preimage of $-2$, and
$\Delta(\varphi)=-2\varphi(\varphi+2)$. This algebraic evaluation
detects the substitution. It is not a literal number of covers.
The factor $32=2^5$ in $P_C(2)$ comes from $16+16$, whereas the
quintic comes from two protected positive readings, parity and zero.
Modulo five $D_5(z)=z^5$, so the invisible readings exhaust the field.

For **any** two tournaments of the same positive even order agreeing
at one and two, the difference is divisible in $\mathbb Z[z]$ by
$2z^2(z^2-1)(z^2-4)$. To see the factor two, expand in falling
factorials. The coefficient at depth $j$ is the sum over unordered
partitions into $j$ nonempty vertex sets of the products of their
Hamilton counts. Each product is odd by Rédei parity, so equal-order
differences have all coefficients even. After dividing by two, the
remaining factors follow from the roots and parity. Thus $720$ is
the least possible positive third-reading difference, attained here.

There is also a direction for every intact substitution. In the
binomial basis the coefficients of $\Delta$ at depths $3,4,5,6$ are
$720,2880,3600,1440$ and all others vanish. Contract maximal visits
to a homogeneous block in any full Hamilton path. A fixed contracted
pattern with $j$ visits takes exactly the ordered nonempty $j$-path
covers of the block. Hence replacing $C+D$ by $I+E$ never decreases
the count. It increases it precisely when a contracted pattern with
three to six visits exists. For a one-edge join using these pieces
ordinally the two actual summands stay fixed.

## How the collision adds a third independent coordinate

Apply the [two seeds](chan-pak-exact-multiplicity.md#two-seeds-and-a-backward-test)
to $n$ copies of the common profile and $s$ singletons. The two
answers are $N,7N$, with
$$
                   N=187\cdot215^n+4992\cdot13568^n2^s .
$$
Resolve each copy as $C+D$ or $I+E$, then assign each constituent
separately across the cut. The factorization may change and any
pieces may move. Both products and thus $e=0$ survive identically.
All ports are primitive and of content one by the coprimalities
$$
 \gcd(215,13568\cdot312\cdot78\cdot3736\cdot1048\cdot224\cdot8)=1,
 \qquad\gcd(13568,17\cdot187\cdot77)=1
$$
and the two seed tests. The first two ordinary counts on each input
are coprime. The extra source and the reversed edge give strong hosts
as in that construction.

Resolve $z$ copies as $I+E$. Let $i,j,k,l$ count the $C,D,E,I$
pieces sent left. The left multiplier is
$$
 (5^a43^b,\ 2^{5a+3b+w}53^b),
 \qquad a=i+k,\quad b=j+k,\quad w=l-k.
$$
These exponents recover $(a,b,w)$ by unique factorization. Conversely
the right multiplier is determined by the total products. The image is
exactly the integer points of
$$
 0\le a,b\le n,\qquad -\min(a,b)\le w\le n+s-\max(a,b).
$$
Necessity uses $k\le\min(a,b)$ and
$z\le n-\max(a,b)+k$. For sufficiency take $k=\min(a,b)$,
$z=n-\max(a,b)+k$ and $l=w+k$. Consequently the number of distinct
ordered final port pairs **within this construction** in either lane is
$$
 \sum_{a,b=0}^n(n+s+1-|a-b|)
 =(n+1)^2(n+s+1)-\frac{n(n+1)(n+2)}3.
$$
With only the $C+D$ factorization and $s=0$ there are $(n+1)^2$.
The hidden coordinate $w$ changes the order of growth to cubic.

## Unmarked host count and two certified primes

Put every piece on the left. With $j$ resolved as $C+D$, permute
the $j,j,n-j,n-j+s$ components of types $C,D,E,I$ in any order.
Each $D,E$ independently has two choices. Delete the marked left
source to read the ordered strong components before the known fixed
suffix. This recovers the word including its letters. There are at
most three choices for the source in the unmarked host, since $r$
vertices of indegree one induce $\binom r2\le r$ arcs. Thus the
number of isomorphism types in each lane is at least
$$
 \frac{2^n}3\sum_{j=0}^n
  \frac{(2n+s)!}{j!^2(n-j)!(n-j+s)!}.
$$
All orders in one lane are the same for fixed $n,s$.

| $n$ | $s$ | digits of prime $N$ | port pairs per lane | hosts per lane | orders |
|---:|---:|---:|---:|---:|---|
|98|504|561|5,586,603|$>10^{272}$|1497, 1499|
|123|1110|847|18,338,484|$>10^{391}$|2353, 2355|

**FINITE-EXACT.** Run
`python3 -B 04-computation/experiments/chan_pak_golden_quintic_twins.py`
from the repository root with PARI/GP installed. It uses `isprime`,
checks both displayed bounds, directly enumerates the allocation image
for $0\le n\le6$, $0\le s\le5$, and verifies the seed data.

**Boundary.** This increases multiplicity at exact heights. The
two-parameter family itself has only $O((\log X)^2)$ answers through
$X$, so the collision alone cannot cover all prescribed primes.
