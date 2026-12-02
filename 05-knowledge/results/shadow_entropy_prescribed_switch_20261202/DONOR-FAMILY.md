# One positive trajectory supplies both sides of a fixed septuple switch

**PROVED.** Start the positive $3x+1$ Syracuse map at $3\cdot2^{160}-17$. Twelve observations in its first 91 odd steps supply two fixed six-site tournaments. One provides the physical arc to reverse. The other provides the same rooted receiver for both height scales. For every $k\ge1$ there are two strong tournament hosts with the drops
$$
                  N_k+14\longrightarrow N_k,\qquad
                 7N_k+14\longrightarrow7N_k,\qquad
 N_k=2\,699\,441\,278\,066\,595\cdot2^k+739\,306\,089 .
$$
The two coefficients of $N_k$ are coprime. At $k=4$, all four endpoints have designated arithmetic types. The first drop is between primes and the second between seven times primes, with
$$
 p=43\,191\,061\,188\,371\,609,\qquad p+2,\qquad p+14
$$
all prime. The second higher endpoint is $7(p+2)$. The loss is the product $2\cdot7$ on disjoint unchanged induced subtournaments. The family makes no assertion about infinitely many prime values.

## From times to the marked edge

Let return $j$ mean the observation after $7j$ odd steps. The seven steps of the cycle based at $-17$ spend eleven factors of two. Starting at $-17+3\cdot2^{160}$ gives the exact return values
$$
             -17+3^{7j+1}2^{160-11j},\qquad 0\le j\le13 .
$$
To check this, each intermediate displacement is multiplied by $3/2^a$ at a step of valuation $a$. The displacement retains a higher 2-adic valuation than the next required division throughout the thirteen circuits, since $160>13\cdot11$. On the $65537$ clock the initial displacement is $3$ and the return multiplier is $g=61090$. Orient each pair from the first residue to the second when their forward difference is in $[1,32768]$. [Positive shadow construction](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md)

The donor uses returns $0,\ldots,5$ in chronological order. Its upper adjacency rows are $(28,37,24,2,10,29)$. Mark site 3 and reverse $1\to2$ to obtain lower rows $(28,33,26,2,10,29)$. The rooted kernel coefficients are $(23,24,10,2)$, where the marked ending count changes from 8 to 10. The unchanged induced subtournament on sites $\{0,1,3,4\}$ has two Hamilton paths starting at 4.

The receiver uses returns $8,\ldots,13$. Here $3g^8=38440\bmod65537$ and the chronological rows are $(50,48,11,19,36,12)$. Read its sites in the order $(2,5,4,1,0,3)$ to recover $(56,33,3,6,14,28)$, the same labelled board as the previously recorded displacement-one receiver. The marked receiver site is return 10. It starts seven paths. A relabelling suffices at this window; the two windows really are observations on the single start specified above. [Receiver profile](ROOTED.md)

Put the receiver apex last for the rooted-tail rule, giving rows $(48,33,3,7,14,28)$. Append the transitive tail specified by $Y$, then join the donor toward this receiver, with only the return-10-to-donor-site-3 arc reversed across the join. The **counted edit** in every host remains donor $1\to2$. The established transfer rule gives the landing register
$$
                P(Y)=2049+3304Y+207F(Y)+92(Y\bmod2)
$$
and the upper register $P(Y)+14$. Here $F(0)=0$, $F(2v+1)=F(v)$ and $F(2v)=F(v)+v+(v\bmod2)$. Both donors and the receiver are strong. The receiver remains strong with any nonzero tail since its last site beats the apex and its body beats the tail. The two strong sides have an arc in each direction in the join, so every full host is strong. [Marked join and binary-tail rule](../chanpak_absolute_entropy_27_31_33/TAIL.md)

## Tail words and proof at every index

For $D=2^m$, $0\le u<D$, let $c=D-1-\operatorname{rev}_m(u)$, using exactly $m$ bits. Splitting the recurrence at the suffix gives
$$
 F(Dt+u)=F(t)+ct+F(u)+[u<D/2](t\bmod2)\quad(m\ge1).
$$
In fact each zero digit in the suffix adds its incoming prefix plus its parity. The prefix coefficients sum to $c$. Only the first suffix digit can read $t\bmod2$, and at $t=0$ the constant is $F(u)$. Take $t=2^k A-1$ so its parity is one and $F(t)=F(A-1)$ by the trailing ones. Thus $P(D(2^kA-1)+u)$ equals
$$
 L A\,2^k+C+207F(A-1),\quad L=3304D+207c,\quad
 C=2049+3304(u-D)+207\big(F(u)+[u<D/2]-c\big)+92(u\bmod2).
$$
The same suffix applied to $7A$ multiplies the leading term by seven. It multiplies the constant by seven precisely when $207(F(7A-1)-7F(A-1))=6C$.

Use $m=17,\ u=64700,\ A=5949805$. The integer controls are
$$
 c=99713,\quad F(u)=49222,\quad L=453702479,\quad C=-229742469,
 \qquad F(A-1)=4681394,\quad F(7A-1)=26110556 .
$$
They satisfy the constant identity exactly. The two words are therefore
$$
 Y_k=779852840960\cdot2^k-66372,\qquad
 Z_k=5458969886720\cdot2^k-66372 .
$$
They yield $P(Y_k)=N_k,\ P(Z_k)=7N_k$ on $k+52$ and $k+55$ sites. At $k=4$ the actual drops are
$$
 43\,191\,061\,188\,371\,623\to43\,191\,061\,188\,371\,609,\qquad
 302\,337\,428\,318\,601\,277\to302\,337\,428\,318\,601\,263.
$$

The two upper registers can instead be aligned sevenfold in another family on these very same marked boards. Use $m=8,u=51,A=22229$, and apply the constant test with $C+14=-683445$. Here $L=856381$, $F(A-1)=18462$ and $F(7A-1)=109424$. This gives switches starting at $M_k$ and $7M_k$, where $M_k=19036493249\cdot2^k+3138189$, both dropping by 14. The lower-aligned pair and the upper-aligned pair solve different equations. Requiring both exact sevenfold alignments in the same pair with a fixed positive gap $d$ would force $7d=d$.

## Exact replay

From this directory run the following command. It extracts the single Python block below. The replay samples the 91 actual steps, checks the marked groups of vertices and the two transfer profiles, verifies the constants against the independent binary recurrence, and proves primality recursively by exhibiting an invertible residue of order $n-1$. Trial division handles the leaves.

~~~sh
sed -n '/^~~~python$/,/^~~~$/{ /^~~~/!p; }' DONOR-FAMILY.md | python3 -B -
~~~

~~~python
from math import gcd, isqrt, prod
from rooted_check import shadow, tail

x = 3 * 2**160 - 17
returns = []
for j in range(92):
    if j % 7 == 0:
        returns.append(x)
    odd_move = 3*x + 1
    x = odd_move // (odd_move & -odd_move)
assert returns == [-17 + 3**(7*j + 1) * 2**(160-11*j) for j in range(14)]
temporal = lambda xs: shadow.board([x % 65537 for x in xs], 65537)
up = temporal(returns[:6])
assert up == (28, 37, 24, 2, 10, 29)
lo = list(up)
lo[1] ^= 1 << 2
lo[2] ^= 1 << 1
lo = tuple(lo)
core = tail.Kernel(up, lo, 3, 23, 24, 10, 2)
assert tail.profiles(up)[3][:3] == (23, 24, 8)
assert tail.profiles(lo)[3][:3] == (23, 24, 10)
assert tail.endpoint_factor(core) == (27, 4)
right = temporal(returns[8:14])
assert right == (50, 48, 11, 19, 36, 12)
receiver = tail.reindex(right, (5, 4, 1, 0, 3, 2))
assert receiver == (48, 33, 3, 7, 14, 28)
assert all(tail.strong(rows) for rows in (up, lo, receiver))
seed = tail.signature(receiver, tail.profiles(receiver)[-1])
assert seed.starts == 7
chart = seed.transfer(core)
assert chart == tail.Transfer(2049, 3304, 207, 92, 14)
F = tail.inversions
for m, u, A, reg, slope, intercept in (
    (17, 64700, 5949805, 0, 2699441278066595, 739306089),
    (8, 51, 22229, 14, 19036493249, 3138189),
):
    D = 1 << m
    c = D-1-int(format(u, f"0{m}b")[::-1], 2)
    C = 2049 + 3304*(u-D) + 207*(F(u) + (u<D//2) - c) + 92*(u % 2) + reg
    assert (3304*D + 207*c)*A == slope
    assert C + 207*F(A-1) == intercept
    assert 207*(F(7*A-1)-7*F(A-1)) == 6*C
    for k in (1, 4, 33, 128):
        for scale in (1, 7):
            y = D*((scale*A << k)-1)+u
            assert chart.height(y, F(y)) + reg == scale*((slope << k)+intercept)
            if reg == 0:
                assert 12+y.bit_length() == k+(52 if scale == 1 else 55)
assert gcd(2699441278066595, 739306089) == 1
certificates = {
    43191061188371609: (3, [2, 2, 2, 31, 61, 2855041062161]),
    2855041062161: (6, [2, 2, 2, 2, 5, 7, 5098287611]),
    5098287611: (2, [2, 5, 13, 4729, 8293]),
    43191061188371611: (2, [2, 3, 5, 127, 11336236532381]),
    11336236532381: (2, [2, 2, 5, 19, 29832201401]),
    29832201401: (3, [2, 2, 2, 5, 5, 29, 5143483]),
    5143483: (2, [2, 3, 3, 285749]),
    43191061188371623: (3, [2, 3, 3, 3520201, 681638179]),
    3520201: (7, [2, 2, 2, 3, 5, 5, 5867]),
    681638179: (2, [2, 3, 13, 13, 672227]),
}
def prove_prime(n):
    if n < 10**6:
        assert n >= 2 and all(n % i for i in range(2, isqrt(n)+1))
        return
    a, factors = certificates[n]
    assert prod(factors) == n-1 and pow(a, n-1, n) == 1
    for q in set(factors):
        prove_prime(q)
        assert pow(a, (n-1)//q, n) != 1
p = (2699441278066595 << 4) + 739306089
for n in (p, p+2, p+14):
    prove_prime(n)
print("Two temporal windows, both registers, fixed drop 14, three primes certified.")
~~~
