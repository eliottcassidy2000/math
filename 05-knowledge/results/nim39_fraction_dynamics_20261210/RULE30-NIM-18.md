# Eighteen extra dates and a three-bit collision test for Rule 30

**PROVED with finite-exact certificates.** At the single-seed center, the nonlinear block current agrees with the dyadic difference for **18 more dates** than support alone guarantees, at every dyadic duration $h\ge256$. The next bit always disagrees. This gives a rank tradeoff at every scale.

There is also an unconditional rank result on actual collision data. Take the four adjacent products at sites $-2,-1,0,1$. Keep the inner two and the XOR of the outer two. **These three bits together are nonperiodic.** Their dyadic differences have independent columns on every tail. They give arbitrarily large ranks in explicit bands using only nonlinear block currents from six nearby spatial positions. The three-bit result uses a seven-site strip and the physical left edge. It does not decide any of the [center prizes](https://rule30prize.org/).

## The exact first discrepancy

Use the isolated seed $a_0(x)=[x=0]$ and Rule 30
$$
 a_{t+1}(x)=a_t(x-1)\oplus(a_t(x)\vee a_t(x+1)).
$$
Let $N_t(x)=a_t(x)a_t(x+1)$, $h=2^i$, and $Qf(x)=f(x-1)\oplus f(x)\oplus f(x+1)$. Write
$$
 C_i(t,x)=\bigoplus_{j=0}^{h-1}(Q^{h-1-j}N_{t+j})(x),\qquad
 B_i(t,x)=a_{t+h}(x)\oplus a_t(x).
$$
We use the **physical** collision current even beyond $t=h-1$. By [THM-4210](../../../01-canon/theorems/THM-4210-rule30-lossless-dyadic-block-current-cartier-tree.md) or the [formal current identity](Rule30NimCurrent.lean),
$$
 C_i(t,x)\oplus B_i(t,x)=a_t(x-h)\oplus a_t(x+h).
$$
Omit $x$ at the center. Denote the first nonzero date of this difference by $d_i$.

| $i$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | $\ge8$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $d_i$ | 2 | 5 | 8 | 14 | 23 | 41 | 79 | 144 | $2^i+18$ |

For $t<h$ both sites lie outside the seed cone. At $t=h+s$, they have inward depth $s$ from the two fronts. In each moving frame the first 19 bits update autonomously, since one tick moves the edge outward by one and uses only the same and two smaller depths. See [THM-3458](../../../01-canon/theorems/THM-3458-rule30-right-edge-2-adic-odometer-and-moving-observer-boundary.md) and [THM-4047](../../../01-canon/theorems/THM-4047-rule30-left-front-affine-monodromy-clock.md). Both prefixes at date 512 agree with their values at 256. Determinism therefore repeats those prefixes at every positive multiple of 256. The depth-$s$ comparisons at dates $256+s$ through $s=18$ give the announced first disagreement. For example the [original binary table](RULE30-NIM-TABLE.md) on dates $0,\ldots,23$ requires no edge correction even at $i=5$. The same dates at $i=4$ require one correction, at date 23.

### Two rank tradeoffs

At any one scale put $d=d_i$. For $1\le r\le d+1$ form
$$
 H_r(F)_{ab}=F(d-r+1+a+b),\qquad 0\le a,b<r .
$$
The sum $H_r(C_i)+H_r(B_i)$ has ones on the antidiagonal and zeros before it. Therefore
$$
 \operatorname{rank}H_r(C_i)+\operatorname{rank}H_r(B_i)\ge r
$$
over the binary field. For linear complexity $L$ on the **first $d+1$ samples**, measured by the least order of a monic forward recurrence valid on every available window,
$$
 L(C_i)+L(B_i)\ge d+1.
$$
Otherwise the product of the two recurrences would propagate the first $d$ zeros of the difference through the last sample. Thus center periodicity with onset $T$ and period $p$ would force $L(C_i)\ge h+19-T-p$ for every $i\ge8$. Unbounded deficits $h+19-L(C_i)$ would suffice for center nonperiodicity.

Across any $m$ increasing exponents $i_1,\ldots,i_m$, take rows $t=d_{i_j}$ and columns $i_k$. The sum of the two tables is unit lower triangular because the $d_i$ increase strictly. The two ranks therefore sum to at least $m$, even for arbitrary completions below the diagonal. Under the same periodicity assumption the physical table alone would have rank at least $m-T-p$. These bounds do not select the center side of either tradeoff.

## Three collision bits force aperiodicity

Define the vector
$$
 F_t=(N_t(-1),\ N_t(0),\ N_t(-2)\oplus N_t(1)).
$$
A product has a second interpretation. It is exactly the falling-edge indicator of its eastern site,
$$
 N_t(x)=a_t(x+1)(1+a_{t+1}(x+1))
$$
over the binary field. Indeed when the eastern site is one, its next bit is one XOR its western neighbor.

**Theorem.** If the prefix of length $L$ of $F$ has period $p\ge1$ from date $T$, then
$$
 L\le16\max(T,2)+140p.                                           \tag{1}
$$

Here is the local implication, with a finite certificate below. Run two Rule 30 histories on the seven sites $-2,\ldots,4$, allowing arbitrary exterior inputs on both sides at each tick. Require equal $F$ throughout a comparison interval. Call a date marked when $N_t(-1)=1$ in both copies and the two copies agree at sites 3 and 4. **Between any two marked dates, inclusive, the histories agree at sites $-1,0,1$.** There are 4,096 ordered pairs of local states with equal observation, 7,920 directed edges, and 64 marked states. The intersection of forward and backward reachability from the marks has 362 states. None disagrees at those three sites.

To prove (1), set $T_0=\max(T,2)$ and suppose $L>16T_0+140p$. At least one date $a\in[T_0,T_0+p)$ has $N_a(-1)=1$. Otherwise the center is nondecreasing through the interval by periodicity. It has at most two constant stretches. By the [two-column left-rim decoder](../rule30_two_spatial_columns_finite_rim_decoder_20261211.md), a center stretch starting at $u\ge1$ has length at most $3u+7$. Applying this twice gives $L\le16T_0+35$.

Set $a_0'=a$. For $j=0,1,2,3$ let $a_{j+1}'$ be the first date congruent to $a$ modulo $p$ at least $2a_j'+7p$. Thus $a_{j+1}'<2a_j'+8p$ and $a_4'+4p<16a+124p\le16T_0+140p$. At each of the five groups of dates $a_j'+ip$, $0\le i\le4$, the two-bit label at sites 3 and 4 must repeat. Choose a repeat with starting date $u_j=a_j'+i_j p$ and lag $q_jp$, $1\le q_j\le4$, $i_j+q_j\le4$. Two groups $j<k$ have the same $q_j=q_k=q$.

Compare the history with its translate by $qp$. The two dates $u_j,u_k$ are marked and the observation agrees throughout. Consequently the columns at sites 0 and 1 agree with their translates on the entire interval. But
$$
 u_k\ge 2a_j'+7p\ge 2u_j+qp
$$
since $2i_j+q\le7$. The interval length exceeds the later start $u_j+qp$. The inverse rule recovers the two starting rows through site $-(u_j+qp)$, live only in the later one. This is the left-rim contradiction.

### An all-width rank consequence from physical currents alone

For every choice of distinct positive lags the differences of $F$ are linearly independent as vector sequences on every tail. A finite dependence, taking the largest lag, would give a common recurrence and hence eventual periodicity of the finite alphabet sequence.

There is also a finite-window version. Put $D_i(t)=F_{t+h}\oplus F_t$. Stack the three coordinates in the rows of
$$
 K_{i,r}=(D_i(t+j))_{0\le t<h+r,\ 0\le j\le r}.
$$
For **every** $r\ge1$ and $2^b=H\ge2r$, some $b\le i\le b+r+8$ gives rank $r+1$. Otherwise the [overlap argument](RULE30-NIM-SEAMS.md#proof-of-gluing) on that band gives a prefix of length $2^{b+r+9}$ with onset $T$ and period $2Hp$, $T+p\le 2^r$. Equation (1) bounds its length by $16\max(T,2)+280Hp<512H2^r$, a contradiction.

Every entry of this rank test is a sum of actual nonlinear block currents. To see this, let $\pi$ use the two inner sites and outer XOR on a field indexed by $-2,\ldots,1$. Commuting a single time step with a block gives
$$
 C_i(t+1,\cdot)+QC_i(t,\cdot)=N_{t+h}+Q^hN_t.
$$
For $0\le t<h$, the two off-center translates in $Q^hN_t$ vanish on the four sites except for two simultaneous ones at $t=h-1$, at the outer sites. Indeed the left edge and its first inward neighbor are one at every positive date. The right edge is one and its first inward neighbor toggles from zero, so is one at the odd date $h-1$. The two contributions cancel under $\pi$. Hence
$$
 D_i(t)=\pi\big(C_i(t+1,\cdot)+QC_i(t,\cdot)\big)\quad(0\le t<h).
$$
For $t=h+s$ in the test, $0\le s<2r\le h$, use $D_i(h+s)=D_i(s)+D_{i+1}(s)$. Only positions $-3,\ldots,2$ of $C_i$ through date $h$ and of $C_{i+1}$ through date $2r$ are used. In particular this rank theorem needs no linear edge reads or hidden labels as input. It is about the indicated sums and overlaps, not the rank of one unshifted center table.

### What three raw products lose

On five sites with four raw products, the equal-observation graph has 208 states. Its only component containing more than one vertex and admitting mutual reachability consists of the 32 identical pairs. Removing identical pairs leaves a directed graph without cycles except for six self-loops, on distinct pairs of the zero and two alternating rows. Thus two infinite histories with equal raw products eventually agree throughout or eventually freeze in those rows. Neither outcome is possible for distinct time translates of the single seed, by the two-column decoder.

For **three consecutive raw products** on four sites, this free-exterior method fails sharply. Read the words from west to east. The two controlled paths
~~~
1111  0000  1000  1100  0010  1111
1111  1000  0101  1101  1001  1111
~~~
start and end at the same state and have identical three-product histories. Every observed product is one at the start, so requiring recurrence of all falls cannot remove the ambiguity. The paths differ somewhere at each of the four sites. Concatenating either choice at every return, according to any non-eventually-periodic binary sequence, yields period-five products and four nonperiodic site traces. A periodic site trace would give an eventually periodic sequence on the distinguishing phase modulo five. This also defeats a test using only the first two raw products. The paths are controlled strips. Realization by a finite seed is not asserted.

## Exact checker

Run the following with ordinary Python 3 and assertions enabled. The first part tests the autonomous edge prefixes and all small exponents. The graph calculation enumerates every pair and every pair of independent exterior inputs. A state reachable from a mark and able to reach a mark lies on a permitted marked-to-marked walk.

~~~python
row = 1
first = {}
for t in range(513):
    if t in (256, 512):
        assert row & ((1 << 19)-1) == 1
        assert row >> (2*t-18) == int("1100100011100111100", 2)
    for i in range(9):
        h = 1 << i
        if t >= h and ((row >> (t-h)) ^ (row >> (t+h))) & 1:
            first.setdefault(i, t)
    row ^= (row << 1) | (row << 2)
assert [first[i] for i in range(9)] == [2, 5, 8, 14, 23, 41, 79, 144, 274]

def sons(z, n):
    return {((2*z+l) ^ (z | (z >> 1) | (r << (n-1)))) & ((1 << n)-1)
            for l in (0, 1) for r in (0, 1)}

def graph(n, obs):
    states = range(1 << n)
    out = [sons(z, n) for z in states]
    G = {(a, b): {(u, v) for u in out[a] for v in out[b] if obs(u) == obs(v)}
         for a in states for b in states if obs(a) == obs(b)}
    R = {s: set() for s in G}
    for s in G:
        for t in G[s]:
            R[t].add(s)
    return G, R

def reach(G, S):
    seen, stack = set(S), list(S)
    while stack:
        for t in G[stack.pop()]:
            if t not in seen:
                seen.add(t)
                stack.append(t)
    return seen

def raw(z):
    return z & (z >> 1)

def proj(z):
    m = raw(z)
    return (m & 6, (m ^ (m >> 3)) & 1)

G, R = graph(7, proj)
marks = {(a, b) for a, b in G if raw(a) & 2 and not ((a ^ b) & 96)}
between = reach(G, marks) & reach(R, marks)
assert (len(G), sum(map(len, G.values())), len(marks), len(between)) == (4096,7920,64,362)
assert all(not ((a ^ b) & 14) for a, b in between)

G, R = graph(5, raw)
diag = {s for s in G if s[0] == s[1]}
assert len(G) == 208 and len(diag) == 32
assert reach(G, {(0,0)}) & reach(R, {(0,0)}) == diag
U = set(G) - diag
assert {s for s in U if s in G[s]} == {(a,b) for a in (0,10,21)
                                        for b in (0,10,21) if a != b}
for expected in (26, 12, 8, 4, 0):
    U = {s for s in U if (G[s] & U) - {s}}
    assert len(U) == expected

def path(s):
    v = [int(z[::-1], 2) for z in s.split()]
    assert all(y in sons(x, 4) for x, y in zip(v, v[1:]))
    return v

a = path("1111 0000 1000 1100 0010 1111")
b = path("1111 1000 0101 1101 1001 1111")
assert list(map(raw, a)) == list(map(raw, b))
assert all(any(((x ^ y) >> j) & 1 for x, y in zip(a,b)) for j in range(4))
~~~
