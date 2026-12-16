# Every eight-origin first failure through $10^{16}$ needs five payments

**FINITE-EXACT with the analytic and computational inputs of the [stride-four theorem](GILBREATH-STRIDE-FOUR.md).** Write $q_0=3,q_1=5,\ldots$ for consecutive odd primes, $g_i=(q_{i+1}-q_i)/2$, $Dg_i=|g_{i+1}-g_i|$, $W_n=(D^ng)_0$. At the first $W_n=h\ge2$ trace larger parents. Read the selected winner forward. The payment at date $j$ is the smaller parent at the step into row $j$. It equals the actual decrease in height.

Suppose $q_{n+1}\le10^{16}$ and the top half-gap of this winner is **eight**, the first origin left by the stride-four theorem. Then its successive distinct heights must be one of the following. Timings and directions are unrestricted in the test.

| Heights | Payments | Final height |
|---|---|---:|
| $8,7,5,4,3,2$ | $1,2,1,1,1$ | 2 |
| $8,7,6,5,3,2$ | $1,1,1,2,1$ | 2 |
| $8,7,6,5,4,3,2$ | $1,1,1,1,1,1$ | 2 |
| $8,7,6,5,4,3$ | $1,1,1,1,1$ | 3 |

The first two payments occur at dates 1 and 2. This is a **necessary list**. No existence is claimed. The [second grid and the mask argument](GILBREATH-EIGHT-WINDOWS.md) constrain the length, free turns and date of the next compulsory payment. The [Petersen examples](GILBREATH-EIGHT-TWINS.md) explain why a local free turn can still escape a charge.

## Seven cannot wait

Use $s$ for the last earlier wall one, $J=h+1$ for the selected height at $s$ and $k$ for its entrance date. Its support consists of the last $s+1$ gaps, all vertices above 3. The last payment is one at $s+1$. By the [two grid properties](GILBREATH-STRIDE-FOUR.md) in each band $k>R$ and on the $k$-gap core supporting the incoming height at $k-1$ the top gap bits do **not** have period four. In particular all possibilities with only even heights from date two to date $k-1$ fail. Indeed all skipped siblings on this part are even, so the [gcd identity](GILBREATH-ROUTE-GCD.md) makes the entire row two there even. Thus $(1+S)^4 g=0\bmod2$ on the core, with $S$ the forward shift. This also eliminates an unnoticed $6\to4$ payment of two anywhere within an otherwise even stretch.

The first drop is immediate. A 6 would require the pair $(8,2)$, exhausting residues modulo three on three prime vertices. A 4 is even and cannot drop again before entering $J$. A 5 would start with $(8,3)$. Until leaving it all first differences on its support are multiples of five, hence the gaps are all 3 modulo five. Four such gaps hit a multiple of five. Starting at 5 is impossible as its first gap is 1. Thus the 5 is left by row three. The only way to wait for $k>R$ is at 4 entered by row three, again excluded by stride four.

So the first pair is $(8,1)$ up to reversal. A free step at 7 requires another adjacent 8 or another adjacent 1, both impossible modulo three. A payment of three into 4 would require a new gap differing by three from its neighbor, again two successive equal nonzero gap residues modulo three. The possible triples at date two are therefore contained in
$$
\begin{array}{c|ccc}
7\to6 &(7,8,1)&(9,8,1)&(8,1,2)\\
7\to5 &(6,8,1)&(10,8,1)&(8,1,3).
\end{array}
$$
These are just integer possibilities before further prime tests. A 5 must occur **before** $k$, by the even stretch exclusion. If it is entered at date two and persists to row $k-1$, every row-two value on the core is divisible by five. Thus every first difference is $2\bmod5$ there, since one is 7. The new grid below excludes exactly this. Listing the remaining ways to reach $J\ge3$ proves the table.

## A unique sign word at named nested supports

**PROVED independently of the numerical cutoff for the four displayed profiles.** Retain the $s+2$ terminal prime bins $K_i$ in order, where $q_i=6K_i-1+2z_i$, $z_i\in\{0,1\}$. Supply the profile, payment dates, and the interval supporting the last cell **before** each drop from the entry into 5 through the entry into $J$. At most one terminal sign word works, even without the original source position or intervening directions.

Write $t$ for the date entering 5. Its incoming $t$-gap core contains $(8,1)$ up to reflection. For $t=2$ the two gap parities alternate. Otherwise all first differences on this core are 1 modulo six since the height 6 was entered at row two and its first pair of parents was 7 and 1. Again gap parities alternate. A repeated bin is present and pins a gap 1 and both endpoint signs. Propagate the alternating parities to recover all signs on the core by $z_{i+1}=z_i\oplus (g_i\bmod2)\oplus((K_{i+1}-K_i)\bmod2)$.

For every subsequent plateau of height $H$ entered at row $r$ by paying $m$, $D^{r-1}g$ is constant $m\bmod H$ throughout the support at the end of the plateau. Extend the known incoming interval one vertex at a time inside that support. Each of the two possible new signs gives an adjacent integer apex in the new $r$-gap window since folding preserves adjacency. At most one is $m\bmod H$. This is the [two-sided Collatz parity decoder](../../../research/gilbreath-six-collatz.md) used successively at 5, possibly 4, and possibly 3. The last plateau ends at $s$. Thus the reconstruction is unique or rejects. Whether a surviving reconstruction can be the actual prime list at arbitrarily large scales is open.

## The additional 5 test

For each band of [the original sparse grid](../../../research/gilbreath-six-sparse-grids.md), every packet of $R=2^l$ consecutive half-gaps up to the band's upper prime endpoint $X$ has a first difference other than 2 modulo five. This follows from a grid assigned by the packet's **first** prime, permitting one scan across increasing bands. Use the first $R'$ gaps with $R'=2^t$ the width in the starting band. Then $R'\le R$. Put $A=R'f$, with $f=10$ at $t=26$, $f=9$ at $t=24,25$, and $f=\lfloor0.34t\rfloor$ otherwise. In each case $2f<\log A$, so the [Montgomery–Vaughan bound in the original grid](../../../research/gilbreath-six-sparse-grids.md#3-certify-both-packet-properties-by-regular-grids-in-prime-value) gives span greater than $A$.

Use step $A-4096$ starting at 3 or one beyond the previous upper endpoint and include the first point at or beyond this band's upper endpoint. Each point $x$ supplies three consecutive primes in $[x,x+4096]$ with the required first difference of half-gaps. The first point at or after the packet start puts the entire witness in that packet. The [checker](gilbreath_eight_fives.cpp) uses the original deterministic twelve-base primality test within the same range below $2^{54}$. Run here with

    c++ -O3 -std=c++17 -pthread gilbreath_eight_fives.cpp -o /tmp/ge8f
    /tmp/ge8f 5

The 26,705,659 grid points gave the following results. The final column measures prime value from the grid point.

| Band exponent | $t$ | Step | Points | Worst offset |
|---:|---:|---:|---:|---:|
| 17 | 11 | 2048 | 16670 | 216 |
| 21 | 13 | 28672 | 21312 | 291 |
| 25 | 15 | 159744 | 70402 | 337 |
| 29 | 17 | 651264 | 312158 | 473 |
| 33 | 19 | 3141632 | 526852 | 493 |
| 36 | 21 | 14675968 | 972980 | 537 |
| 39 | 22 | 29356032 | 1757963 | 645 |
| 41 | 23 | 58716160 | 3676641 | 737 |
| 43 | 24 | 150990848 | 1961899 | 649 |
| 44 | 25 | 301985792 | 2003514 | 645 |
| 45 | 25 | 301985792 | 4090257 | 765 |
| 46 | 26 | 671084544 | 3756063 | 791 |
| 47 | 26 | 671084544 | 7538948 | 827 |
