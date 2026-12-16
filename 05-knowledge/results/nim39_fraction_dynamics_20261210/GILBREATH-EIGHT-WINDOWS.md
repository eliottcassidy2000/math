# How a stretch of odd heights pays for its binary rank

**PROVED.** On **every** first Gilbreath failure of depth $n\ge268,992,510$, trace its larger parents and count through the last earlier wall one $s$.

* If at most $67,108,864$ of the selected heights in rows $0,\ldots,s$ are odd, **the same winner pays at least 8,192 odd tolls**. Arbitrarily many changes of direction are allowed. The source must then be at least $h+8192$ for terminal height $h$.
* For [the four eight-origin profiles](GILBREATH-EIGHT-FIVES.md), whenever they occur at those depths **without any upper cutoff**, the combined number of rows spent at five and three **through row $s$** must be at least the following.

| Distinct heights | Required rows |
|---|---:|
| $8,7,5,4,3,2$ or $8,7,6,5,4,3,2$ | 268,353,540 |
| $8,7,6,5,3,2$ | 268,402,690 |
| $8,7,6,5,4,3$ | 268,369,922 at five alone |

**FINITE-EXACT using the two new grids below.** Through endpoint $283,634,652,716,567$ every eight-origin first failure must spend **at least 34 rows at five**, including an internal turn between two free steps there. On the incoming core before the last plateau above the final height there must be a strictly positive payment **after date 64**. In particular for $8,7,5,4,3,2$ the exit from five is after 64, and for either profile skipping the intermediate four or ending at three the *entrance* into five is after 64. The tests use the prime sequence only on the specified packets.

These are necessary conditions. The number 8,192 applies only with the displayed occupancy bound. A long odd plateau can carry the required rank with very few payments.

## Consecutive orders have a common origin

Let $H_j$ denote the integer height of the winner at row $j$, $p_j=H_{j-1}-H_j$ its actual payment, and $[l_j,v_j]$ its gap support, $v_j-l_j=j$. Write $f_i=(q_i-1)/2\bmod2$ for consecutive odd primes starting at 3 and $P_m(x)=\binom xm\bmod2$ on all integer arguments. Use the [height interpolation formula (3a)](GILBREATH-SIGN-PRICE.md). The contribution of any consecutive interval $[a,b]$ of odd heights is
$$
 U(i)=\sum_{j=a}^b P_{j+1}(v_{j-1}+1-i),                         \tag{1}
$$
with $v_{-1}+1=v_0$ if needed. At $a=0$ this just chooses the harmless constant in the degree-one term.

The step that controls **arbitrary displacements** is to re-expand all these masks at the same origin $c=l_{a-1}$, or $c=v_0$ for $a=0$. Every summand vanishes on the $a+1$ vertices starting there. Indeed these are contained in the previous support for each term, where the argument lies between 0 and $j$. Therefore
$$
                 U(i)=\sum_{r=a+1}^{b+1} u_r P_r(i-c).           \tag{2}
$$
The missing low orders follow by triangular inversion, and the upper bound on the order is unchanged by translation or reflection. There is no assumption about cancellation, turn frequency, or the integers at the unused sites.

For dyadic width $B$, write
$$
 M_B(a,b)=1+\lfloor(b+1)/B\rfloor-\lfloor(a+1)/B\rfloor .
$$
For rows of $B$ successive bits aligned at $c$, the matrix of $U$ has binary rank at most $M_B(a,b)$. Indeed for $i-c=yB+z$, $0\le z<B$, each order $r=qB+w$ gives the product $P_q(y)P_w(z)$ by Lucas, also at negative arguments. A single quotient $q$ supplies only one row pattern up to scalar. At an arbitrary alignment the cost rises by **at most one for the whole interval**. In fact the high factors are then $P_q(y+C)$ or $P_q(y+C-1)$ for one fixed translation $C$, according to a carry in the starting column. Their XOR is $P_{q-1}(y+C-1)$ with $P_{-1}=0$. Thus they lie in one space of at most $M_B+1$ consecutive high orders. Differencing successive rows cannot raise either bound. With $d=b-a+1$ this gives
$$
                        BM_B\le d+2B-2.                         \tag{3}
$$
This is the binary decomposition used in the Nim calculations. A long sequence of swaps need not generate independent row patterns.

## Turning the bound into actual losses

Cut the winner at $s$, where $W_s=1$ and the selected height is $h+1$. Set $u=n-s$. The final unit is paid at $s+1$ and all later steps are free. These facts follow from [the last-one identity](GILBREATH-FIRST-FAILURE.md). Let $Y$ be the sum of (1) over all maximal odd intervals up to $s$, with constant chosen to agree with $f$ on the terminal support $[u,n+1]$. This agreement holds by interpolation on that support. Then
$$
              f_i=Y(i)+(h\bmod2)P_{s+1}(i-u),\qquad 0\le i\le n.
$$
Indeed on this prefix $f$ has Newton order at most $s+1$ because $W_{s+1},\ldots,W_{n-1}$ vanish. Its top coefficient is one, that of $Y$ is $H_s\bmod2$, and the difference vanishes on $[u,n]$. This is the [odd wall correction](GILBREATH-ODD-WALL-CLOCK.md).

Put $B=16,384$. At **every** alignment the [certified prime panel](GILBREATH-ALL-ENTRANCES.md#every-alignment-at-once) has adjacent-row difference rank $B$. Let $r$ count the maximal odd intervals, $L$ their total length, and $P$ the number of positive odd payments through $s+1$. We have $r>0$ since the correction alone costs at most two. Parity flips give
$$
           P=2r-(H_0\bmod2)-(H_s\bmod2)+1\ge2r-1+(h\bmod2) .
$$
Align at the origin of any one interval $I_*$. With $M_I=M_B(a_I,b_I)$, subadditivity gives
$$
 B\le 2(h\bmod2)+ \sum_I M_I+r-1
   <2(h\bmod2)+L/B+3r-1 \le L/B+3P/2+1 .
$$
Here (3) gives strict slack. Thus $L\le B^2/4$ implies at least 8,192 odd payments. This converts a shortage of odd **time** into real tolls, irrespective of the signs used to realize the folds.

In the four displayed profiles the isolated 7 at date one contributes only order two, erased on differencing rows. If five pays two directly into three, the two odd plateaus form **one** interval. It needs $M\ge B$. If $h=3$, only five remains inside the cut and $M\ge B-2$. Otherwise there are two intervals with $M_5+M_3+1\ge B$. Applying (3) gives the table. This argument does not require the first-failure endpoint to be below the finite grid range.

## A second grid to localize the cost to five

Use the same $s,J,k$ as [the proof of the four profiles](GILBREATH-EIGHT-FIVES.md). In each of the first eight endpoint bands of the [sparse grid](../../../research/gilbreath-six-sparse-grids.md) use $S=2^e\le s$ and a **new** intermediate width $R=2^l$ in the table below. Two tests hold.

1. Every packet of $S$ gaps contains a row-$R$ cell of height one. Hence $k>R$ as before. The incoming core of the selected height at date $k-1$ has $k$ gaps.
2. Every packet of $R$ gaps contains a consecutive sample of at most 512 prime vertices whose integer half-gap row 64 has gcd one and whose row-two **parity** word has binary rank at least six on complete eight-bit blocks at **all eight** alignments. The matrices here use the raw rows of the block array, without a further row difference.

The gcd is an integer test. By the [single-route gcd identity](GILBREATH-ROUTE-GCD.md), the gcd of $H_{k-1}$ and all payments at dates $65,\ldots,k-1$ equals one. In particular if only one such payment occurs, it is coprime to $H_{k-1}$. This excludes an entirely free stretch even if every step changes direction.

Let $t$ be the date of entry into 5 and $T$ the date of exit. On the $k$-gap core the sign word is of order at most two plus (1) for the **single** interval $[t,T-1]$. Indeed eight, six and four are even and the one seven is at date one. Taking $\Delta^3$ with $\Delta=1+\mathrm{shift}$ on bits gives exactly row-two gap parities. In (2) this kills the low orders and translates the remaining order range to $[t-2,T-3]$. At the alignment $c$ the rank is at most the number of consecutive quotient blocks met by this range. Rank six at width eight forces
$$
  \lfloor(T-3)/8\rfloor-\lfloor(t-2)/8\rfloor\ge5,
                  \qquad T-t\ge34 .                              \tag{4}
$$
This holds even when the entrance date has arbitrary binary weight.

There must also be a free turn **inside** the 5. Put $d_j=v_j-v_{j-1}$. For $t\le j<T$ write the summand of (1) as
$$
    P_j(v_{j-1}+d_j-i)+P_{j+1}(v_j+d_j-i)
$$
by Pascal. For the last summand we may artificially continue the preceding direction and adjust the unused $v_{T-1}$ accordingly. Adjacent terms cancel at a straight step, and at a turn the two adjacent translates combine to a single lower-order mask. Thus zero or one change in $d_t,\ldots,d_{T-2}$ would leave at most three masks. Each survives $\Delta^3$ as at most one mask, of rank at most two on eight-bit blocks, and one nonvanishing mask can be aligned to cost one. For reflected arguments choose the alignment making the low coordinate run from seven down to zero. This would give rank at most five at that alignment. At least two changes are necessary, of which at most one can involve the paid entrance step. The argument certifies a turn together with a **different** paid date. It does not charge the free turn itself.

## Certificate and reproduction

**FINITE-EXACT.** The [checker](gilbreath_eight_windows.cpp) used 1,011,968 small samples and 369 large samples. For each packet size $W=2^z$ use $A=W\lfloor0.34z\rfloor$. Every such packet has span greater than $A$ by $2A/\log A<W$ and the [original Montgomery–Vaughan test](../../../research/gilbreath-six-sparse-grids.md#3-certify-both-packet-properties-by-regular-grids-in-prime-value). Use grid points $3+j(A-m)$ through the band endpoint. The first grid point at or after the start of a packet lies close enough that its whole witness inside $[x,x+m]$ belongs to the packet.

* For $W=R$ take $m=\min(\lfloor A/3\rfloor,16384)$. Use the deterministic twelve-base primality test of the original checker. Try 80 consecutive primes, then 16 more at a time. Compute the gcd by ordinary differences and Euclid, and the ranks by binary elimination. The largest span is below the margin and fits the signed integer work array.
* For $W=S$ take $m=\lfloor A/3\rfloor$. As on [the earlier second grid](../../../research/gilbreath-six-sparse-grids.md), take $R+64$ consecutive gaps. Check that the whole remaining integer row becomes binary by depth $R$ and that at least one gap parity differs from that $R$ sites later. Since $\Delta^R=1+\mathrm{shift}^R$, this gives a one at depth $R$. Gaps fit in 16 bits by explicit check. The last column reports an upper bound on the depth reaching a binary row.

Use the bundled primesieve library built by [the original replay commands](../../../research/gilbreath-six-sparse-grids.md#4-results-and-replay) at the same revision. With $dir$ the build parent from those commands, run here

    c++ -O3 -std=c++17 -pthread -I"$dir/pc/lib/primesieve/include" gilbreath_eight_windows.cpp \
        "$dir/build/lib/primesieve/libprimesieve.a" -o /tmp/ge8
    /tmp/ge8 0 7 4 0
    /tmp/ge8 0 7 1 1

| $e$ | $l$ | Upper endpoint | Small count | Max offset | Large count | Max offset | Binary by |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 17 | 12 | 34136099 | 3126 | 1853 | 79 | 73167 | 176 |
| 21 | 16 | 645155309 | 2073 | 2394 | 66 | 1335046 | 224 |
| 25 | 18 | 11891268463 | 7640 | 2760 | 67 | 6086050 | 256 |
| 29 | 20 | 215187847783 | 34293 | 3330 | 67 | 27374966 | 320 |
| 33 | 22 | 1870358526871 | 63740 | 3508 | 30 | 118406241 | 368 |
| 36 | 24 | 16149760533493 | 120340 | 3684 | 30 | 510105996 | 528 |
| 39 | 25 | 67756520645549 | 252429 | 4244 | 15 | 1067842418 | 464 |
| 41 | 26 | 283634652716567 | 528327 | 4506 | 15 | 2229261474 | 528 |

