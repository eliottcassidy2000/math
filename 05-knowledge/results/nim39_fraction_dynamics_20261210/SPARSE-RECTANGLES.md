# How many odd steps does an affine denominator synchronize?

**PROVED.** Let $Q$ be the classical accelerated Collatz parity code on the dyadic integers. Fix a positive odd integer $s$, an ordinary integer $b$, and a positive integer $m$. Use the inverse input section $F^{-1}(w)=sQ^{-1}(w)+b$, so the forward section is $Q((x-b)/s)$. Independently and uniformly choose two $r$-bit words $u,v$ of Hamming weight exactly $m$, and choose independent uniform $t$-bit upper words $Y,Z$. The four *output* addresses
$$
 u+2^rY,\quad v+2^rY,\quad u+2^rZ,\quad v+2^rZ
$$
are a losing Nim position. Let $P_{m,r,t}(s,b)$ be the probability that the four inverse images remain losing modulo $2^{r+t}$. Repeated heaps are included. Write $e=(m-v_3(s))_+$, $D=3^e$, and define $J(1)=1$, $J(3^e)=2\cdot 3^{e-1}$ for $e>0$. Then
$$
 P_{m,r,t}(s,b)=\frac1{J(D)}
 + O_{m,s,b}\left(\frac1r+
 \mathbf1_{D>1}\,2^{-\lfloor(t-1)/\max(1,\lceil\log_2 D\rceil)\rfloor}\right)
 \qquad(r\ge m,\ t\ge1).
$$
In particular the joint limit exists as $r,t\to\infty$ at **any relative rates**. Independent Haar upper words with complete dyadic equality give the same limit with error $O_{m,s,b}(1/r)$. Requiring $u\ne v$ and $Y\ne Z$ changes the probabilities by at most $1/\binom rm+2^{-t}$ whenever these choices exist.

| Number of odd steps $m$ in each prefix | Native $s=1$ | $s=3$ | $s=9$ | $s=27$ |
|---:|---:|---:|---:|---:|
| 1 | 1/2 | 1 | 1 | 1 |
| 2 | 1/6 | 1/2 | 1 | 1 |
| 3 | 1/18 | 1/6 | 1/2 | 1 |
| 4 | 1/54 | 1/18 | 1/6 | 1/2 |

Thus the two-odd rectangle experiment recovers 9 as the **least positive odd inverse scale** giving asymptotically complete synchronization. Adding a factor of three synchronizes the entire third layer, where the scale 9 retains only half. At fixed scale the limiting law is independent of the integer intercept. A complete explanation of global maximality at $(s,b)=(9,2)$ must accordingly use information outside this family. [Full energy search](SECTION-SEARCH.md) · [Two-odd column selecting the intercept](RATIONAL-CARRY.md)

## The high sections become a uniform family of distinct offsets

If the ones in $w$ occur at $i_1<\cdots<i_m<r$, let $A_w=\sum_{j=1}^m 3^{m-j}2^{i_j}$. The inverse branch identity is
$$
 Q^{-1}(w+2^r z)=3^{-m}\big(2^rQ^{-1}(z)-A_w\big).
$$
Write $s/3^m=p/D$ in lowest terms. Let $x_w$ be the canonical residue of $b-pA_w/D$ modulo $2^r$. After dropping these $r$ bits, the raw tail has the exact common slope $p/D$ and offset $n_w/D$, where
$$
        n_w=(bD-pA_w-Dx_w)/2^r\in\mathbb Z .
$$
On $0<pA_w-bD<2^r$ one has $-D\le n_w\le-1$. This event has probability $1-O_{m,s,b}(1/r)$: removing a fixed number of positions at the high end ensures the upper bound, and requiring the last selected position to exceed a fixed constant ensures the lower one. When $D=1$ the only good offset is $-1$.

For $D>1$ the residue $n_w$ modulo $D$ is $-p 2^{-r}A_w$. Partition the $r$ bit positions into complete intervals of length $J(D)$ and a final incomplete interval. Except with probability $O_m(J(D)/r)$, all selected positions occur in different complete intervals. Conditional on their ordered interval indices, their residues inside those intervals are independent and uniform. The last term $2^{i_m}$ of $A_w$ is uniform on the units modulo $D$ since 2 generates the units modulo a power of three (inductively $v_3(2^{2\cdot3^k}-1)=k+1$). The other terms give an independent multiple of three, whose addition preserves the uniform unit law. Multiplication by $-p2^{-r}$ permutes the units. Thus the good high offsets approach the uniform law on the $J(D)$ negative unit representatives in $[-D,-1]$, in total variation at rate $O_{m,s,b}(1/r)$. The probability that two independent good offsets coincide differs from $1/J(D)$ by $O_{m,s,b}(1/r)$. This argument uses the actual high sections, retaining the low raw residue and its carry.

## From equal offsets to a four-heap test

The two copies of each low raw prefix cancel in the four-way XOR. If $n_u=n_v$ their two tail functions coincide and the rectangle survives identically. For two different good offsets put $c=(n_v-n_u)/D$. It is a rational noninteger with $|c|<1$. The candidate high derivative has law $X\oplus(X+c)$ for a Haar $X$, since multiplication by $p/D$ preserves Haar measure. The two rows at $Y,Z$ have independent copies of this law. It is atomless at infinite precision. Indeed for a prescribed output difference $d$, the identity $c=d-2(X\mathbin{\rm\ AND}d)$ fixes infinitely many bits of $X$ when $d$ has infinite support and forces $c$ integral when $d$ is finite.

At finite precision each current carry after dropping $j$ bits has denominator $D$ before reduction and numerator a nonzero integer with absolute value less than $D$. This follows by subtracting the two low representatives from $c$ and dividing by $2^j$. Nonintegrality is preserved. A run of $L=\lceil\log_2 D\rceil$ equal source and target bits would make that numerator divisible by $2^L$, which is impossible. Every possible $t$-bit derivative therefore contains at least $\lfloor(t-1)/L\rfloor$ ones below its top bit. The same AND identity modulo $2^t$ fixes the source bits at all those places, so every atom has probability at most $2^{-\lfloor(t-1)/L\rfloor}$. Its collision probability is bounded by its largest atom. Adding the exceptional prefix probability proves the estimate. These rectangles sample two independent high words after sharing their low prefixes; in a uniformly chosen arbitrary losing four-heap position the same conditioning has a different weight.
