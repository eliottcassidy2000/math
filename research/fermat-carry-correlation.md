# The carry recursion has a uniform separation at half the rank length

**PROVED.** For $k=2^n$, $n\ge3$, write
$$
 q=2^k,\quad P=q+1,\quad N=q/(2k),\quad L=N/2,\quad
 i=2^{k/2}\pmod P,\quad J=1+i .
$$
Use signed binary weight $w$ modulo $P$. For **every** starting residue $r\ne0$ form a binary parity by the [recursive carry rule](fermat-rule90-tripling.md#2-the-exact-update-with-carries)
$$
 V_1(r)= w(r)\bmod2,\qquad
 V_{2s}(r)=V_s(r)\oplus V_s(3^s r).
$$
This includes nonunit starting residues. Each $V_s$ is the parity of the $s$ consecutive signed weights, equivalently the parity across the spatial XOR of the $s$ support words. Set
$$
 h(r)=\operatorname{popcount}(r-1)\bmod2
$$
on positive representatives, and
$$
                  B_s(r)=V_s(r)\oplus h(r)\oplus h(Jr).
$$

* At a prime $B_L$ is **constant**. Its value is $t\bmod2$ for $t$ in [the oriented two-term prediction](fermat-double-sign.md).
* At a composite **both bits occur at least $(q-16)/24$ times each** in $B_s$, at every positive block length $s$, including $L$. For lengths not powers of two take the chronological sum defining $V_s$.
* At $s=L$ the absolute difference from the constant case is therefore a positive fraction of **all** starting states. The same fractions hold on odd Rule 90 words after identifying signs and on rotation classes. In particular the first two distinct $B_L$ values suffice to prove deficiency of the original $N$-square Hankel matrix at **every** starting time, by the [rank theorem](fermat-rule90-tripling.md#3-full-period-exact-rank-and-the-actual-squaring-times).

For $n\ge33$ this gives a uniform sufficient target for exclusion. Show that $B_L$ takes both values without first deciding whether $P$ is prime. **OPEN.** The lower bound above is conditional on compositeness. Counting many hypothetical witnesses does not construct one.

## Why the separation is quantitative

Put $f(0)=0$ and $f(r)=(-1)^{h(r)}$ for $1\le r<P$. These are Thue–Morse signs with one missing site. The negacyclic shift gives $f(2r)=-f(r)$ for $r\ne0$. The [signed weight identity](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue) gives
$$
         V_s(r)=h(r)\oplus h(3^s r),\qquad
         (-1)^{B_s(r)}=f(3^s r) f(Jr).
$$
Hence it suffices to compare $f(x)$ with $f(ax)$, $a=3^s/J\bmod P$. For $a\in H=\langle2\rangle$ these agree up to a constant sign. At a prime $3^L=2^tJ$ by the signed prediction. At a composite $\langle3\rangle\cap\langle J\rangle=\{1\}$, while $JH$ excludes one since $J^2=2^{1+k/2}$ and $J$ has order $4k$. Consequently $a\notin H$ for every $s$. This uses the [Jacobi parity argument](fermat-early-pepin.md#5-all-orbit-intersections-including-the-collatz-branch).

Here is the needed **sharp additive correlation gap**, on the entire ring including nonunits. Define
$$
 C(d)=\sum_{x\bmod P} f(x)f(x+d).
$$
Then
$$
 C(d)=-(q-1)/3\quad(d\in H),\qquad
 \min_{0\ne d\notin H} C(d)=-(q+14)/6=C(13).                 \tag{1}
$$
The extremum concerns the additive correlation. We do not claim sharpness of the constant $1/24$ in the carry test.

Indeed changing the sign word $f(x)$ to either $f(ax)$ or $-f(ax)$ changes its lag-one correlation to $C(a)$. If $M$ sites differ, at most $2M$ adjacent products change, by at most two apiece. Thus
$$
             4M\ge C(a)-C(1)\ge(q-16)/6.
$$
Taking both signs proves the separation. The argument applies to any two invertible multipliers whose ratio is outside $H$. In particular uniform agreement to error strictly smaller than $(q-16)/24$ already certifies **exact** agreement up to a global sign. The shift identity ensures that the compared bit is constant on every $H$-orbit. Each such orbit on nonzero residues has size $2k$ since $2^k=-1$ even after reducing at any prime divisor.

## A transfer calculation for (1)

Let $A_k(t)$ denote the ordinary nonwrapping autocorrelation at displacement $t$ of the $q$ signs $(-1)^{\operatorname{popcount}(j)}$, $0\le j<q$, with $A_k(q)=0$. For $1\le d\le q$,
$$
 C(d)=A_k(d)+A_k(q+1-d).
$$
Put
$$
 B_0=\begin{pmatrix}2&0\\-1&-1\end{pmatrix},\qquad
 B_1=\begin{pmatrix}-1&-1\\0&2\end{pmatrix},\qquad
 R=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
$$
If $d-1$ has padded digits $e_0,\ldots,e_{k-1}$ least significant first, write $M=B_{e_0}\cdots B_{e_{k-1}}$. Splitting even and odd sites gives
$$
 (A_k(d-1),A_k(d))^{\mathsf T}=M(1,0)^{\mathsf T}.
$$
Indeed the even displacement doubles the shorter correlation and the odd one negates the sum at two neighboring displacements. Complementing the digits gives $q-d$ and conjugates $M$ by $R$. The two required lower entries therefore give $C(d)=\operatorname{tr}(RM)$.

Use $B_e=R^e B_0 R^e$ in this trace. The binary changes between digits insert swaps. At the closing seam **reverse** the test for a change because there is one extra $R$. The resulting cyclic word of swap indicators is the odd word $E$ of the carry rule, up to index convention. Let $r_1,\ldots,r_b$ be the positive spacings of its ones. Their sum is $k$ and $b$ is odd. Cyclically regrouping yields
$$
 \frac{C(d)}q=\operatorname{tr}\prod_{j=1}^b
   M(t_j),\qquad M(t)=\begin{pmatrix}0&1\\t&(t-1)/3\end{pmatrix},
 \qquad t_j=(-1/2)^{r_j},                                    \tag{2}
$$
since $(B_0/2)^r R=M((-1/2)^r)$. A single swap is precisely a rotation of the starting single one, i.e. $d\in H$, and gives the first value of (1).

### The extremal spacings

For $k\ge16$ the following finite rational comparisons suffice. All entries of a product are separately affine in each $t_j$, so a bound on a box follows from its vertices. Each parameter lies in $[-1/2,1/4]$. Each factor has maximum absolute row sum at most one, and every triple has it at most $1/2$ (eight vertices). Thus for $b\ge12$ the absolute trace is at most $1/8$. For $b=7,9,11$ the respective minimum vertex traces are $-51/512,-91/2048,-67/2048$.

For $b=3,5$ rotate a longest spacing to the first position. It is at least four, so $t_1\in[-1/32,1/16]$.

* At $b=3$, if one other spacing differs from two, its parameter is in $[-1/2,1/16]$. The minimum vertex trace over these boxes is $-141/1024$.
* At $b=5$, if one other spacing differs from one, its parameter is in $[-1/8,1/4]$. The minimum vertex trace is $-267/2048$.

All these lower bounds exceed $-1/6$. The remaining patterns are $(k-4,2,2)$ and $(k-4,1,1,1,1)$. Their traces are respectively
$$
               -1/6-7t_1/48,\qquad -1/6+17t_1/48 .
$$
Here $t_1=16/q$. The first gives the stated minimum, attained by $d-1=12$. The width $k=8$ is covered by direct enumeration. All finite bounds are reproduced below.

## What the recursion still has to do

A test at a single seed forgets its orientation under powers of two. Keeping the whole binary carry response restores the multiplier class with a gap independent of $n$. More precisely, the function $r\mapsto h(ar)\oplus h(r)$ modulo adding a constant distinguishes all unit cosets $aH$. This applies unchanged to the affine Collatz branch $z\mapsto(3z+1)/4$ centered at one, since its displacement multiplies by $3/4$ and $h(4r)=h(r)$. The Pythagorean odd-leg spine gives an actual bank of starts $2m+3$ once each over any $P$ consecutive spine addresses, with the zero residue omitted. This uses [the marked spine](fermat-spine-twins.md), without making any equidistribution assumption on a single orbit.

A direct sufficient condition for compulsory rank loss is now the strict inequality
$$
     \sum_{r\bmod P} f(3^L r) f(3^L(r+J^{-1})) > -(q-1)/3.    \tag{3}
$$
The correlation in (3) is computed on adjacent **normalized inputs**. It is $C(3^L/J)$, so the condition is also necessary. The three-swap competitor explains why an estimate limited to very complicated carry words is insufficient. Formula (2) is an efficient check once the moving word is available. It does not evaluate the missing iterate at $n=33$ or beyond.

## Reproduction

Run `python3 -B 04-computation/experiments/fermat_carry_correlation.py`. The [checker](../04-computation/experiments/fermat_carry_correlation.py) uses rational vertex tests throughout. It checks every lag at even widths 8 through 16, with independent direct sums at 8 and 10, iterates the parity recursion on all starting states at $F_3,F_4$, and evaluates (3) by the two-by-two product for $3\le n\le12$. For $F_5$ its value is $-1\,014\,885$. These orbit evaluations are **FINITE-EXACT**.
