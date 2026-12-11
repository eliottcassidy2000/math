# An affine rival wins a genuine Collatz tensor projection at every width from sixteen

Put $G_2(x)=(x-2)/9$, $G_3(x)=(x-14)/27$, and $F_i=Q\circ G_i$. Fix **both** the set of nonzero input differences and the set of nonzero output differences to the ordinary integers below 8192. On an $h$-bit board, retain the corresponding entries of the normalized derivative matrix $B_h(d,s)=\Pr_x(F_h(x)\oplus F_h(x\oplus d)=s)$. The event specifies the entire $h$-bit output difference, including zeros above the thirteenth bit. Let $J_h$ be the squared Frobenius norm of this block.

**PROVED with FINITE-EXACT coefficients.** For this fixed observable, $J_h(F_2)>J_h(F_3)$ at exactly the three board widths $13,14,15$, and $J_h(F_3)>J_h(F_2)$ at **every** $h\ge16$. The unrestricted four-heap observable still favors $F_2$ in the full direct comparisons here through width 20. Thus simultaneous domination of every input–output tensor block is already impossible at all large widths. [Unrestricted census and normalization](SECTION-SEARCH.md) · [All-width lexicographic selection on a different observable](RATIONAL-CARRY.md)

## A finite certificate for all remaining widths

**PROVED.** Fix *any* affine section $F(x)=Q(ax+b)$ over $\mathbb Z_2$, with $a$ odd. At fixed base width $m$ put $M=2^m$. On all nonzero rows and columns below $M$ the exact matrix takes the form
$$
                 B_{m+n}=C_m+2^{-n}L_m
$$
for every sufficiently large $n$. Both fixed matrices are entrywise nonnegative, and $C_m$ is the restriction of the **complete** edit kernel $K_F(d,s)=\Pr(F(X)\oplus F(X\oplus d)=s)$, for Haar $X$. Every restricted squared energy is eventually a quadratic in $2^{-n}$. In particular two fixed affine machines eventually have a constant ranking on any fixed block, including an eventual tie if all three coefficients agree. [Earlier exact collision columns](RATIONAL-CARRY.md)

For a canonical raw prefix $p<M$ let $g_p$ be its low output Hamming weight and $b_p=T^m(ap+b)$ its arithmetic endpoint. The high section on the common raw tail $z$ is $Q(a3^{g_p}z+b_p)$. Set $q=p\oplus d$ and retain the prefix if the low output difference is $s$. Its high outputs coincide for $n$ more bits exactly when
$$
  a(3^{g_p}-3^{g_q})z\equiv b_q-b_p\pmod {2^n},
$$
because $Q_n$ is a permutation. Identical affine states contribute probability one to $C_m$. For equal slopes and different endpoints the contribution vanishes once $n>v_2(b_q-b_p)$. Otherwise put $v=v_2(3^{g_p}-3^{g_q})$. For $n\ge v$ the contribution is $2^{v-n}$ if $2^v\mid b_q-b_p$ and zero otherwise. There are finitely many prefix pairs. Taking their maximum cutoff and averaging over $p$ proves the result, including exact entries of $L_m$. Infinite agreement of two distinct affine states has probability zero.

For $m=13$, put $t=2^{13-h}$. The exact squared-norm polynomials, multiplied by $4^{13}$, are

| Section | Valid from $h$ | Constant | Coefficient of $t$ | Coefficient of $t^2$ |
|---|---:|---:|---:|---:|
| $F_2$ | 25 | 79,969,208 | 13,062,528 | 3,740,579,840 |
| $F_3$ | 24 | 80,917,620 | 44,046,272 | 3,982,114,752 |

All three coefficients favor $F_3$. For the remaining $h=13,\ldots,24$ the signed differences $4^h(J_h(F_3)-J_h(F_2))$, in order, were
```text
-239208384 -139817136 -2521792 268064960 656761792 1635383232
5411866560 18771322816 69749917632 264285980608 1025875544000 4041590540224
```

## An exponentially growing matrix block converges to the complete kernel

**PROVED.** Fix odd positive integer $d$ and integer $k$, and take $F(x)=Q((x-k)/d)$. Allow the base width to grow as $m=\lfloor c h\rfloor$. For every fixed
$$
             0<c<\frac4{4+\log_2 34}=0.4401668617\ldots
$$
the restriction of $B_h$ to $0<u,s<2^m$ differs from $C_m$ by a matrix whose Frobenius norm tends to zero. Its squared energy therefore tends to $\|K_F\|_{\rm HS}^2$, allowing infinity. In particular, if the full liminf slope is finite for native Collatz or either candidate here, the square has finite limiting energy. Every linear term in the native slope must occur with at least one mask outside that growing square. The three-direction lower bound shows how fixed edit atoms force such contributions on larger masks. [Native atom theorem](NATIVE-SLOPE-KERNEL.md) · [Rational-section version](RATIONAL-DOMINANCE.md)

Indeed write $e_p=dT^m((p-k)/d)$. The explicit $m$-step formula gives $|e_p|\le (1+|k|+d)3^{g_p}$. The initial term has absolute value at most $3^{g_p}|p-k|/2^m$ and the odd-step additions are at most $d3^{g_p}\sum_{i=0}^{m-1}2^{i-m}$. For unequal $g_p,g_q$, $2^v\le4m$: odd gaps give $v=1$, and even gaps give $v=2+v_2(|g_p-g_q|)$ by repeated squaring. Thus their total matrix is entrywise at most $4m2^{-n}B_m$ once $n=h-m\ge\log_2(4m)$. Here $\|B_m\|_{\rm F}\le 2^{m/2}$ by stochasticity. For $c<1/(1+\log_2 3)$, every unequal endpoint with equal slope vanishes for large $h$, giving the exact formula on the entire moving square.

For the stronger range choose $p_0>\log_3(34)/4$ with $p_0 m\log_2 3<n-O_{d,k}(1)$, possible by the strict inequality on $c$. Equal slopes with distinct endpoints and $g\le p_0m$ then also vanish. The remaining matrix is entrywise dominated by the low derivative counts restricted to pairs whose *two output words* have weight $>p_0m$. Squaring requires all four output words to be heavy and have XOR zero. Since the low section is a permutation, dropping the input XOR restriction bounds this squared norm by the number of these ordered output quadruples divided by $4^m$. In each bit the allowed four letters have even weight, with generating polynomial $1+6z^2+z^4$. Weighting by $z=3$ bounds the squared norm by
$$
  \left[\frac{1+6\cdot3^2+3^4}{4\cdot 3^{4p_0}}\right]^m
      =\left[\frac{34}{3^{4p_0}}\right]^m .
$$
Both this bound and $4m2^{m/2-n}$ vanish exponentially. This argument controls the complete growing square without assuming the finite edit kernel is Hilbert–Schmidt.

## Where the rational winner gains its full energy

At the full width $h$ keep the positive edit labels and write $B_h=C_h+R_h$. Let $E_h=1+\|B_h\|_{\rm F}^2$ include the deterministic zero direction. Then
$$
  E_h=1+\|C_h\|_{\rm F}^2+2\langle C_h,R_h\rangle+\|R_h\|_{\rm F}^2 .
$$
Each contribution counts ordered four-heap triples by how many of the two measured raw pairs already have **identical arithmetic tails**. At widths 13 through 17 the challenger $F_3$ wins both the complete term and the mixed term. The entire advantage of $F_2$ at these widths comes from pairs in which neither side has identical tails. At width 15 the numerators are as follows, with denominator $4^{15}$. The zero direction contributes $4^{15}$ separately.

| Section | Both sides complete | Exactly one complete | Neither complete | All triples, including zero |
|---|---:|---:|---:|---:|
| $F_2$ | 1,286,251,184 | 174,604,128 | 68,846,907,056 | 71,381,504,192 |
| $F_3$ | 1,317,263,684 | 563,269,688 | 64,389,193,860 | 67,343,469,056 |

At width 17 the first numerators are 20,622,697,588 and 21,210,664,056. The latter yields the lower slope certificate $14396449965/2147483648=6.7038694233\ldots$ for $F_3$ by the rational-section atom theorem. At widths 18, 19 and 20 the unrestricted $F_3$ totals are 5,695,785,170,944, 24,685,099,315,712 and 106,414,873,604,608. Each remains below the corresponding $F_2$ total. The rival came from ranking partial kernel energy over $k=-64,\ldots,192$ at denominator 27 and width 11. The exact global winner across all affine sections after width 13 remains open. [$F_2$ totals](RATIONAL-SECTION.md)

**PROVED.** Whenever $K_F$ is Hilbert–Schmidt, $2\langle C_h,R_h\rangle=o(\sqrt{E_h})$. More generally for Schatten class $K_F\in S_p$ with $1\le p\le2$ this is $o(E_h^{1-1/p})$. To see this, extend the matrices by zero outside their finite blocks. Their row and column sums are at most one, so $\|R_h\|_{\rm op}\le1$; also $\|R_h\|_{\rm F}\le\sqrt{E_h}$. For conjugate exponent $q\ge2$, $\|R_h\|_{S_q}\le E_h^{1/q}$ by summing its singular values to the $q$th power. Every fixed entry of $R_h$ tends to zero because the cylinder probabilities decrease to the complete-atom probability. Compress $K_F$ first to a fixed finite box. Its pairing with $R_h$ tends to zero. The omitted part has arbitrarily small $S_p$ norm uniformly after compression to the $h$-box, so Schatten Hölder proves the assertion. In particular every finite accumulation value of $E_h/h$ equals the corresponding accumulation value of $\|R_h\|_{\rm F}^2/h$ for these sections under the finite-liminf hypothesis.

## An exact one-corner competitor

**PROVED.** Among all integers $k$ in $(x-k)/9$, the probability that the section at the *second* odd output is $Q(z+1)$ is uniquely maximized at $k=4$, with probability $15/16$. At the winning $k=2$ the probability is $7/8$. Nevertheless the $k=4$ machine's unrestricted width-13 total is 3,141,212,096, below 3,582,703,040 at $k=2$.

If the first two odd positions are $i<j$ starting at position zero, their probability is $2^{-j-1}$. The canonical remaining offset is $\lceil(3\cdot2^i+2^j-k)/2^{j+1}\rceil$. This follows by iterating the even/odd offset recursions, or by the inverse parity formula. The offset equals one precisely on $3\cdot2^i-2^j\le k<3\cdot2^i+2^j$. For $k<0$ all immediate pairs $j=i+1$ fail, with total mass $1/2$. For $k\ge5$ the pair $(0,1)$ alone fails with mass $1/4$. For $0\le k\le4$ only immediate pairs can fail, precisely when $2^i>k$. Their total is strictly smallest at 4, where it is $1/16$. Thus optimizing the single-corner probability would choose a different translation even at the correct denominator.

## Replay

From this directory, compile the [exact counter](affine_challengers.cpp) with `c++ -O3 -std=c++17 affine_challengers.cpp -o /tmp/affine-challengers`. Its ordinary outputs are width, denominator exponent, inverse intercept, the three component numerators, and their sum including the zero-direction contribution.

```sh
/tmp/affine-challengers 15 2 2
/tmp/affine-challengers 15 3 14
/tmp/affine-challengers 13 2 2 --tail
/tmp/affine-challengers 13 3 14 --tail
/tmp/affine-challengers 13 2 2 --window 3
/tmp/affine-challengers 13 3 14 --window 3
```

In tail mode the program reports the required number of higher bits and the three polynomial coefficients. Window mode reports the numerator multiplied by $4^{m+n}$ for the supplied $n$. Run that mode for $n=0,\ldots,12$ to reproduce the crossover. For full widths 18–20 use the existing `section_search --selected` evaluator on the canonical representative of $(27^{-1},-14\cdot27^{-1})$ at each width. [Selected evaluator](SECTION-SEARCH.md)
