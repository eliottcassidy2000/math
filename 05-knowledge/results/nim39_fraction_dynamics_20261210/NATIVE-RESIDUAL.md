# The connected four-point correlation left by the Collatz slope conjecture

Let $F(x)=Q(cx+b)$ be an odd affine input section of the accelerated Collatz parity code on $\mathbb Z_2$. For $N=2^h$, let $E_h(F)$ be the number of surviving ordered four-corner triples divided by $N^2$. Write $K_F(u,s)=\Pr(F(X)\oplus F(X\oplus u)=s)$ for finite nonnegative masks and Haar $X$, including $K_F(0,0)=1$. Our matrix restrictions below include row and column zero. The native conjecture is $E_h(Q)/h\to11/3$. [Native slope bound](NATIVE-SLOPE-KERNEL.md) · [Exact sibling identity](SIBLING-ENERGY.md)

**PROVED.** For a fixed odd rational slope $c=p/q$, $q>0$, the increment is
$$
 E_{h+1}(F)-E_h(F)
 =3\!\sum_{0\le u,s<2^r}K_F(u,s)^2+C_{h,r}-2L_{h,r},
 \qquad 0\le L_{h,r}\le2^{2r-h},
$$
whenever $2^{h-r}>(|p|+q)3^r$. The intercept can be any $b\in\mathbb Z_2$. The signed term $C_{h,r}$ counts only four *distinct* pairs of high input/output bit strings; an explicit definition follows below. Thus $r$ can grow linearly with $h$, with any coefficient below $1/(1+\log_2 3)$. The diagonal error then decays exponentially. This is a decomposition of an individual increment, while the earlier three-direction bound controls the asymptotic average.

### Exact stabilization of the conditional variance

Take independent uniform $h$-bit frequency labels $i,j$. Define the real top-frequency Walsh amplitude
$$
 Z_h=N^{-1/2}\sum_{x<N}(-1)^{i\cdot x+j\cdot F_h(x)}\epsilon_x,
 \qquad \epsilon_x=(-1)^{\operatorname{bit}_h(F(x))},
$$
where the top bit is read on the indicated canonical representative $0\le x<N$. Orthogonality gives $\mathbb E Z_h^2=1$. The two-frequency Walsh matrix of $F$ is block diagonal by highest set bit, since $F$ commutes with the top-bit flip at every width. Its entries in the new block are exactly $Z_h/\sqrt N$, one for each $i,j$. Expanding the four characters and averaging gives $E_h$ as the sum of fourth powers of the normalized Walsh entries up to width $h$. Consequently $\mathbb E Z_h^4=E_{h+1}-E_h$. [Walsh normalization](RATIONAL-CARRY.md#a-finite-transfer-for-the-unrestricted-four-corner-energy)

Let $V_{h,r}$ be the conditional second moment of $Z_h$ given the low $r$ bits of both frequency labels. Under the displayed width condition,
$$
  V_{h,r}(i,j)=\sum_{u,s<2^r}K_F(u,s)(-1)^{i\cdot u+j\cdot s}.
$$
In particular these nonnegative polynomials of mean one form a compatible martingale as $r$ increases on the infinite pair of frequency strings. Their second moments are the squared masses displayed in the theorem. Here “conditional variance” means the second moment of a centered amplitude: one may multiply $Z_h$ by an independent fair sign to make its conditional mean zero without changing any even moment.

To prove the identity, average the squared Walsh sum over the high parts of $i,j$. Two inputs must now have ordinary representatives $x=a+2^rz$, $y=a'+2^rz$, with $a,a'<2^r$ and $z$ uniform modulo $2^{h-r}$. For the coefficient at $(u,s)$ one needs $a\oplus a'=u$, the correct low output difference $s$, and equal remaining output bits through width $h$. The sign $\epsilon_x\epsilon_y$ then distinguishes equal and opposite next bits. Write the affine arithmetic states after the two low prefixes as $A z+B$, $A'z+B'$ with $A=c3^g$, $A'=c3^{g'}$ and $g,g'$ the respective odd counts. Equality of the upper parity words of length $k=h-r$ is equivalent to congruence of these states modulo $2^k$, by dyadic isometry of $Q$. On this event the sign is $(-1)^{((A-A')z+B-B')/2^k}$, where only parity in the exponent matters.

If $A\ne A'$, put $v=v_2(A-A')$. Then $1\le v\le 2+\lfloor\log_2 r\rfloor$ by the power-of-three valuation. For $k\ge v$ either the congruence has no solutions, or its solutions form a class modulo $2^{k-v}$. Increasing $z$ inside that class by $2^{k-v}$ flips the sign; its $2^v$ representatives therefore cancel exactly.

If $A=A'$ then $g=g'$. For a parity word $w$ with set bits $i_1<\cdots<i_g$, put $B_w=\sum_j2^{i_j}3^{g-j}$. Multiplying the constant difference by $q$ gives the ordinary integer
$$
     q(B-B')=[p3^g(a-a')+q(B_w-B_{w'})]/2^r.
$$
It is an integer because it is both dyadic rational with power-of-two denominator and 2-adically integral. Its magnitude is less than $(|p|+q)3^r$, independently of $b$. Thus at the claimed precision the congruence forces $B=B'$. Equal affine states give the full edit on that entire seed cylinder. Distinct affine states can have equal infinite tails on at most one $z$, of Haar mass zero. The surviving signed coefficients are exactly $K_F$. For small widths one can instead use the exact largest valuation of the nonzero intercept differences, or check the finitely many coefficients directly. The proved width condition suffices as stated, including $k\ge v$.

### Which four terms are still missing?

For each pair $g=(\lfloor x/2^r\rfloor,\lfloor F_h(x)/2^r\rfloor)$ of high labels let
$$
 U_g=N^{-1/2}\sum_{x\text{ with pair }g}\epsilon_x
           (-1)^{i_{\rm low}\cdot x+j_{\rm low}\cdot F_h(x)} .
$$
At fixed low frequencies $Z_h$ is their Walsh sum against the high frequency labels. Its second moment is $\sum_g U_g^2=V_{h,r}$. Summing all *ordered* quartets of distinct high labels with XOR zero, define
$$
 C_{h,r}=\mathbb E_{\rm low}\sum_{\substack{g_1\oplus g_2\oplus g_3\oplus g_4=0\\g_1,g_2,g_3,g_4\ \mathrm{distinct}}}
              U_{g_1}U_{g_2}U_{g_3}U_{g_4},\qquad
 L_{h,r}=\mathbb E_{\rm low}\sum_g U_g^4 .
$$
Every other surviving quartet consists of two repeated pairs. The three ways of pairing count each fully diagonal term three times. This gives $3\mathbb E V_{h,r}^2-2L_{h,r}+C_{h,r}$ exactly. Each high-label group contains at most $2^r$ raw addresses, so $|U_g|^2\le2^{2r-h}$, and $\mathbb E\sum U_g^2=1$ gives the bound on $L_{h,r}$.

Fix $r(h)=\lfloor\alpha h\rfloor$ with $0<\alpha<1/(1+\log_2 3)$. For the native map, let $S=\sum_{u,s>0}K_Q(u,s)^2$. The proposed slope is equivalent to **both** $S<\infty$ and
$$
 \lim_{H\to\infty}\frac1H\sum_{h<H} C_{h,r(h)}
                =\frac23-3S.
$$
Necessity of finiteness uses the proved three-direction lower bound. The remaining equivalence follows by summation and monotone convergence of the restricted squared masses. For example, an eventual upper bound $S<5/36$ and a Cesàro upper bound $1/4$ for $C$ would *refute* $11/3$. Vanishing connected correlation would require $S=2/9$ for the conjecture to hold. Both bounds on these infinite quantities remain open. At a logarithmically growing cutoff, a separate estimate accounts for every direction that is short in either input or output and isolates quartets that are far on both sides. [Two-sided strip theorem](NATIVE-RESIDUAL-STRIPS.md) The rational section has its own all-width lower bound from the three-direction argument. [Affine section comparison](RATIONAL-DOMINANCE.md)

### A linear-width window missing from almost every competing slope

**PROVED.** Take Haar-almost every odd 2-adic slope $c$. For every $0<\eta<1/3$, simultaneously for **every** intercept $b$, all sufficiently large $h$ satisfy
$$
 V_{h,r}(i,j)=1\quad\hbox{for all }i,j,\qquad r=\lfloor(1/3-\eta)h\rfloor .
$$
Here the conditional second moment is defined for every dyadic affine section, even when $c$ is irrational. At a fixed $h,r$ with $h-r\ge 2+\lfloor\log_2 r\rfloor$, the exceptional fraction of odd slopes is at most $2r2^{3r-h}$. The exceptional set is independent of the chosen intercept.

Indeed the unequal-slope cancellation applies to every odd $c$. Two distinct low addresses with the same odd count $g$ can have equal upper outputs only if
$$
        3^g c\,\Delta\equiv B_{w'}-B_w\pmod {2^h},
        \qquad 0<|\Delta|<2^r.
$$
This congruence has conditional Haar measure at most $2^{1+v_2(\Delta)-h}$ among odd $c$. There are at most $4^r$ ordered word pairs, and the sum of $2^{v_2(\Delta)}$ over the allowed signed differences is $r2^r$. The union bound proves the estimate. Borel–Cantelli on a countable sequence of window coefficients and projection onto smaller frequency windows yield the simultaneous assertion. On all other slopes only identical low addresses contribute. This leaves the connected term free to distinguish those competitors. On the exceptional slopes an exact finite rational comparison proves that the four-bit paired score selects the complete slope of the rational winner at every width from seven. [Global four-bit selector](NATIVE-RESIDUAL-SELECTOR.md)

There is a stronger approximate statement when $c,b$ are independently Haar, with $c$ restricted to be odd. The mean over these parameters of $\sup_{i,j}|V_{h,r}(i,j)-1|$ is at most $(2^r-1)2^{r-h}$. Indeed the sum of the absolute nonconstant Fourier coefficients is at most the sum, over $0<u<2^r$, of the probabilities that the two output addresses agree in their high $h-r$ bits. For fixed raw $x,x\oplus u$, random affine input produces a uniform ordered pair with the given valuation of its difference, and the isometry $Q$ preserves that distribution. Its high bits agree with probability $2^{r-h}$. At $r=\lfloor(1/2-\eta)h\rfloor$ this gives exponentially small discrepancy eventually almost surely for any fixed $0<\eta<1/2$, by Markov and Borel–Cantelli.

### A tree-isometry test for a purely tensor proof

**PROVED.** For even $h\ge2r$ there are two binary-tree isometries that both equal the identity through width $h$ and have **identically the same conditional packet variance $V_{h,r}=1$**, yet their energy increments are $1$ and $2^{h-2r}$. These controls belong to the full tree-isometry class.

Extend the identity by making its next output bit the next input bit plus a Boolean quadratic $q(x)$ in the $h$ lower bits. First take $q(x)=\sum_{i<r}x_i x_{i+r}$; then pair all the remaining bits as well for the second quadratic. For any nonzero mask supported on the first $r$ bits, the derivative of either quadratic is a nonconstant affine function of the partner bits, of mean zero after taking its sign. Since $F_h$ is the identity, this kills all nonconstant low covariance coefficients. If $q$ pairs $2m$ bits, its normalized Walsh transform has $2^{2m}$ nonzero entries of magnitude $2^{-m}$. Each paired product has four Fourier coefficients of magnitude $1/2$ and the unpaired variables impose zero-frequency conditions. Each coefficient appears $2^h$ times in the new Walsh block, since it depends only on the XOR of the two frequency labels. Summing fourth powers gives $2^{h-2m}$. Thus even the full low covariance polynomial alone supplies no class-wide upper estimate of the connected part at its natural constant scale. The remaining native requirement is arithmetic.

### A finite separation between the native and winning increments

**FINITE-EXACT.** The table uses the original full energy counts already on file. Only the low-frequency covariance and the within-group quartet counts are newly enumerated. All entries of the two covariance matrices compared by the checker agree exactly on the stated windows. The native and rational rows at $h=20,r=8$ use identical frequency windows: the paired fourth moment accounts for **85.6%** of the difference of their next energy increments. The connected part is also larger for the rational map.

| Map | $h,r$ | $E_{h+1}-E_h$ | $3\mathbb E V^2$ | $2L$ | $C$ |
|---|---:|---:|---:|---:|---:|
| $Q$ | 20, 8 | 3.65927934 | 3.39111328 | .00001253 | .26817859 |
| $Q((x-2)/9)$ | 20, 8 | 6.98388252 | 6.23767090 | .00013995 | .74635157 |
| $Q$ | 22, 10 | 3.65346442 | 3.40066910 | .00000488 | .25280020 |

In the last row $C=277956764637/1099511627776$ exactly. The formula for the pure paired part would give $3\mathbb E V^2-2L$; its difference between the first two rows gives the same reported percentage after rounding. These finite rows leave the Cesàro limit open. [Published native counts](RANDOM-TREE.md#the-complete-native-23-bit-holdout) · [Published rational counts](RATIONAL-SECTION.md)

Run from this directory:

```sh
c++ -O3 -std=c++17 native_residual.cpp -o /tmp/native-residual
/tmp/native-residual 20 8 1 1 0
/tmp/native-residual 20 8 1 9 -2
/tmp/native-residual 22 10 1 1 0
```

The last three parameters specify $p,q,b_0$ in $F(x)=Q((px+b_0)/q)$. In each group every unordered raw pair contributes its two signed orientations to a bucket indexed by its joint low XOR. The sum of the squared bucket counts, including the diagonal, gives $N^2 L$. The same scan directly evaluates every low Fourier coefficient of $V$ and compares it with separately computed equal-slope, equal-intercept seed counts. [Restricted counter](native_residual.cpp)
