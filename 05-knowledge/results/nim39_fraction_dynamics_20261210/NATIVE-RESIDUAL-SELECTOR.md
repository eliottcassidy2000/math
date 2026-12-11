# Four low Walsh bits select the full rational slope at every width from seven

Let $F(x)=Q(cx+b)$, where $c$ ranges over **all** odd 2-adic units and $b$ over all 2-adic integers. Let $V_{h,r}$ be the conditional second moment of the top-frequency Walsh amplitude on retaining the low $r$ bits of both frequency labels. Its quadratic mean $J_{h,r}=\mathbb E V_{h,r}^2$ contributes the paired term $3J_{h,r}$ to the actual energy increment $E_{h+1}-E_h$. Use the inverse intercept $z=-b/c$, so the affine input is $c(x-z)$. [Definition and fourth-moment identity](NATIVE-RESIDUAL.md)

**PROVED with FINITE-EXACT four-bit constants.** At every $h\ge7$, the global maximizers of $J_{h,4}$ are *exactly*
$$
 (c,z)\equiv(1/9,2)\quad\hbox{or}\quad(-1/9,-3)
                    \pmod{(2^h,16)}.
$$
Their maximum is $25/16$ at every $h\ge8$ and $1+37/64$ at $h=7$. At $h=6$ the winning slopes are 21 and 43 modulo 64; the proposed $\pm1/9$ miss. Thus four retained bits of each frequency label determine **all $h$ bits of the winning slope**. The intercept is determined modulo 16 in this single observation. The unrestricted energy includes a signed connected fourth moment and a diagonal correction, so its maximization still has an additional comparison to prove. [Unrestricted affine census](SECTION-SEARCH.md) · [Another all-width arithmetic selector](RATIONAL-CARRY.md)

### Isolating all candidate slopes with a bounded-height rational list

For a low word $w$ of length $r$ and weight $g$, write $B_w=\sum_j2^{i_j}3^{g-j}$ over its set positions. Its native raw residue is $x_w=-B_w/3^g\bmod 2^r$. The low raw address for the section $F$ is $a_w=c^{-1}x_w+z\bmod2^r$, taken as an ordinary representative. For each pair of different words $w,w'$ of equal weight and each nonzero ordinary $|\Delta|<2^r$, form
$$
              \rho=(B_{w'}-B_w)/(3^g\Delta).
$$
Retain only odd 2-adic units, which requires $v_2(\Delta)=v_2(B_{w'}-B_w)$. This is a finite list $\mathcal R_r$. Distinct words of equal weight have distinct offsets because their native raw residues are distinct. In lowest terms every retained fraction has odd numerator and denominator, both bounded in magnitude by $6^r$.

Let $D_r$ be any precision separating all distinct **signed** centers in $\mathcal R_r$ modulo $2^{D_r}$. For instance $2^{D_r}>2\cdot36^r$ suffices by the cross determinant. Suppose $h-r\ge 2+\lfloor\log_2r\rfloor$ and $h-r+1\ge\max(D_r,r)$. Any nonzero Fourier coefficient of $V_{h,r}-1$ then singles out the same center $\rho$, with $c\equiv\rho\bmod2^{h-r+1}$. Indeed nonzero terms from unequal odd counts cancel by the preceding theorem. For equal counts the necessary congruence is
$$
        3^g c(a_w-a_{w'})+B_w-B_{w'}\equiv0\pmod{2^h}.
$$
This locates $c$ modulo $2^{h-v_2(a_w-a_{w'})}$ at the displayed rational center, and separation gives uniqueness. At low precision $r$ the two maps $Q(cx+b)$ and $Q(\rho x+b)$ consequently have identical low word assignments.

Put $\nu=v_2(c-\rho)$, including $+\infty$ at the center. For every $0<u<2^r$, $s<2^r$ the actual low Fourier coefficient is **exactly**
$$
 \widehat V_{h,r}(u,s)=K_{Q(\rho x+b)}(u,s)
 \begin{cases}
 0,&\nu+v_2(u)<h,\\
 -1,&\nu+v_2(u)=h,\\
 1,&\nu+v_2(u)>h .
 \end{cases}
$$
To see this, the pairs with exactly equal affine states at the center are precisely the ones with $\Delta=a_w-a_{w'}$ in its defining fraction. Perturbing $\rho$ to $c$ changes their intercept difference after the prefix by $3^g(c-\rho)\Delta/2^r$. Its valuation decides equality through width $h$ and the next-bit sign. Since $v_2(\Delta)=v_2(u)$, all seeds in a cell have the same multiplier. Every other seed either cancels, fails the congruence, or would require a second center in the same $D_r$-bit cylinder. Parseval now shows that the maximum of $J_{h,r}$ over all affine sections is attained exactly in the finite comparison over the centers and $z\bmod2^r$, allowing nearby slopes only if no contributing row is removed. At a maximizing center with an odd input-mask atom, equality forces $c\equiv\rho\bmod2^h$. Conversely the remaining possible sign flip on the odd rows preserves every squared coefficient.

### The finite comparison

Input complementation sends $(c,z)$ to $(-c,-1-z)$ and preserves the squared window statistic. It therefore suffices to evaluate positive rational centers. For each center, a word pair contributes two occurrences to the cell $(a_w\oplus a_{w'},w\oplus w')$ exactly when its **ordinary** difference $a_w-a_{w'}$ equals the specified $\Delta$. Sum the squares of the cell counts and divide by $4^r$. The diagonal contributes another 1. Every listed maximizer for $r\ge4$ has an odd-input atom; in fact $(u,s)=(3,3)$ already has mass $1/2$. [Exact rational atom](RATIONAL-CARRY.md)

| $r$ | Distinct positive centers | Separating bits $D_r$ | Maximum $J-1$ | Winning positive center and inverse intercept $z$ | Sufficient $h$ from separation |
|---:|---:|---:|---:|---|---:|
| 3 | 11 | 6 | $24/64$ | $1/3$ at $0,4,6,7$ and $1/9$ at 2 | 8 |
| 4 | 55 | 9 | $144/256$ | $1/9$ at 2 | 12 |
| 5 | 335 | 13 | $748/1024$ | $1/9$ at 2 | 17 |
| 6 | 1,897 | 17 | $3652/4096$ | $1/9$ at 2 | 22 |
| 7 | 10,878 | 20 | $16444/16384$ | $1/9$ at 2 | 26 |
| 8 | 60,261 | 24 | $70728/65536$ | $1/9$ at 2 | 31 |

For the four-bit claim, the table proves every $h\ge12$. At $8\le h\le11$ unequal counts still cancel. Enumerate the odd slopes modulo $2^h$ and shifts modulo 16, adding $+2$ or $-2$ in each bucket when the displayed congruence holds according to its next bit. Changing the lift of $c$ by $2^h$ only flips signs on the odd rows. Each width gives the same maximum and the two stated parameter classes. At $h=6,7$ evaluate all low Fourier coefficients directly from the top bits: changing $b$ by $2^h$ flips every single-endpoint sign together and changing $c$ by $2^h$ flips just the signs at odd addresses. The squared statistic therefore depends only on $b,c\bmod2^h$. At six bits the maximum is $1+5/8$. At seven bits the maximum is $1+37/64$ and the winning inverse intercepts in the two slope classes are exactly 2 and 13 modulo 16. For $h=8$ and all later widths the constant in the theorem follows.

**Sharp separation.** For every $h\ge8$ the second-highest $J_{h,4}$ is exactly $1+120/256$. The finite center census gives 120 as the largest nonwinning numerator, and the four intervening widths give the same value directly. A perturbation of the winning center that fails the slope condition loses its $(3,3)$ atom alone, of squared mass $1/4$, leaving at most $1+80/256$. Thus the gap in $J$ is $3/32$, or **$9/32$** in the paired contribution $3J$, uniformly over every excluded competitor at every such width. If an excluded map ties or beats the candidate in the full increment at one of these widths, its advantage in $C_{h,4}-2L_{h,4}$ must be at least $9/32$.

### Reading the remaining intercept with nested marked tests

One can extend this four-bit observable to recover the entire 2-adic affine input. Gauge by complementation so the positively oriented winners have the displayed residue $z=2\bmod16$. When that condition holds, the low four output bits at raw residue 2 are zero. Restrict to precisely this branch and center its raw coordinates by the already selected residue:
$$
 \mathcal R F(x)= F(2+16(x-2))/16
           =Q\!\left(c\left[x-\left(2+(z-2)/16\right)\right]\right).
$$
This uses $Q(16y)=16Q(y)$ on that branch. It preserves the slope, and divides the *remaining error* in the inverse intercept by 16. The candidate $Q((x-2)/9)$ is a fixed point of this restriction. Requiring the four-bit maximum on $F,\mathcal RF,\ldots,\mathcal R^{j-1}F$ forces $z\equiv2\bmod16^j$ in the positive gauge, and the condition is sufficient when the slope meets the respective width requirements. At one total top width $h$, use widths $h,h-4,\ldots,h-4(j-1)\ge7$. Across all widths and all depths the only possible affine maps are the candidate and its raw complement. These nested branch measurements are additional observables. The fixed-window and nested results establish genuine global extremality for projections of the fourth tensor; whether the single unrestricted four-corner count always selects the same orbit is open.

From this directory reproduce the center bounds, the finite bridge, and the failure boundary:

```sh
python3 -B native_resonances.py centers 3 8
python3 -B native_resonances.py bridge 8 11
python3 -B native_resonances.py small 6 7
```

The center sweep discards a center before testing shifts only if squaring the sum of **all** of its possible ordered pair counts already falls strictly below an attained second-best distinct score. This bound retains both maxima and all winning ties. [Integer replay](native_resonances.py)
