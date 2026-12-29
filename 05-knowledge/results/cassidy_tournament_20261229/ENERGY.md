# One fixed allowance and an unbounded sequence of powers

**PROVED reduction and unconditional second moment. OPEN higher moments.** Here $X$ is a sufficiently large power of two, the variable for disks is squared radius, and $\delta=1-\rho$ is the [series deficit](ANGLE.md). Put
$$
 L=2^{\lfloor(\log_2X)/4\rfloor},\qquad
 H=2^{\lfloor\log_2(\delta\sqrt X)\rfloor}.
$$
Let $\mathcal I_X$ consist of the pairs $(h,y)$ with $h$ a power of two in $[L,H]$ and $y$ a multiple of $h$ in $[X-8H,2X+8H]$. Write
$$
  b_h(A;y)=2A(y)-A(y-h)-A(y+h),\qquad
  \mathcal E_X(A,q)=\sum_{(h,y)\in\mathcal I_X}
       \left(\frac{[b_h(A;y)]_+}{X^{1/4}}\right)^{2q}.
$$
Here $[a]_+=\max(a,0)$. Each comparison asks how much the count on the inner band exceeds the count on the outer band. Ties score zero. The magnitude of the excess must be retained.

## A single tournament comparison for the circle

Use the four nonnegative counts $R_{ab}$ from [the periodic switch](MASK.md). Define
$$
 P_b=R_{0b}+R_{1b},\qquad
 A_{\rm circ}=P_0-P_1=G(X)+G(X/3),\qquad A_{\rm div}=P_0+P_1=D_*(X).
$$
These are identities of functions, with $G$ counting nonzero Gaussian lattice points divided by four. In particular the signed combination $A_{\rm circ}$ is nondecreasing. In raw tournament terms its positive imbalance compares the *sum* of $P_0$ on the inner band and $P_1$ on the outer band with the sum after exchanging bands. It is also the integer floor test
$$
 b_h(A_{\rm circ};y)
   =\sum_{(d,6)=1}\chi_{-4}(d)
     \left(2\lfloor y/d\rfloor-\lfloor(y-h)/d\rfloor-\lfloor(y+h)/d\rfloor\right).
$$
The summand in parentheses takes only the values $-1,0,1$. The restored divisor 3 cancels here. For the divisor problem it must be kept or explicitly corrected.

The following choices of a function or a list of functions $A$ give the indicated targets. For a list, sum the energies over its entries.

| $A$ | Required discrepancies $O_\epsilon(X^{1/4+\epsilon})$ for every $\epsilon>0$ |
|---|---|
| $A_{\rm circ}$ | Hardy's centered square lattice disk |
| $A_{\rm div}$ | Dirichlet's divisor count |
| $P_0,P_1$ | Both preceding targets simultaneously |
| $P_0,P_1,R_{00}+R_{01}$ | Both and the Eisenstein disk |

Let $q_j=1,80,2001,2081,\ldots$ be the denominators of the convergents of $1/(80C)$ from [the turn calculation](ANGLE.md). For each row, the corresponding target is **equivalent** to the following fixed-allowance estimates for an unbounded subsequence of those denominators.
$$
 \boxed{\quad \mathcal E_X(A,q_j)\ll_{q_j} X^{1/2+\delta}
             \quad\text{for all sufficiently large dyadic }X.\quad}       \tag{1}
$$
The subsequence is chosen independently of $X$. The constants and starting points may depend arbitrarily on $q_j$. The choice of the angle supplies one explicit sequence. The proof works for any unbounded sequence of positive integral powers.

**Unconditional result.** For every row,
$$
 \boxed{\displaystyle
  \sum_{(h,y)\in\mathcal I_X}|b_h(A;y)|^2\ll X(1+\log X)^9.}             \tag{2}
$$
Thus (1) holds for $q_0=1$. Of $O(X^{3/4})$ comparisons, at most $O(\sqrt X/(1+\log X))$ have absolute imbalance exceeding $X^{1/4}(1+\log X)^5$. The remaining task is to control the largest positive excess among those exceptions. The bound counts exceptions. It does not locate them without testing.

## From the energy to the conjectures and back

For any fixed $q$ satisfying (1), taking the largest summand gives
$$
 \max_{\mathcal I_X} [b_h(A;y)]_+
    \ll_q X^{1/4+(1/2+\delta)/(2q)} .
$$
The loss from a fixed budget is divided by $2q$. This is the reason that a fixed $\delta$ here can serve all $\epsilon>0$. For each chosen $\epsilon$ take one sufficiently large $q$ and then let $X$ tend to infinity.

To apply the [one-sided comparison proof](BLOCKS.md) with its [single logarithm](BLOCKS_SHARP.md), one needs monotonicity, a main term $M$ with $M'=O(\log X)$ and $M''=O(1/X)$ on comparable arguments, and $\int_1^T(A-M)=O(T^{3/4})$. The identity in the first row gives monotonicity there, and all the other entries are positive counts. The unfiltered main terms to use for the first mean are
$$
 M_D^0(t)=t(\log t+2\gamma-1)+1/4,\quad
 M_G^0(t)=(\pi t-1)/4,\quad
 M_E^0(t)=(2\pi t/\sqrt3-1)/6.
$$
These constants account for the divisor drift and the missing origins. Apply the same finite sums and dilations as for $A$, using [the mask identities](MASK.md). The first mean transfers by a change of variable. In the third row of the table $P_b=(D_*+(-1)^bG_*)/2$, and in the last row $R_{00}+R_{01}=(D_*-E_*)/2$. Thus the hyperbolic sector is absent throughout. The resulting discrepancy bound follows for every positive loss, absorbing one logarithm. The bounded centering constants can then be dropped. [The inverse filters](MASK.md#main-terms-and-the-inverse-at-increasing-scales) recover the named targets at the same exponent whenever $1/4<\beta<1$, which suffices.

Conversely, the named targets imply the same bounds for all entries of the corresponding row by the forward identities. The second differences of their main terms cost only $O(h^2/X)=O(1)$. For every $\eta>0$ the normalized excesses are therefore $O_\eta(X^\eta)$. Bound $2q-2$ factors in the maximum norm and use (2) for the other two. This gives
$$
 \mathcal E_X(A,q)\ll_{q,\eta} X^{1/2+(2q-2)\eta}(1+\log X)^9 .
$$
For each fixed $q$ take $\eta=\delta/(4q)$, proving (1) for every $q$. The use of (2) saves the difference between the $3/4$ exponent for the number of grid points and the $1/2$ in (1).

## Proof of (2) for any bounded periodic divisor weight

In fact let $A(t)=\sum_{dm\le t}w(d)$ with any fixed bounded periodic weight of integer period $P$. All four $R_{ab}$ have this form on setting the weight to zero at even $d$. The proof also works for the raw Dirichlet and character counts. Constants below may depend on $P$ and the weight. Put $\mathcal L=1+\log X$.

### 1. Full sampling at a single width

For integers $1\le k\le H$ we claim
$$
        \sum_{X/2\le n\le 3X}|b_k(A;n)|^2
                     \ll X k\mathcal L^6 .                           \tag{3}
$$
Let $K_k(t)=[0\le t<k]-[-k\le t<0]$ on the integers. For $Y=\lfloor\sqrt{n-k}\rfloor$, split the pairs $(d,m)$ at $d\le Y$ or $m\le Y$. The rectangle where both are small contributes zero. With both large, only $(Y+1,Y+1)$ can contribute, because $2k<Y+1$ and $(Y+1)^2>n-k$. Thus up to $O(1)$ the imbalance is a sum of two prefixes
$$
 \sum_{j\le Y}F_j(n),\qquad
 F_j(n)=\sum_{\ell\in\mathbb Z} w_j(\ell) K_k(n-j\ell),
$$
where $w_j(\ell)=w(j)$ for the first prefix and $w_j(\ell)=w(\ell)$ for the second. Only positive $\ell$ can occur. The cutoff varies with $n$.

Take the finite Fourier series of each $F_j$ on $\mathbb Z/(Pj)$. The constant term vanishes since $\sum K_k=0$. For a frequency $\alpha\ne0\bmod1$ its coefficient is zero unless $Pj\alpha$ is integral. Otherwise it equals
$$
  \frac{1}{Pj}\sum_{\ell\bmod P}w_j(\ell)e(-j\ell\alpha)
       \sum_{u\in\mathbb Z} K_k(u)e(-u\alpha),
 \qquad e(v)=\exp(2\pi i v).
$$
Its size is $O(j^{-1}\min(k,\|\alpha\|^{-1}))$ by a finite geometric sum, with $\|\cdot\|$ distance to an integer. Use $j\le J$ with $J$ the least power of two above $2\sqrt X$. At a reduced frequency $a/s$, only multiples of $s/\gcd(s,P)$ occur. The sum $V(a/s)$ of **absolute** coefficient sizes across all $j$ is at most
$$
  O_P\left(\mathcal L\min\{k/s,1/\min(a,s-a)\}\right),\qquad 0<a<s.
$$
Consequently
$$
 \sum_{\alpha}V(\alpha)^2
   \ll \mathcal L^2\sum_{s\le PJ}\sum_{1\le a\le s/2}
                      \min\{(k/s)^2,1/a^2\}
   \ll k\mathcal L^3.
$$
The inner sum is $O(\min(1,k/s))$ by splitting at $s/k$.

The reduced frequencies have circular spacing at least $(PJ)^{-2}$. For any coefficients $c_\alpha$, expansion of the square and the same geometric sum give
$$
 \sum_{X/2\le n\le3X}\left|\sum_\alpha c_\alpha e(n\alpha)\right|^2
                \ll X\mathcal L\sum_\alpha |c_\alpha|^2.
$$
Indeed each row of the absolute Gram matrix sums to $O(X\mathcal L)$ by ordering the other frequencies by distance on each side and summing the harmonic series. Use $2|ab|\le |a|^2+|b|^2$.

Every prefix of $[1,J]$ splits into at most one aligned dyadic block of each length. Cauchy–Schwarz costs $O(\mathcal L)$ times the sum of squares over all these blocks, which can be extended to all aligned blocks before summing in $n$. At each length, blocks are disjoint, so for each frequency the sum of squared block coefficients is at most $V(\alpha)^2$. Summing over the $O(\mathcal L)$ lengths costs one more logarithm. This gives (3), including the negligible square-corner term.

### 2. Sampling a sparse grid without averaging its phase

For a fixed dyadic $h\le H$ take **any** set of integer centers in $[X-8H,2X+8H]$ spaced at least $h$ apart. Define $S_k$ for dyadic $k$ by averaging at the $k$ shifts
$$
                -k+1,-k+3,\ldots,k-1 .
$$
Thus $S_1$ is the identity. Appending the two shifts $\pm k$ gives
$$
 (S_k-S_{2k})A=\tfrac12 S_k b_k(A;\cdot).
$$
By telescoping and commuting translations,
$$
 b_h(A;\cdot)=S_h b_h(A;\cdot)
       +\tfrac12\sum_{k=1,2,4,\ldots,h/2}b_h(S_k b_k(A;\cdot);\cdot).     \tag{4}
$$
For each $k\le h$, Jensen's inequality bounds the sum over these centers of $|S_k b_k|^2$ by $2/k$ times the left side of (3). Each integer is used at most twice because the centers are $h$-separated. The same holds for the centers shifted together by $h$ or $-h$. All arguments remain in $[X/2,3X]$ for sufficiently large $X$.

Every term in (4) therefore has discrete $\ell^2$ norm $O(\sqrt X\mathcal L^3)$ on the given centers. The triangle inequality and squaring give $O(X\mathcal L^8)$ for that width. Summing the dyadic widths proves (2). This avoids selecting a favorable translate, a distinction raised by the [earlier work on marked Gauss shells](../named_shell_hall_pairing_gauss_20261208.md). The proof even permits a different maximizing center in each of a family of separated intervals.

## Where the arithmetic is still needed

Equation (2) controls the total squared imbalance. A concentration of that energy on one comparison is compatible with (2) and can violate (1) at high powers. The fixed allowance is useful only if one proves estimates with unbounded $q$. The one-sided saving in [the shell proof](BLOCKS.md#a-fixed-exponent-that-really-would-bootstrap) offers another sufficient condition. Neither the transcendence argument nor the character transform proves either missing estimate.


## The remaining floor sum for the circle

**PROVED.** The second moment and the one-sided tests can be stated using just the middle range of the divisor index. Put $v(j)=\chi_{-4}(j)[3\nmid j]$ and $V(t)=\sum_{1\le n\le t}v(n)$. A period of $V$ starting at zero consists of
$$
                  0,1,1,1,1,2,2,1,1,1,1,0 .
$$
Let $\Delta_h F(y)=2F(y)-F(y-h)-F(y+h)$. Define the integer
$$
 U_h(y)=\sum_{L<j\le\lfloor\sqrt{y-h}\rfloor}
       \Delta_h \left(v(j)\lfloor \cdot/j\rfloor+V(\cdot/j)\right)(y).
$$
The cutoff is held fixed through the three evaluations. Then
$$
                 |b_h(A_{\rm circ};y)-U_h(y)|\le5L+1.
$$
Indeed the two prefixes in the proof of (3) give these two terms. Every small index costs at most one from a floor and four from $V$. At most one corner remains. Thus an upper bound $U_h(y)\ll_\epsilon X^{1/4+\epsilon}$ uniformly on $\mathcal I_X$ for every $\epsilon>0$ is precisely equivalent to Hardy's conjecture. In fact (2) holds for $U_h$ too. Subtract the function
$$
          \sum_{j\le L}\left(v(j)\lfloor t/j\rfloor+V(t/j)\right)
$$
from $A_{\rm circ}(t)$ at every argument throughout this dyadic scale. The proof of (3) applies unchanged with all $j\le L$ coefficients set to zero since $L$ lies below every cutoff used. The subtraction is independent of the center and width, so (4) still holds for the modified function. On the grid the resulting differences differ from $U_h$ by at most one each. This proves (2) for $U_h$ and transfers the equivalence (1) to its positive part as well.

**FINITE-EXACT.** Run `python3 -B shells.py | diff -u shells.out -`. At $X=2^{40}$ the actual series threshold gives $L=1024,H=2048$. The [check](shells.py) uses centers $80\cdot2^{34}$ and $2000\cdot2^{30}$ and their two immediate $H$-neighbors. It compares the split sum including its corner with direct quadrant counts at both widths. The two central imbalances at width 2048 are $-292,-232$, while shifting the centers forward by 2048 gives $358,210$. The signs already change within one step. The [output](shells.out) also covers (4) for eight dyadic widths through 128 and every integer center from 1024 through 2048. These probes carry no asymptotic implication.
