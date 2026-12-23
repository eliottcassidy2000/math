# A uniform three-tenths window for literal Chan–Pak switches

**PROVED.** Fix a positive modulus $M$ and a residue $r$ represented by odd integers. Every sufficiently large real $N$ admits **on each side** a pair of strong tournaments on the same $O(\log N)$ vertices differing in one arc. Their ordinary Hamiltonian path counts are $L,L+2$, with $L\equiv r\bmod M$. Both counts lie strictly on the specified side within

$$N^{3/10}\exp(O((\log\log N)^2))$$

of $N$. The implicit multiplier may depend on the modulus.

Consequently for every fixed $c>10/7$ every sufficiently large parent $h$ has $h^c<L<L+3<(h+1)^c$. Apply the bound at the midpoint since $1-1/c>3/10$. This permits iteration including at the old critical case $c=3/2$. It gives no conclusion at $10/7$ or about exact attainment of every prescribed odd number in [Chan–Pak Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

## Inheritance

The [six-site Farey construction](../05-knowledge/results/chanpak_literal_square_shells_20261128/README.md) has even physical flank addresses $2a,2b$. For positive $a,b$ of odd sum $m$ its heights are $L,L+2$ with

$$L=140+1280ab+287a+353b+29(f(a)+f(b)),\quad f(0)=0,\quad f(2u+d)=f(u)+(1-d)(u+[u\text{ odd}])$$

for bits $d$ at positive input. The [complementary suffix](../05-knowledge/results/chanpak_complementary_suffix_window_20261128/README.md) gives a uniform cube-root window. The [critical-shell argument](../05-knowledge/results/chanpak_critical_shell_density_20261128/README.md) gives $c>10/7$ for a density-one set of parents. Here we vary the sum line **before** crossing the target. A high finite difference forces some crossing to avoid the large jumps.

Take $D$ dyadic, $m\equiv-1\bmod D$. Put $p=735/2560$, $t=603/2560$, $E=140-1280pt$ and $Q=1280(a+p)(b+t)+E$. Use two estimates from the critical-shell note. First,

$$|L-Q|\le29\left(m/(2D)+D+|a-b|/2\right).$$

Second, on a single $D$-block of consecutive $a$'s, for fixed $m$ and $|a-b|\ll W$ with $D\le W$, adjacent heights differ by $O(W)$. Indeed if $a=Du+v$ and $b=Dw+(D-1-v)$ the quotients stay fixed. The coefficient of the reversed suffix in $f(a)+f(b)$ is $w-u=O(W/D+1)$, with residual variation $O(D)$. This fails at a block boundary.

## A crossing lemma for the square root

Let $X=\sqrt N$, $D=2^{\lfloor(\log_2 X)/5\rfloor}$. Use natural logarithms below and set

$$k=\lfloor\log X/(\log\log X)^2\rfloor,\quad l=\lceil 10k^2\log k\rceil,\quad J=\lceil\exp(20(\log\log X)^2)\rceil,\quad W=\sqrt{XDJ}.$$

Fix an odd $q\ge1$ and a residue for $m\bmod q$. Set $R=\sqrt{(N-E)/1280}$ and take $m_0$ least with both residue conditions and $m_0+p+t\ge 2R$. Put $m_j=m_0+qDj$ and $\theta=(m_0+p+t-2R)/(qD)\in[0,1)$. The smaller real root $a_j$ of $Q(a,m_j-a)=N$, in block units, is

$$
F(j)=\frac{a_j}{D}=\frac{m_j+t-p}{2D}
-\sqrt A\,(j+\theta)^{1/2}\left(1+\frac{j+\theta}{B}\right)^{1/2},
\quad A=\frac{qR}{D},\quad B=\frac{4R}{qD}.
$$

**Claim.** Some integer $j\in[J,2J]$ has $\|F(j)\|_{\mathbb R/\mathbb Z}\ge 1/(16(l+1))$.

*Step 1. A small signed difference.* Choose $u_0,\ldots,u_l\in\{-1,0,1\}$, not all zero, with $\sum u_i i^a=0$ for $0\le a<k$ (the zeroth moment counts coefficients). Indeed the $2^{l+1}$ subsets of $0,\ldots,l$ have fewer different tuples of these moments, since each coordinate has at most $3l^{a+1}$ choices. Subtract two coinciding subsets. Ordinary $k$th differences would have absolute coefficient sum $2^k$. Here it is at most $l+1$.

Let $r_*$ be the first nonzero moment. We need $r_*=O(\sqrt l)$, including for the particular difference just chosen. Write $i_0$ for the first nonzero coefficient. For $b=\lceil2\sqrt l\rceil$ take the polynomial

$$P(x)=\left(\frac{1-T_b(1-2x/l)}{2b^2 x/l}\right)^2,\quad T_b(\cos v)=\cos(bv).$$

The removable value at zero is 1 by $T_b'(1)=b^2$, and the degree is $2b-2$. At integers $1\le x\le l$, $|P(x)|\le(l/(b^2x))^2$, whose sum is below 1. Thus $\sum u_iP(i-i_0)\ne0$. This proves the asserted moment bound. In particular $r_*\log\log X=o(\log X)$.

*Step 2. A difference that passes through a quarter.* For real $0\le y\le1$ put $T=J/(8l)$, $z=J+\theta$ and
$$G(y)=\sum_{i=0}^l u_i F(J+iTy).$$
The affine part vanishes. Replacing the final square-root factor involving $B$ by 1 costs $O_q(l\sqrt{AJ}\,J/B)=X^{-2/5+o(1)}$ uniformly, since $J=X^{o(1)}$. Expand the remaining square root about $z$ and truncate at $s=\lceil10\log X\rceil$. The polynomial obtained is
$$
U(y)=-\sqrt{Az}\sum_{a=k}^{s}\binom{1/2}{a}(T/z)^a\Big(\sum_i u_i i^a\Big)y^a .
$$
The discarded tail is $O(l\sqrt{Az}\,8^{-s})=o(1)$ since $iT/z\le1/8$. Thus $\|G-U\|_\infty=o(1)$. For $y\le J^{-1/2}$, $|U(y)|\le 2(l+1)\sqrt{Az}(J^{-1/2}/8)^k=o(1)$ by the choice of $J$.

On the other hand the coefficient of $y^{r_*}$ has magnitude at least $\sqrt{Az}(64l)^{-r_*}=X^{2/5-o(1)}$ using the nonzero integer moment, $T/z\ge1/(16l)$ and $|\binom{1/2}a|\ge4^{-a}$ for $a\ge1$. For any polynomial of degree $\le s$ on $[0,v]$, the sup norm of its derivative is at most $4s^3/v$ times its sup norm. To see this, change variables to $[-1,1]$, expand in $T_j$ and integrate against cosines. Each coefficient is at most twice the sup norm and $|T_j'|\le j^2$ by $|\sin(jx)|\le j|\sin x|$. Iterating on $[0,1]$ bounds each coefficient of degree $r_*$ by $(4s^3)^{r_*}\|U\|_\infty$. This factor is $X^{o(1)}$. Hence $|U|$ exceeds 1 somewhere.

Let $y_*$ be the first point where $|U|=1/4$. Then $y_*>J^{-1/2}$. Apply the derivative bound on $[0,y_*]$ and round $Ty_*$ down to an integer $h$. The resulting change in $U$ is at most $s^3/(Ty_*)=o(1)$. Consequently $|G(h/T)|=1/4+o(1)$. If every $F(J+ih)$ were closer than $1/(16(l+1))$ to an integer, this signed sum would be within $1/16$ of an integer. This proves the claim since $0\le ih\le J/8$.

## From one good root to physical counts

Use the sum line from the claim. The smaller root is at distance $\asymp_q W$ from the parabola maximum. Both addresses are positive of order $X$. Its distance to either block boundary is at least $\rho D$ with $\rho=1/(16(l+1))$. At distance $\rho D/2$ on either side of the root the proxy has opposite errors from $N$ of magnitudes $\asymp_q W\rho D$. These estimates persist after rounding to integer addresses. Throughout this interval the global approximation error is $O_q(X/D+D+W)$. The strict gain is

$$
\frac{W\rho D}{X/D}=\rho\sqrt J\,\frac{D^{5/2}}{\sqrt X}\gg \rho\sqrt J\longrightarrow\infty,\qquad \rho D\longrightarrow\infty .
$$

The endpoints therefore bracket $N$ by much more than $W$ inside **one** block. The regular step bound implies counts on both sides within $O_q(W)$, allowing clearance of 3 by crossing $N-4$ and $N+4$. Monotonicity of $L$ is unnecessary. Since $W\asymp N^{3/10}\sqrt J$, this proves the unrestricted assertion.

The [packed period wheel](chan-pak-packed-period-wheel.md) supplies $P=2^K$ so every interval of $30P$ consecutive sites in the block contains a representative of the desired residue. When $29\mid M$, impose $111+353m\equiv r\bmod29$ by taking $q=29$. One can also prescribe $m$ modulo any fixed odd modulus compatible with this choice, taking the least common multiple for $q$. For fixed $M$ we eventually have $P\mid D$ and $P=o(\rho D)$. Choose one representative in each successive interval of $30P$ sites. They still bracket $N\pm4$ and adjacent representatives cost $O_q(PW)$ by telescoping. This proves the result.

**Growing moduli.** The argument is uniform when $q$ stays bounded and $P=o(\rho D)$, with error $O_q(PW)$. For $M=2^i-1$, $i\ge2$, the packed construction takes $d$ the least even multiple of $i$ at least $\lceil\log_2(M/\gcd(M,348))\rceil+12$. For $i\ge12$ one may use $d=2i$, hence $K\le80i+7$. For any $0<\eta<1/10$, uniformly for every $2\le i\le(\eta/80)\log_2 N$ and every residue modulo $2^i-1$, there are such pairs at distance $N^{3/10+\eta+o(1)}$ or less. Thus a **positive power of the target** can occur as a prescribed modulus. An error smaller than the modulus would suffice for exact coverage, whereas even the spacing cost $P$ here exceeds the modulus.

**FINITE-EXACT companion.** Run `python3 04-computation/experiments/chan_pak_uniform_window.py`. The [checker](../04-computation/experiments/chan_pak_uniform_window.py) includes literal small graph counts and tests integer crossings on large addresses. Its short search is a convenience. The proof uses the entire range of the crossing lemma.

## The residual inside a good block has diameter below one step

**PROVED.** There is a sharper reason the preceding argument stops. Put $b=m-a$ and $d_0=b-a$ at any integer in the chosen good block. Then $d_0\asymp_q W>0$ across it. Write $Y=L-Q$. Between any two sites of the block,

$$\operatorname{osc} Y\le 29(|u-w|D+D+1)\le 29(d_0+2D+1).$$

Indeed the other terms in $f(a)+f(b)$ after removing the reversed suffix are $f(v)+f(D-1-v)$ between 0 and $D-1$ and a single bit, plus a constant. The bound $0\le f(v)\le v$ follows from the suffix recurrence (at odd $v$, $f(v)\le(v-1)/2$). The proxy increment per integer is $1280(b-a-1)-66$. Since $D=o(W)$, for large $N$ the **entire** residual variation is below $1/32$ of the smallest proxy step in this block. Thus the true count is strictly increasing here.

Freeze $Y$ at any one site and solve $Q=N-Y_{\rm frozen}$ for the smaller real root. It is interior by the same endpoint margins. Any exact hit in the block must be within $1/32$ of this root by the mean value theorem, hence is uniquely specified by rounding and one equality test. The challenge is now an exact hit across blocks. Good crossings by themselves do not force the fractional parts into this interval, much less onto the correct residual.

**FINITE-EXACT.** The checker tests this frozen correction at powers with exponents 61, 63, 127, 257, 1024 times 1, 3, 7 with offsets $-1,0,1$. For $N=2^{30000}+23$ it constructs brackets with $L\equiv23$ modulo each of $2^{31}-1,2^{32}-1$ separately. The maximum distance to either member of either pair has respectively 11,503 and 11,583 bits. These large examples use the exact proven address formula. The four small pairs instead check the arcs by direct path enumeration.
