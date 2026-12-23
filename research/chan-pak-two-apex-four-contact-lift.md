# Two independent apices remove the exceptional Fourier line at seven

**PROVED.** Let $E(x,y)$ be a transitive chain of length $n$ with two extra vertices $a\to b$. They beat precisely the sites marked 1 on rows $x,y$ respectively. Write $K_s$ for the number of partitions into $s$ ordered directed paths allowing empty slots, so $K_1=H$ is the ordinary Hamilton path count.

On a common interval of $N$ sites both rows vary independently. For each row choose the uniform binary language or the uniform no-adjacent-ones language, with arbitrary fixed exterior and compatible end conditions. Write $\mathbf K=(K_1,K_2,K_3)$. There are absolute $c,\delta>0$ such that for sufficiently large $N$, every $1<q\le 2^{\delta N}$ coprime to 30, every primitive vector $b\bmod q$ (the three coordinates together with $q$ have gcd one), and **any real polynomial $P$ of degree at most three** in the bits,
$$
 \left|\mathbb E\,e\big(b\cdot\mathbf K/q+P\big)\right|\le 2^{-cN},\qquad e(t)=\exp(2\pi i t). \tag{1}
$$
One can include $F/D$ in the phase for any integer-coefficient polynomial $F$ of degree at most four and fixed positive $D$ coprime to $q$, with constants depending on $D$.

By Fourier inversion at the reduced conductors, shrinking $\delta$ as necessary, every triple modulo $q$ occurs with probability $q^{-3}(1+O(2^{-c'N}))$. This is also true with both central weights and Nim sums prescribed at widths $N=2^\ell-1$, local labels $1,\ldots,N$ and no forced endpoints. Use weight $\lfloor N/2\rfloor$ for unrestricted rows and $\lfloor N/(\phi^2+1)\rfloor$ for Fibonacci rows, $\phi=(1+\sqrt5)/2$. Weight and XOR equalities have Fourier expansions of absolute mass at most one. The conditioning costs only a polynomial by the [one-row weight argument](chan-pak-seven-lift-three-covers.md) or central binomial and Walsh estimates. Thus width $O(\log q)$ suffices for prescribed triples, including every $q=7^i23^j61^k$.

In the one-apex calculation a rank-five bias at seven survived fixed weight. Here **all** nonconstant characters decay. One apex changes the slot count seen by the other. The proof compares that change on opposite sides of a free block.

## 1. The coefficient at four contacts

A path cover uses at most two incident comparisons per apex. A term $x_i x_j y_k y_l$ at four distinct sites therefore uses two comparisons at each apex and no direct apex-to-apex edge. Its sign is positive, since both incoming comparisons contribute minus signs. Assume $i<j$, $k<l$, with $i,j$ outside a common interval containing $k,l$. Separate the sites by distances at least two.

Read rational units by modular inversion. Put $z_r=(r+1)/r$ and
$$
 f_r(d)=z_r^d/(r+1)+[r>1]z_{r-1}^{-d}/(r-1),
$$
omitting the second term entirely for $r=1$. Put $f_0=0$. For a single apex the absolute pair coefficient at distance $d>1$ is $r^nf_r(d)$. For two apices the coefficient in $K_s$ equals
$$
 s^n\sum_{\sigma=\pm1,\ s+\sigma>0}
 \frac{((s+\sigma)/s)^{j-i}}{s+\sigma}f_{r_\sigma}(l-k),
\quad
 r_\sigma=\begin{cases}s+\sigma&i<k<l<j,\\s&\text{otherwise}.\end{cases}\tag{2}
$$

For each apex distinguish the chain site immediately after it (first) and immediately before it (last). Write $\sigma=1$ if the first site of $a$ is the earlier of $i,j$, and $-1$ otherwise. Similarly use $\tau$ for $b$. One apex splits its slot into two increasing parts. Including all other paths, there are $s$ choices for an ordinary site off the open interval and $s+\sigma$ inside. With two apices the increments add. In a shared slot ordered $a,b$ the middle part must start at the first site of $a$ and end at the last site of $b$. Hence the number of possible slot arrangements in the configurations of (2) equals
$$
 s(s-1)+s[\mathrm{first}_a<\mathrm{last}_b]+s[\mathrm{first}_b<\mathrm{last}_a]=s r_\sigma .
$$
Multiply the numbers of choices over the remaining sites, excluding the four specified ones. The second increment acts on $r_\sigma$ slots. Summation gives (2). When $s=1,\sigma=-1$ there is a zero factor at an intervening site or no arrangement.

For interleaved endpoints we need only this fact. With three sites fixed and the fourth moving through a gap away from those three, the slot tests stay fixed. On either side of the moving site the numbers of available parts are consecutive nonnegative integers no greater than $s+2$. A zero count kills the contribution if there is an intervening free site. Otherwise the dependence on the moving site is a sum of geometric progressions of ratios in
$$\mathcal Z=\{z_r,1/z_r:1\le r\le4\}.$$

## 2. Three independent differences

Use consecutive blocks separated by conditioned guard sites. In each block vary only one row. Condition on everything else. The blocks remain independent with fixed end conditions. Repeat the arrangement
$$
 Y\quad X_1\quad Y\quad X_2\quad Y\quad X_1\quad Y .
$$
The $X$ blocks use the first row. Each $Y$ consists of three blocks in the second row, in order $T^-,Z,T^+$. All lengths are $O(\log q)$ including the guards. Leave guards within $Y$ as well. We can fit $\gg N/\log q$ groups.

Apply Cauchy–Schwarz successively to difference all $X_1$ variables, all $X_2$ variables and all $Z$ variables, each against an independent copy of its own conditioned law. Iterating
$|\mathbb E_{U,V}g|^2\le\mathbb E_{U,U'}\mathbb E_V g(U,V)\overline{g(U',V)}$
bounds the eighth power of the absolute mean by the mean absolute value of the remaining average over the test blocks $T^\pm$. Only monomials with exactly one variable from each of the three groups and one test variable affect the test average. The cubic twist disappears. The phase is linear up to a constant. Let $\Delta_i$ be the difference of the two copies at site $i$ in a differenced block.

A test block with coefficients $c_i\bmod1$ contributes in absolute value at most
$$
 \exp\left(-c_0\sum_{i\ \mathrm{interior}}\|c_i\|^2\right).\tag{3}
$$
Here $\|t\|$ is distance to the nearest integer. On legal rows condition outside disjoint triples around centers in one residue class modulo four. Patterns 000 and 010 each have conditional probability at least $1/5$. Apply the squared magnitude identity for unit phases and use the strongest of the four estimates. The same works for unrestricted bits. With $F/D$ replace $c_i$ by $Dc_i$ and divide $c_0$ by $D^2$ since $\|Dc_i\|\le D\|c_i\|$. This removes the rational twist and multiplies the primitive vector by a unit.

## 3. The changes between test regions

After the two first-row differences, the coefficient of a pair of second-row sites at distance $d$ in a common $Y$ is $f_C(d)=\sum_{r=1}^4 C_r f_r(d)$ modulo $q$, before dividing by $q$. Put $A_s=b_s s^n$ for $s=1,2,3$ and $A_4=0$. Sum over $i<j$ with one position in each of the two types of $X$ blocks. Formula (2) gives
$$
 C(Y)=C_*+\sum_{s=1}^3(e_{s+1}-e_s)
 \sum_{i<Y<j}\Delta_i\Delta_j\,g_s(j-i),\qquad
 g_s(d)=\frac{A_s}{s+1}z_s^d-\frac{A_{s+1}}s z_s^{-d}.\tag{4}
$$
Here $e_s$ are coordinate vectors and $C_*$ includes all pairs evaluated as if $Y$ were outside them. A spanning pair moves one term up one slot and one down one slot. Comparing the results immediately before and after an $X_1$ block cancels every pair except those using that block.

The three numbers $g_s(0)$ are an invertible triangular transform of the $A_s$. For some $s$ the additive order of $g_s(0)$ modulo $q$ is at least $q^{1/3}$. Fix this $s$, put $z=z_s$, and project (4) by summing the coordinates with index greater than $s$. Only the $g_s$ term affects changes in this projection.

Conditional on all $X_2$ inputs, the change in projection across one $X_1$ block is
$$
 \sum_{i\text{ in block}}\Delta_i(U z^{-i}+V z^i).\tag{5}
$$
With $a=A_s/(s+1),b=A_{s+1}/s$ the coefficients are
$$
 U=a\sum_{\rm right}\Delta_jz^j+b\sum_{\rm left}\Delta_jz^j,\qquad
 V=-b\sum_{\rm right}\Delta_jz^{-j}-a\sum_{\rm left}\Delta_jz^{-j}
$$
summing over $X_2$ sites. Thus across the two $X_1$ blocks of a group the change in $U$ is exactly
$$
 -g_s(0)\sum_{j\in X_2^{\rm local}}\Delta_j z^j .\tag{6}
$$
All exterior contributions cancel.

## 4. Large moduli. Producing a coefficient of large order

Here and below a small power means $q^\eta$ with a fixed $\eta>0$, independent of $q$. Exponents can decrease a finite number of times. The probability a signed residue has order at most $q^\eta$ is bounded by its maximum point mass times $O(q^{2\eta})$, by counting fractions with small denominator.

Two elementary concentration bounds will be useful. A uniform legal word on $h$ sites with prescribed neighbors has maximum atom $O(\phi^{-h})$. For any fixed $z=a/b>1$ in lowest terms among our ratios, evaluations $\sum w_i z^{\pm i}$ are distinct modulo any $M$ prime to $ab$ if the consecutive block length is at most a sufficiently small constant times $\log M$. Remove the common initial unit and clear denominators. A nonzero difference has magnitude $O(a^h)<M$ and cannot vanish by the rational root theorem. Consequently (6) has maximum atom $q^{-\Omega(1)}$ for $X_2$ of length a sufficiently small positive multiple of $\log q$, after fixing the second copy. Except on a local event of probability $q^{-\Omega(1)}$, its order exceeds a small power of $q$. At least one of the two $U$ values then has order exceeding another small power, since the order of a difference is at most the product of the two orders.

For (5) we need a two-coordinate version. Suppose $\operatorname{ord}(U)>q^\rho$ and $V$ is arbitrary. For $h$ a sufficiently small positive multiple of $\log q$ depending on $\rho$, every fiber of
$$w\longmapsto\sum_{i\text{ in block}}w_i(U z^{-i}+V z^i)\pmod q$$
has probability $q^{-\Omega(1)}$. To see this, absorb the initial powers into $U,V$ and multiply both rational coordinates by $(ab)^h$ to obtain integer points of size $O_z((ab)^{2h})$. Any three points in a fiber have difference determinant annihilating $U$ modulo $q$ by elimination. Its magnitude is below $q^\rho$ by the choice of $h$, so it vanishes. Thus a fiber lies on a real line, with equation given by coefficients $\alpha z^{-i}+\beta z^i$ on the bits, $(\alpha,\beta)\ne0$.

A line has exponentially small mass. Away from a bounded number of indices where the two terms have magnitudes within a factor four, one term dominates by a factor at least four on an interval of length $\gg h$. Select centers at fixed spacing large enough that successive coefficient magnitudes, in the growing direction, increase by a factor greater than two. Given the other bits, at most one pattern of these centers has the specified sum. To see the exponential bound with legality constraints, condition outside disjoint triples at the selected centers. On each triple expose whether it belongs to $\{000,010\}$ and, if it does not, its exact value. Membership occurs independently with probability at least $2/5$ and each retained center is fair. Averaging $2^{-\#\text{retained}}$ proves the assertion. This reasoning also works for unrestricted rows.

In each group where (6) has large order choose such an $X_1$ block using just the $X_2$ data. Given all $X_2$ variables the chosen changes (5) use independent $X_1$ blocks. With probability $1-q^{-\Omega(1)}$ per selected group the change has order exceeding a small power. It follows that at least one adjacent $Y$ has some $C_r$ of order exceeding a small power, by (5) and the product bound on orders. This last conclusion is deterministic even though different $C$ vectors themselves need not be independent.

## 5. Converting the coefficient into decay

Given the first-row variables, in each successful group select one such $Y$. The four differences $C_r/(r+1)-C_{r+1}/r$ with $C_5=0$ form another invertible triangular transform. For some $r$ the difference has order exceeding a small power. Set $z=z_r$ and
$$P_z(X)=\prod_{u\in\mathcal Z,\ u\ne z}(\operatorname{den}(u)X-\operatorname{num}(u)).$$
Apply $P_z$ in the forward shift to the coefficients in each test block of this $Y$. Section 1 says that even terms involving $Z$ sites in other groups are linear combinations of the same geometric progressions across these blocks. The filtered coefficients are $z^i v_\pm/q$ modulo one, with $v_\pm$ the two amplitudes. Terms from any outside $Z$ site use the identical formula on both blocks, since there is no intervening first-row site. They cancel in
$$
 v_+-v_-=P_z(z)\left(\frac{C_r}{r+1}-\frac{C_{r+1}}r\right)
              \sum_{j\in Z}\Delta_j z^{-j}\pmod q .\tag{7}
$$
The fixed multiplier $P_z(z)$ costs at most a bounded factor of additive order. By the single-coordinate bound, with $Z$ of suitably small length proportional to $\log q$, this difference has maximum atom $q^{-\Omega(1)}$. Its randomness uses only the local $Z$ block. Filtering costs a fixed factor in the sum of squared distances, by the triangle and Cauchy inequalities, since the polynomial has fixed integer coefficients.

For completeness use $L=\lceil\log_2 q\rceil+2$ consecutive filtered values on each side (test lengths $L+9$ suffice). Write $z=a/b>1$. Centered integer representatives $y_i$ of $z^i v$ satisfy
$$b y_{i+1}-a y_i=t_i q,\qquad |t_i|\le5.$$
A nonzero carry requires one of the adjacent normalized distances to be at least $1/10$. Thus a sequence with sum of squared distances at most $\eta L$ has at most $200\eta L$ nonzero carries. For a given carry pattern two possible first representatives must differ by a multiple of $b^{L-1}$ of size at most $q(b/a)^{L-1}$, by iteration. There are at most two possibilities. Summing the counts $\binom{L-1}j10^j$ for $j\le200\eta L$ bounds the number of small-energy amplitudes by $q^{o_{\eta\to0}(1)}$ up to a constant.

Choose $\eta$ sufficiently small. For both sides to have small energy the local difference (7) must belong to the difference set of these two small lists, an event of probability $q^{-\Omega(1)}$. Otherwise (3) costs $q^{-\Omega(1)}$. Given the first-row data these exceptional local events are independent across selected groups. Average first over $Z$, then over the selected $X_1$ blocks conditional on $X_2$, then over the $X_2$ blocks. At each step a failed local test costs $q^{-\Omega(1)}$ in probability and a successful one has the next bound. This gives $q^{-\Omega(1)}$ per group, hence exponential decay in $N$ after the eighth root.

## 6. Bounded moduli and the special calculation at seven

For each remaining $q$ fix a prime $p\mid q$ and work modulo $p$ to certify some nonzero test coefficient modulo $q$. All ratios have period dividing $p-1$. For distance $d$ set
$$
 L_d(C)=f_C(d)-f_C(-d)
$$
using the geometric extensions of the terms, with distances chosen large enough to avoid adjacency. If $p>7$ the eight ratios are distinct modulo $p$. Orthogonality on the cyclic group of exponents modulo $p-1$ gives that these functionals span the dual space of the four coordinates, by the triangular differences in section 5. At $p=7$ the reciprocal pair for $4/3$ coincides and $5/4$ equals $2/3$. The span is exactly that of
$$
 C_1/2-C_2,\qquad C_2/3-C_3/2-C_4/5 .
$$
In both cases each $e_{s+1}-e_s$ for $1\le s\le3$ is detected by some $L_d$. Choose $s$ with $g_s(0)\ne0\bmod p$, and choose a detecting $L_d$ for it. Put $g(t)=\sum_{r=1}^3 L_d(e_{r+1}-e_r)g_r(t)$. Then
$$
 g(t)+g(-t)=\sum_{r=1}^3 L_d(e_{r+1}-e_r)g_r(0)(z_r^t+z_r^{-t})
$$
is nonzero for some $t$. Indeed the first three reciprocal pairs are disjoint even at seven, and a self-reciprocal pair contributes twice its frequency. This ensures a test also in the direction missed by the one-apex argument.

Use the block arrangement of section 2 with each input or test a guarded triple. Adjust spacings by fixed multiples of $p-1$. The two $X_1$ centers $i,i'$ are congruent modulo $p-1$ and the intervening $X_2$ center $j$ has $j-i\equiv t$. For the coefficients of the individual $X_1$ centers in the respective changes of $L_d(C)$, exterior $X_2$ contributions agree by periodicity. On the local event that the two $X_2$ triples are 010 and 000 their difference is $g(t)+g(-t)$, up to sign. Hence at least one change has a nonzero coefficient. Given the $X_2$ data, toggling the corresponding $X_1$ triple between 000 and 010 forces a nonzero change with probability bounded below. Some adjacent $Y$ therefore has $L_d(C)\ne0$.

Within each $Y$ place the two test centers congruently modulo $p-1$, with the right center at distance $d$ modulo $p-1$ to the right of the $Z$ center. Exterior $Z$ contributions agree by the same geometric dependence. When the two local $Z$ triples are 010 and 000 the difference of the test coefficients in the numerator is $L_d(C)$ up to sign, nonzero modulo $p$. Thus at least one normalized distance is at least $1/q$. As above the three successive averages cost a fixed factor strictly below one per group. All lengths are bounded in this finite range, proving (1).

**FINITE-EXACT checks.** Run `python3 -B 04-computation/experiments/chan_pak_four_contact_lift.py` for the [direct cover and coefficient checks](../04-computation/experiments/chan_pak_four_contact_lift.py). The all-width Fourier estimates above are analytic.
