# One ordinary count determines a long first field over any free two-apex suffix

**PROVED.** Start with any $m$ fully independent two-apex letters of the [primitive sevenfold splice](chan-pak-spliced-independent-apices.md). There is a correction in front of them of length $O(\sqrt m)$ such that over this corrected suffix a **single** ordinary path count determines a further $m-O(\sqrt m)$ leading binary digits. The inverse uses one linear congruence and a check in the integers. It is valid for either the lower height or the exact sevenfold partner.

The decoder needs the corrected suffix as input. At scale $6^{m+O(\sqrt m)}$ there are $8^{m-O(\sqrt m)}$ presentations in this family on strong boards, after choosing just one correction per original suffix. At any named integer the candidate list drops to at most one per suffix. This is a reduction of the search and gives at least $2^{m-O(\sqrt m)}$ distinct counts already over any one chosen suffix. It does not assert that all the different suffixes give different counts or that every target is attained. Chan–Pak remains **OPEN**.

## 1. The one-reading inverse

Use letters $2u_i+v_i$, where $a\to b$ and $u_i,v_i$ indicate wins of $a,b$ against the $i$th vertex of a transitive chain. The chain beats a terminal $B$ which beats both apices. Write $A_j=K_j(B)$ for its ordered cover counts allowing empty slots. The [certificate](chan-pak-spliced-independent-apices.md) permits replacing $B$ by a terminal $C$ which multiplies each of $A_1,A_2,A_3$ by seven.

A prefix $U$ consists of binary digits on the $a$ row and only zeros on the $b$ row. Require $U$ to start in one and end in zero. Let $D$ be the rest of the board without $a$, including $b$. Let $h=H(D)$, $H_0$ be the count after restoring $a$ but without the prefix, and $L$ be the number of ordered splits of $D$ into two paths where the first is nonempty and ends at a vertex beating $a$. The second may be empty. The [one-apex cut formula](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md) gives
$$H(U)=H_0+L U+hF(U),\qquad F(0)=0,\quad F(2t+i)=F(t)+(1-i)(t+(t\bmod2)).$$
Indeed the prefix beats all of $D$. Splitting at $a$, if the second path uses no prefix vertices the contribution is $H_0$ by the last zero. Otherwise the choice of first prefix vertex on the second path gives a total of $U$ assignments when the first path uses some of $D$. When it uses none, the weighted binary inversion rule gives $F(U)$ assignments.

Put $g=\gcd(h,L)$, $q=h/g$. For a target $p$, first require $g\mid p-H_0$, then solve
$$U\equiv ((p-H_0)/g)(L/g)^{-1}\pmod q.$$
The modulus $q$ is odd. In $[0,2^\ell)$ with $2^{\ell-1}\le q$ there is at most one **even** solution. Compute the least nonnegative residue, add $q$ if it is odd, test the length and evaluate the original formula. This is an exact membership test at the selected suffix and prefix length. Replacing $B$ by $C$ scales the three coefficients by seven, since the identity holds for every $U$ and $h$ itself uses just one apex. Thus the same inverse applies to $7p$.

## 2. First correction. Keep a binary slope primitive enough

For a suffix $w$ of length $m$ let $v$ be its $b$ row and define
$$
 d_0=A_1\left(1-\sum_{i<j}v_i v_j(2^{j-i-1}+[j=i+1])\right)
       +A_2\sum_i v_i2^{m-i},\qquad
 \lambda_0=2^m A_2-A_1\sum_i v_i2^{i-1}.
$$
Here $d_0$ is the count with $a$ omitted. This follows from the same split at $b$, now allowing a final one. Equivalently the singleton terminal gives the usual inversion count plus one, and changing the terminal to $B$ gives the same response in $A_1,A_2$ with coefficient of $A_2$ equal to the binary value of $v$. To see that coefficient directly, two terminal runs require that the path after $b$ begin at a winning chain site and leave all later sites free to choose sides. The coefficient of $Q_2=A_2-2A_1$ is therefore that value.

Prepend $s$ sites with $b$ row $10^{s-1}$ and $a$ row zero, $s\ge2$. The new pair of quantities is
$$d=d_0+2^{s-1}\lambda_0,\qquad \lambda=2^s\lambda_0-A_1.$$
Consequently $\gcd(d,\lambda)$ divides the fixed odd number $T=2d_0+A_1$, with $\log T=O(m+1)$.

There is a choice $2\le s\le1+\lceil\sqrt m\rceil$ with $\log\gcd(d,\lambda)=O(\sqrt m)$. Average over these $N=\lceil\sqrt m\rceil$ choices. For any prime power $P=p^e\mid T$, the part up to $v_p(A_1)$ costs in total at most $\log A_1$, a constant. Above that, $P\mid\lambda$ requires $v_p(\lambda_0)=v_p(A_1)$ and places $s$ in one class modulo the order of 2 modulo $P'=p^{e-v_p(A_1)}$. For orders $j\le N$ sum the contribution of the probability term $1/j$ using
$$\sum_{P':\ \operatorname{ord}_{P'}(2)=j}\log p \le\log(2^j-1).$$
This follows by counting the prime powers dividing $2^j-1$. The remaining $1/N$ endpoint errors and all larger orders cost at most $2\log T/N$. This proves the assertion by averaging.

## 3. Second correction. An inverse from rational digit differences

Prepend another $r\ge3$ sites with $b$ row $10^{r-1}$, leaving $a$ free at positions $2,\ldots,r-1$ and zero at the ends. Then
$$ h=d+2^{r-1}\lambda,\qquad G=\gcd(h,d)=\gcd(d,\lambda). $$
The first equality comes from section 2 and the second uses oddness of $d$. In particular $h\gg 2^m$ since $A_2>A_1$ gives $\lambda_0\ge 2^m(A_2-A_1)$.

Turning on the $a$ bit at site $j$, $2\le j<r$, decreases $L$ by exactly
$$D_j=d\,2^{j-1}+\lambda\,2^{r-j+1}3^{j-2}.$$
Here are details of the split count. Write $T_0$ for the old suffix excluding both apices, so $H(T_0+b)=d$. The number of splits of $T_0$ with first path empty or ending at a vertex beating $b$ is $\lambda$. This follows by the same formula for a single isolated leading win of $b$ followed by at least one zero, since with $b$ alone the chain has inversion cost $F(2^i)=2^i$ for $i\ge1$.

Count splits of $D$ whose first path ends at $j$. If $b$ lies on the second path then the first path uses only chain sites through $j$. There are $2^{j-1}$ choices. They all give the base term $d$, and those leaving site 1 on the second path also get the isolated-win correction. The $r-j$ final sites must be on the second path, and each of $2,\ldots,j-1$ is either on the first path or contributes a factor two to that correction. Thus the extra term is $\lambda\,2^{r-j}3^{j-2}$. If $b$ lies on the first path its next site must be 1 to reach $j$. Each intermediate site can go before $b$, after $b$ but before $j$, or on the second path. Each site beyond $j$ can go before $b$ or on the second path. The remaining split of $T_0$ contributes $\lambda$, giving the same extra term again. This proves the formula independently of the other $a$ bits.

Work modulo $h$. The increment simplifies to
$$D_j\equiv d\left(2^{j-1}-(3/2)^{j-2}\right)\pmod h .$$
For every divisor $M$ of $h/G$, the residue of $L$ modulo $M$ need not itself be uniform if $G$ shares factors with $M$. Use instead the event $M\mid L/G$ **when $G\mid L$**, or more generally the event that $L$ belongs to any prescribed residue class modulo $GM$. After cancelling $G$ in differences, $d/G$ is invertible modulo $M$. For $k\le r-2$ the first $k$ variable bits have distinct responses modulo $GM$ whenever $4^k<M$. Indeed clear $2^{k-1}$ in the displayed coefficients for $j=2,\ldots,k+1$. A nonzero signed sum cannot vanish since the largest differing denominator gives an odd integer after clearing just that denominator. At $j=2$ the rational coefficient itself is one. The cleared sum is smaller in absolute value than $4^k$ by the geometric sum of the $2^{j-1}$ terms. In particular for random independent $a$ bits the probability of any one residue modulo $GM$ is
$$O(M^{-1/2}+2^{-(r-2)}).$$

Apply this to prime powers $p^e\mid h$ above $v_p(G)$ by using only the $p$-part of $G$ in this cancellation. This is the identical argument modulo $p^e$ after cancelling $p^{v_p(G)}$ in the differences. Put $M=p^{e-v_p(G)}$. Therefore
$$
 \mathbb E\log\gcd(h,L)\le\log G+
 O\left(2^{-(r-2)}\log h+\sum_{p^i\mid h/G}(\log p)\,p^{-i/2}\right).
$$
The last sum is $O(\sqrt m)$ when $r=O(\log(m+2))$. Terms $p^i>m$ contribute at most $(\log h)/\sqrt m$. For smaller powers, the elementary bound $\sum_{p^i\le x}\log p=O(x)$ and dyadic summation suffice. For completeness, prime powers strictly between $u$ and $2u$ including $2u$ contribute at most $\log\binom{2u}u\le 2u\log 2$ by the factorial valuation formula, and the dyadic intervals sum geometrically.

Take $r=3+\lceil\log_2(m+1)\rceil$. At least half the choices give $\log g=O(\sqrt m)$. The correction can be found by checking only polynomially many $s$ and bit sets. All required counts use the fixed-size [two-apex transfer](chan-pak-two-apex-23-61.md). Hence the inverse of section 1 applies at a common length $\ell=m-O(\sqrt m)$, uniformly for every original suffix.

## 4. The surviving search

Fix one correction per suffix at this length. There are $4^m 2^{\ell-2}$ presentations. Counts have size $\asymp 2^\ell 3^{m+r+s}$ with constants depending only on $B$. For the upper bound, while reading the leading field, $b$ beats no site, so one of the three slots cannot begin yet in either apex order. These sites have only two assignments each. For a lower bound use order $a,b$, put the first site in the middle slot, distribute the remaining prefix between the first two slots, and put the first site of the second correction in the final slot. The remaining sites have three unconstrained choices when using three nonempty terminal runs. These assignments also exhibit the required incidence for strength, since every chain vertex reaches the terminal, the terminal beats both apices, $a$ beats the first site and $b$ beats a chain site.

For a proposed $p$ the congruence gives at most one candidate $U$ at each of $4^m$ corrected suffixes, and the same candidate works for $7p$ on the companion when it is exact. The missing implication is that some such prefix passes the final integer test. Many input words, even with an inverse conditional on the suffix, do not rule out common holes across all suffixes.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_single_prefix_inverse.py`. The [replay](../04-computation/experiments/chan_pak_single_prefix_inverse.py) checks all 765 instances with $0\le m\le3$, $2\le s\le4$, $3\le r\le5$, and a length-128 example with $s=12,r=8$. In that example $g=17$ and a 568-bit prefix is recovered from its count, with the same inverse for the septuple. The finite example benefits from the large fixed terminal constants.
