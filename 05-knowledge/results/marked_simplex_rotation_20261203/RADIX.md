# The first broken simplex radix and the signed Boolean cube

Write \(w_i=S_d(i+1)=\binom{d+i}{i}\), so \(w_0=1\). The integral prefix has unique shortest digits and the maximum cost just below its top is harmonic. The preceding incomplete-block theorem still uses only the old denominations because its targets lie below the next one. Here the target is large enough to use the first denomination whose ratio to its predecessor is nonintegral. [Integral and partial blocks](../integer_decomposition_geometry_20261203/BUDGETS.md) · [Distribution of the old digit cost](../pollock_ferrers_local_moves_20261203/SIMPLEX.md)

**PROVED.** Let \(t\) be the smallest positive integer that does not divide \(d\), and write \(t=p^a\). On the enlarged bank \(w_0,\ldots,w_t\), largest-first gives a shortest decomposition for **every** amount exactly when \(a=1\) and \(d\equiv1\pmod p\). In all other cases a counterexample already occurs **below \(w_{t+1}\)**, so adding all larger simplex denominations cannot repair that greedy choice. The passing dimensions have natural density
\[
 \sum_{p\ {\rm prime}}\frac1{p\operatorname{lcm}(1,\ldots,p-1)}
 =0.6857532218537\ldots .
\]
Passing this test only governs the bank through the first failed ratio. Later denominations can change greedy optimality.

For example, in dimension \(420\) the old full prefix needs as many as 1,089 pieces. Set \(A=w_7=488761105565010\). The next coin is \(B=w_8=107A/2\). At \(N=54A=26393099700510540\), the largest-first decomposition uses **161** pieces. The unique optimum is **54 copies of \(A\)**. This excess 107 is the largest possible for this eight-step bank. On the first full lower-digit block after the break, \(B\le N<B+A\), a fraction \(23202/73627\) of all targets suffer a strict greedy loss.

## What one extra denomination can cost

Suppose \(1=w_0\mid w_1\mid\cdots\mid w_k=A<B\), with strict inequalities and \(B=qA+s\), \(0<s<A\). Write \(c(n)\) for the minimum old cost, computed by mixed-radix digits. It satisfies \(c(n+m)\le c(n)+c(m)\) and \(c(n+bA)=c(n)+b\) for integers \(b\ge0\). If \(N=hB+x\), \(0\le x<B\), dropping \(j\le h\) greedy top coins changes the cost from \(h+c(x)\) to \(h-j+c(x+jB)\). Put \(b_j=\lceil jB/A\rceil\). Subadditivity gives
\[
 c(x+jB)+c(b_jA-jB)\ge c(x+b_jA)=c(x)+b_j.
\]
At \(x=b_jA-jB\) this is equality. Thus the greatest saving attainable by skipping exactly \(j\) top coins is \(c(b_jA-jB)+j-b_j\), attained at \(N=b_jA\) with \(h=j\). For each fixed target, increasing the number skipped by \(A/\gcd(A,B)\) adds \((B-A)/\gcd(A,B)>0\) to the resulting cost. Consequently the **exact greatest greedy excess** is
\[
 \max_{0\le j<A/\gcd(A,B)} \bigl(c(b_jA-jB)+j-b_j\bigr).
\]
The enlarged bank is optimal under greedy iff \(c(A-s)\le q\): this is necessary at \(N=(q+1)A\), and sufficient by the one-step bound applied successively at \(x,x+B,\ldots\). The criterion is the divisible-prefix case of the classical one-point theorem for change-making. Here the full-period formula additionally gives the maximum size of the loss. [One-point theorem and its attribution, §2](https://arxiv.org/abs/0801.0120)

## Why the cube distinguishes good dimensions

The least nondivisor \(t\) is a prime power: otherwise it is the least common multiple of smaller prime powers, all of which divide \(d\). Put \(L=p^{a-1}\), \(D=d/L\), and \(r=D\bmod p\in\{1,\ldots,p-1\}\). Take \(k=t-1\), \(A=w_k\), \(B=w_t\). Then \(B/A=1+D/p=q+r/p\), \(q=(p-r+D)/p\) and \(A-s=(p-r)A/p\). In particular \(p\mid A\).

For any \(1\le u<p\), let \(v_i\) be the least nonnegative residue of \(uA/w_i\) modulo \(p\), \(0\le i\le k\). Then \(v_0=0\), \(v_k=u\). The digit on \(w_{i-1}\) of \(uA/p\) is \(((1+d/i)v_i-v_{i-1})/p\), by long division from the top. Summing the digits telescopes to
\[
              c(uA/p)=\frac{u+d\sum_{i=1}^k v_i/i}{p}.
\]
For the one-step witness use \(u=p-r\). A radix \(1+d/i\) is 1 modulo \(p\) unless \(i=mL\), when its residue is \((m+r)/m\). Thus \(v_i\) is constant on indices \(mL\le i<(m+1)L\). Starting at the top and writing \(z=p-1-m\), its residue on that block is
\[
               (-r)(-1)^z\binom{r-1}{z}\pmod p .
\]
Indeed its product before the factor \(-r\) is \(\prod_{h=1}^z(h-r)/h\). It vanishes as soon as \(z\ge r\); the bottom block can include \(i=0\), which contributes nothing. The surviving coefficients are precisely the signed rank coefficients of a Boolean cube on \(r-1\) optional sites. Its rank polynomial gives \(2^{r-1}\) at unit activity and its dilute scaling gives the familiar exponential. Here the relevant operation is evaluation at \(-1\), **followed by** reading the individual coefficients as least nonnegative residues to compute actual digits. [Colored staircase cancellation](../colored_ferrers_recursion_20261203/RADIX.md)

The witness's excess is
\[
 c((p-r)A/p)-q=\frac d p\left(\sum_{i=1}^k\frac{v_i}{i}-\frac1L\right).
\]
If \(r\ge2\), the signed coefficients sum to zero over the integers by \((1-1)^{r-1}=0\). Each of the \(r\) coefficients is nonzero modulo \(p\), since \(r-1<p\). Their least nonnegative representatives therefore sum to a positive multiple of \(p\). Each occurs at \(L\) indices, so \(\sum v_i/i\ge Lp/(Lp-1)>1\). This forces strict greedy loss. If \(r=1\), just the top block has nonzero residue \(p-1\). For \(L=1\) its weighted sum is one and the global one-point test passes with equality. For \(L\ge2\) the sum is at least \(L(p-1)/(pL-1)>1/L\), which again forces failure.

For any failing dimension, \(N=(q+1)A\) is below \(2B\). Its only candidates use zero or one \(B\). Without \(B\) it needs \(q+1\) copies of \(A\); using \(B\) costs more. For \(d\ge t\), the subsequent interval length \(w_{t+1}-B=Bd/(t+1)\) exceeds \(A\) since \(B\ge2A\). The cases \(d<t\) reduce to \((d,t)=(1,2),(2,3)\) because \(t-1\mid d\) and, for \(t\ge3\), \(t-2\mid d\). Only dimension 2 fails, at \(12<15\). The witness is thus valid for the full simplex sequence. For the density, the passing condition for a specified prime \(p\) picks one residue class modulo \(p\operatorname{lcm}(1,\ldots,p-1)\) by CRT. These classes are disjoint. Terms with \(p>M\) together have upper density at most \(1/\operatorname{lcm}(1,\ldots,M)\). This proves both the density formula and a rigorous truncation error.

## Unbounded approximation ratio at the first failed step

**PROVED.** For each prime \(p\ge3\), take \(d\) divisible by \(\operatorname{lcm}(1,\ldots,p-1)\) with \(d\equiv-1\pmod p\). There are arbitrarily large such \(d\) by CRT. On the corresponding enlarged bank the maximum additive excess is **exactly \(d(H_{p-1}-1)\)**. At the maximizing height \((q+1)A\), the full simplex greedy-to-optimum ratio tends as \(d\to\infty\) to \(pH_{p-1}-(p-1)\). Hence even at the first failed ratio there is no dimension-independent multiplicative approximation factor.

Indeed \(L=1,r=p-1\) and \(q=(d+1)/p\). For \(1\le j<p\) one has \(b_j=j(q+1)\) and \(b_jA-jB=jA/p\). The digits use residues \(v_i=(-ji)\bmod p\), since \(\prod_{n=i+1}^{p-1}(n-1)/n\equiv-i\pmod p\). As \(i\) runs from 1 to \(p-1\) these permute \(1,\ldots,p-1\). For \(j=1\) their values \(p-i\) decrease with \(i\), giving the largest weighted sum \(\sum v_i/i\) by rearrangement. The saving is \((d/p)(\sum v_i/i-j)\); its maximum is at \(j=1\), with the stated value. Division by the optimum \(q+1\) gives the ratio limit.

## Four visible carries in dimension 420

The radices are \(421,211,141,106,85,71,61\). The mixed-radix digits of \(A/2\) from the bottom are \((0,0,0,53,42,35,30)\). Here the search period \(A/\gcd(A,B)\) is two. For each target one only needs to compare keeping all greedy \(B\)'s with dropping one. In particular \(c(A/2)=160\) proves the exact maximum loss of \(160+1-54=107\).

For \(N=B+x\) with \(0\le x<A\), let \(C_i\in\{0,1\}\) be the four carries produced by adding \(A/2\) to the old digits of \(x\). The saving from dropping \(B\) is
\[
       105C_4+84C_5+70C_6+60C_7-212.
\]
This follows by counting the number of pieces removed by each carry. Any two weights sum to at most 189 and any three sum to at least 214. The optimal decision is therefore a **three-out-of-four threshold**. For uniform \(x\), all old digits are independent and uniform in their proper radix ranges. On a digit with radix \(R\), added digit \(v\), and incoming carry \(e\), the number of choices giving an outgoing carry is \(v+e\); the other \(R-v-e\) choices give zero. Enumerating the 16 binary histories gives probability exactly \(23202/73627\) of a strict greedy failure. A common activity on the four sites would count only their number, whereas their ordered carry transitions determine the probability.

Run `python3 -B radix_check.py` from this directory. The checker evaluates all dimensions through 15,000, uses independent shortest-path recurrences for the small enlarged banks whose certificate windows fit 75,000 units before the last block, and enumerates all 16 carry histories in dimension 420. [Exact replay](radix_check.py)

## All rows available, with the dimension fixed

**PROVED.** Fix \(d\ge2\), let \(G(n)\) be the number of pieces produced by repeatedly taking the largest ordinary \(d\)-simplex number at most the remainder, and set \(G(0)=0\). Write \(\alpha=1-1/d\). For a uniform integer \(0\le N<X\), the mean of \(G(N)\) is \(\log_{1/\alpha}\log X+O_d(1)\). The fluctuations around this center are bounded in probability. More precisely the excess above the center is uniformly bounded, and for every real \(s\ge0\) the probability of a deficit of at least \(s\) is at most \(C_d\exp(-\alpha^{-s})\) for large \(X\). The same proof applies to any strictly increasing sequence of positive integer denominations containing 1 and given eventually by a polynomial of degree \(d\) with positive leading coefficient.

For the upper bound, a positive remainder of size \(n\) leaves at most \(M n^\alpha\) after one greedy step, by the polynomial gap bound. After \(j\) steps any positive remainder has logarithm at most \(\alpha^j\log X+(\log M)/(1-\alpha)\). Taking \(j=\lceil\log_{1/\alpha}\log X\rceil\) leaves a bounded remainder, payable in boundedly many ones.

For the lower tail, put \(F_b(X)=\#\{0\le n<X:G(n)\le b\}\) for integer \(X\ge1\), and \(e_b=1-\alpha^b\). Divide \([0,X)\) into a singleton for 0 and consecutive blocks on which the first greedy choice is fixed, truncating the last block at \(X\). The number of blocks is \(\le M'X^{1/d}\), with \(M'\ge1\). Within each positive block of length \(y\), the possible remainders are exactly \([0,y)\). Thus \(F_b(X)=\sum_y F_{b-1}(y)\) for \(b\ge1\), including the singleton with value \(F_{b-1}(1)=1\). Start with \(F_0=1\). If \(F_{b-1}(y)\le K y^{e_{b-1}}\), concavity gives
\[
 F_b(X)\le K(M'X^{1/d})^{1-e_{b-1}}X^{e_{b-1}}.
\]
Iteration bounds \(F_b(X)\le (M')^d X^{e_b}\) **uniformly in \(b\)** because \(\sum_{j\ge0}(1-e_j)=d\). At \(b\le\log_{1/\alpha}\log X-s\) division by \(X\) gives the stated double-exponential tail. Summing this tail yields the mean estimate.

For fixed \(b\ge0\) the exponent is exact: \(F_b(X)\sim K_bX^{e_b}\). Write \(c\) for the leading coefficient of the denomination polynomial and \(K_0=1\). For \(b\ge1\) one has
\[
 K_b=\frac{K_{b-1}(cd)^{e_{b-1}}c^{-e_b}}{1+(d-1)e_{b-1}}.
\]
Indeed the gap of a full block at index \(j\) is asymptotic to \(cdj^{d-1}\). Use the induction asymptotic on those gaps and sum the powers \(j^{(d-1)e_{b-1}}\) through the last full block index, asymptotic to \((X/c)^{1/d}\). The final partial block contributes at most the contribution from one further full block, of lower order than the whole sum.

The repo's Waring transfer supplies a fixed upper bound for the *optimal* budget at each \(d\). Largest-first is therefore suboptimal on a density-one set for **every** fixed \(d\ge2\). In dimension three more is available: outside \(O(X^{211/243})\) heights in \([X,2X]\), there are five **distinct positive tetrahedral** summands even though greedy takes **more than five**. For the former claim use the earlier exception bound \(O_\epsilon(X^{5/6+\epsilon})\) with \(0<\epsilon<17/486\); for the latter take \(e_5=1-(2/3)^5=211/243\). [Uniform budget via Waring](../pollock_ferrers_local_moves_20261203/SIMPLEX.md) · [Almost-all five tetrahedra](../pollock_middle_axes_20261203/FIVE.md)

Finally, the same greedy dynamics contains a literal Boolean cube of any finite dimension \(h\). Choose the next denomination \(a\) larger than the sum of all already marked denominations and with its gap to its own successor larger than that sum. This is always possible for \(d\ge2\). Every subset has a distinct target, and greedy reads precisely its selected labels, largest first. Indeed the sum of smaller selected coins never reaches the next denomination above the current one. Thus the exact greedy-length polynomial of these targets is \((1+x)^h\), with \(2^h\) distinct targets, dilute limit \(e^\lambda\) at \(x=\lambda/h\), and one all-marked target. On this cube the proportion where greedy could be optimal is at most \(2^{-h}\sum_{i=0}^{g_d}\binom hi\), tending exponentially to zero for fixed \(d\) and its finite optimal row bound \(g_d\). This cleanly separates the unique selected set on an optional-site cube from optimality among all simplex decompositions.
