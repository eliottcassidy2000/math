# Cramer cancellation on the exact Chan–Pak fiber

**PROVED with finite seeds.** There are $\ge X^{1/2-o(1)}$ distinct odd $N\le X$ in each of the two classes $7\nmid N$ and $7\parallel N$ with **at least two exact witnesses** $N=hb+2uv$ by distinct ordered pairs of primitive ports, both inputs strong and of universal content one. The two witnesses even have different left $u$ and different right $v$. The qualifier concerns the arithmetic target family. Primality of $N$ or $N/7$ is not needed or asserted asymptotically. Prime and sevenfold prime examples appear below.

## Which arrows change?

In the [strict paired-parent convention](../05-knowledge/results/session259_arithmetic_graph_growth_20261111/SYNTHESIS.md) the edge $x\to z$ of the summand shadow means $z=x+y$ with $y>0$, $y\ne x$. Its multiplicand counterpart uses $z=xy$ with $x,y>1$, $x\ne y$. Every multiplicand arc lies in the summand shadow except $x\to2x$ for $x\ge3$. Reversing these arcs alone cannot restore missing **undirected** edges. A precise convention that does work is to complete the additive graph with its missing doubles pointing down. One then obtains the multiplicand graph by taking a subgraph and reversing exactly the retained doubling edges. The exceptional edge at $2,4$ is discarded. This loses the pairing of the two parents unless retained separately.

In the exact calculation, use a different bipartite incidence graph with two rows (two constructions) and two columns (coefficients of the free data). To compare equal-height readings reverse the signs of the **second row**. The two products in a $2\times2$ determinant come from the two perfect matchings. The wedge kills repeated columns by cancellation, and a nonzero minor is the uniqueness test. It cannot by itself certify that the selected numbers have tournaments.

## Two different coordinates with identical output at every continuation

Use the [ordinal law](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word), with $k$ the count after adding the marked apex. Its port in the converse is $(k,g+Q)$. Take left ports $(97,u_i)$ and put marked prefix $A_i$ before an arbitrary nonempty marked core $W$ starting with a tagged singleton. In particular $T_W=0$. Here are the certificates.

| $u_i$ | $g_i$ | $f_i$ | $P_i$ | $Q_i$ | $k_i$ |
|---:|---:|---:|---:|---:|---:|
| 115 | 329 | 5336 | 3156 | 2085 | 1721 |
| 121 | 329 | 5360 | 2436 | 2112 | 1355 |

Both left tournaments are strong on nine vertices. Their counts 97 are prime and larger than the order, hence $G=1$ by the singleton cover. Each right prefix apex can reach its whole prefix. If $W$ ends in an untagged singleton, the resulting right tournament is strong too. Run `python3 -B 04-computation/experiments/chan_pak_wedge_double.py` for [the exact edge masks and subset counts](../04-computation/experiments/chan_pak_wedge_double.py).

The [reversed-edge join](chan-pak-prime-port-matching.md#a-port-and-a-scale) of left port $i$ to the right port $(b_i,v_i)$ from $A_i W$ reads
$$
 N_i=(97g_i)(k_W-g_W)+(97P_i+2u_i f_i)Q_W+
             (97k_i+2u_i(g_i+Q_i))g_W .
$$
Matching the two variable coefficients involving $u_i$ produces
$$
 \begin{pmatrix}5336&-5360\\2414&-2441\end{pmatrix}
 \binom{u_1}{u_2}=\frac{97}2\binom{-720}{-366}.
$$
Its determinant is $-86136$. Cramer's rule forces exactly $(115,121)$ and the edge masks supply the independent realization test. Thus both readings equal
$$
             N=31913(k_W-g_W)+1533412 Q_W+722157g_W.            \tag{1}
$$
The right values differ since $v_2-v_1=27g_W+24Q_W>0$. This identity matches the ordinary integer, without a modular search. For transitive $W$ it gives the following examples, with $\gcd(b_i,P_{\rm right}(2))=1$ and $\gcd(b_i,v_i)=1$ checked directly.

| tags of $W$ | $N$ | $(b_1,v_1)$ | $(b_2,v_2)$ |
|---|---:|---:|---:|
| 1100 | 19442231 prime | 42883,66446 | 33877,66761 |
| 110010 | $69341153=7\cdot9905879$ with prime cofactor | 152429,237198 | 120383,238281 |


## Keeping both right ports primitive with content one

Use the [neutral choices and suffix estimates](chan-pak-realization-at-a-prescribed-answer.md#a-quadratic-test-with-arbitrary-exterior). For large $l$ set $r=\lceil l/\sqrt{\log l}\rceil$. Take $W$ to be

* the tagged transitive word $100$,
* a fully contacted ordinary 65 guard of two-slot count 976,
* $r$ neutral blocks of the same ordinary profile, changing the first $j$ of them for $0\le j\le r$,
* a transitive suffix $V$ of length $l$ with first bit one, last zero and all interior bits free.

Write $Z=W\setminus V$ for this prefix. Then $g_Z=65^{r+1}$, $f_Z=8\cdot976^{r+1}$, $T_V=0$. Let $q=Q_V$. The variable $q$ runs over the even integers in $[2^{l-1},2^l)$ and is independent of $j$. The two $v_i$ are independent of $j$ as well. The total ordinary and two-slot products before $V$ are $329g_Z$ and $f_i f_Z$. At all primes outside
$$
                  \mathcal S=\{2,3,5,7,13,23,29,47,61,67\}
$$
these are units. At fixed $j$ the suffix estimates therefore charge $O(p^{-2}+e^{-cl})$ to either test $p\mid(b_i,v_i)$ or $p\mid(b_i,P_{\rm right}(2))$ for sufficiently large $p\le l^2$.

Here are the small-place details. Impose $b_1,b_2$ both nonzero at odd primes up to a fixed large $R$. At 7 also ask that $N$ be a unit or exactly seven-divisible, as desired.

* Outside $5,13,7,47$ each $b_i$ has coefficient $329g_Z$ on $k_V$, a unit, with the rest affine in $q$. Thus at most two of the prime's residues for $k_V$ are excluded.
* At 7 and 47 use $b_i=k_i g_Z+P_i Q_W$ modulo the prime. Here $Q_W=Q_Z+f_Z q$ covers all classes. At 47 both $k_i$ are units. At 7 the choice $Q_W=2g_Z$ gives both $b_i=4g_Z$ and $N=0$ modulo seven. Taking $Q_W=0$ gives a unit $N$ and both $b_i$ units. In the former case the lift modulo 49 can avoid $N=0$ there since the coefficient on $q$ in (1) is a unit modulo seven and $31913$ is divisible by seven.
* At 5 and 13 cut just after the fully contacted guard. Both sides have ordinary count zero modulo the prime, and the first ends in a fully contacted block. The ordinal formula reduces $b_i$ to the product of the first $P$ and second $Q$. The first equals $976(8P_i+5\cdot329)$ modulo the prime since the initial $100$ has $P=4$. Both multipliers are units at both primes. The second is affine in $q$ with unit slope.

The fixed-modulus estimate for $k_V$ with $q$ applies to the unrestricted odd components of $k_V$ and all displayed conditions on $q$. At 49 the test does not require $k_V$ to be prescribed, since for each fixed $k_V$ one lift of $q$ is excluded. Equivalently apply the estimate directly to the transitive $V$, with empty exterior, so the scaling of $k_V$ is one. Thus at each $j$ a fraction
$$
               \gg \prod_{5\le p\le R,\ p\ {\rm prime}}(1-2/p)
                  \gg R^{-2/3}
$$
survives. The last bound follows by including all integers coprime to six from 5 to $R$ and summing logs. The four upper tails from $R$ to $l^2$ cost $O(1/R)+o(1)$, so choose $R$ large. By the singleton cover these tests already force $G=1$ on both sides.

At primes $>l^2$ fix $q$ and vary $j$. Each $b_i$ changes by $-2\cdot329g_Z/65$ per edit, a unit at every such prime. Both $v_i$ have log size $O(l)$ and hence $O(l/\log l)$ such prime divisors combined. Over the $r+1$ edits the unconditional lost fraction is $O(l/\log l)(1/l^2+1/(r+1))=o(1)$. Consequently $\gg 2^l$ suffixes have a successful edit choice.

## Counting answers rather than words

All targets have order of magnitude $X_l=976^{r+1}2^l$ by (1), since $Q_W\asymp X_l$ and $k_W\le g_W+Q_W$. For fixed $j$ their dependence on $q$ is a constant plus $a k_V+bq$, with $a=31913g_Z$ and $b=31913P_Z+1533412 f_Z>0$. At fixed low $\lfloor l/2\rfloor$ bits of $q$, the slope $s$ given by reading the suffix tags as a binary fraction is fixed up to $O(2^{-l/2})$. Moreover $k_V=(1+q)s+O(l)$ by the [binary expansion](chan-pak-prescribed-partner-density.md#2-working-backwards). Thus a common target forces $q$ into an interval of length $O(2^{l/2})$ at those fixed low bits, since $s\ge1/2$. This allows $O(1)$ choices. Hence each target has $O((r+1)2^{l/2})$ presentations. The ratios $X_{l+1}/X_l$ are bounded, proving the stated lower bound up to any sufficiently large $X$.

**OPEN.** A prescribed prime can still fail to belong to the image of (1). No inference of prime density from the two finite examples or from a count of odd integers is valid.

