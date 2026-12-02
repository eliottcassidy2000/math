# Recovering signed branches from parity in a multiplication table

**PROVED** for finite residue tables. Two labelled output populations from the same input, observed through row scores and a total, recover the entire distribution of the centers $z=3x$ at every odd modulus. The differences needed for inversion run along a Hamilton path. A separate individual test needs only one product bit when its row can depend on the known center. At Fermat primes the aggregate inversion survives every change of the two colors that respects negation.

The central-square atlas inherited from THM-4792 reads an edge from a modulus attached to its source. Here one modulus is fixed and all centers are allowed. The earlier hostile pair $9,11$ distinguishes the four good central cells from invertibility of each multiplication row. The extra observable here is the parity of the least representative of a product, together with a zero convention when aggregating. Branch signs label the two affine numerators. Positive odd integer realizations and their subsequent division by powers of two require their own lift data. [Central table and its convention](../session255_modular_collatz_20261111/central_table/README.md) · [Earlier directed-edge inverse](../blue_gate_collatz_octant_20261130/EDGES.md)

## A single input

Write $[t]_n\in\{0,\ldots,n-1\}$ and let $R_a(y)=[ay]_n\bmod2$. At even modulus every row gives the same bit for $z-1$ and $z+1$, since reduction preserves ordinary parity. At odd $n\ge3$, set $b=2^{-1}\bmod n$. The row $R_b$ separates the two candidates at every center except $z=-1$, and $R_{-b}$ separates them at every center except $z=1$. Indeed their products in the first row are consecutive residues, whose parities agree exactly across the wrap $n-1,0$. Negation gives the second claim. Thus the two fixed rows give a simultaneous test, or the known center chooses one successful row. These are exactly the two middle rows of the nonzero-index table.

For $z=3x$ with $3\mid n$, the first row succeeds for every $x$. For $3\nmid n$ every center occurs, and no single fixed binary statistic of the output can succeed everywhere. The candidate pairs are all edges of the odd cycle with step 2. The paired row bits give an optimal three-coloring of this cycle, using $00$ at zero and $01,10$ elsewhere. A known source is essential when naming the sign. At $3\nmid n$ both affine branches permute the residues and have the same uniform output law.

## The whole signed parity table

For odd $n=2m+1$ define $h_n(0)=0$ and $h_n(t)=(-1)^{[t]_n}$ elsewhere. Zero cells contribute no score. Equivalently the score is half the difference of the ordinary signed parity readings from rows $a,-a$. The distinction matters at nonunit multipliers, which can create zero products away from input zero. Form
$$
 P_n=(h_n(ay))_{1\le a,y\le m}.
$$

**Full rank at every odd modulus.** The $m$ rows form a rational basis for all functions $f$ on the residues satisfying $f(-y)=-f(y)$. Composite moduli use the nonunit rows.

For the proof work over $\mathbb C$. For each divisor $d>1$ of $n$, the rows with $\gcd(a,n)=n/d$ are the lifts of $h_d(uy)$ with $u$ a unit modulo $d$, up to sign, since $n/d$ is odd. They have additive Fourier support on characters of order dividing $d$. At modulus $d$, with $\omega=\exp(-2\pi i/d)$, direct summation gives
$$
 \sum_{y=0}^{d-1} h_d(y)\omega^{ky}
     =\frac{2}{1+\omega^k}-1=i\tan(\pi k/d).
$$
On the additive characters of exact order $d$, the frequencies $k$ are the units. Multiplication by the units permutes these coordinates regularly. The computed vector and its translates span the odd part precisely when every odd multiplicative character $\chi$ sees a nonzero coefficient. Here
$$
 \sum_{k\in U(d)}\chi(k)\tan(\pi k/d)
 =(1-2\chi(2)^{-1})\,\frac{2d}{\pi}L(1,\chi)\ne0.
$$
Indeed $\tan u=\cot u-2\cot(2u)$. The cotangent partial fractions grouped by residue class give the symmetric sum over positive and negative integers, equal to $2L(1,\chi)$ by oddness, after the factor $d/\pi$. Dirichlet nonvanishing applies to every nonprincipal character, including imprimitive ones. Ordering the divisors increasingly, smaller divisors have already spanned the lower-order frequency spaces. The new projections span the entire summand of order $d$. The matrix entries are integers, so the same rank holds over $\mathbb Q$. [Cotangent partial fractions, NIST DLMF 4.22.3](https://dlmf.nist.gov/4.22.E3) · [Dirichlet nonvanishing, MIT lecture 18](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf)

## A Hamilton path reconstructs the two branches

Let $\mu(z)$ be any rational population on $\mathbb Z/n$, and read the scores
$$
 T_{a,c}=\sum_z\mu(z)\,h_n(a(z+c)),\qquad 1\le a\le m,\quad c\in\{-1,1\}.
$$
For fixed $c$ this is $P_n$ times the vector $\mu(y-c)-\mu(-y-c)$ for $1\le y\le m$. Thus inversion gives differences on every edge of the reflection $z\mapsto-2c-z$. Its one unmatched vertex is $-c$.

The two matchings together are a Hamilton path between $-1$ and $1$. Their reflections generate translation by 4, which is transitive at odd $n$. The union is therefore connected, with $n-1$ distinct edges and degree at most two. Integrate the differences along the path and use the total $\sum_z\mu(z)$ to fix the additive constant. These $n$ scalar data have the minimum dimension among rational linear observations recovering arbitrary rational populations. In fact the square matrix of both score lists and the total has absolute determinant
$$
                          n\,|\det P_n|^2 .
$$
After the two copies of $P_n$, the remaining transformation consists of a tree's oriented incidence rows and the all-ones row. Deleting any one vertex column from the incidence matrix gives determinant $\pm1$ by leaf elimination. Its signed cofactors are constant because the incidence kernel consists of constants, giving determinant $\pm n$ after appending the total.

More generally offsets $c,d$ have undetectable populations constant on the orbits of their two reflections. These are the residues modulo $g=\gcd(n,c-d)$ paired by $z\leftrightarrow-2c-z$. The nullity before adding a total is exactly $(g+1)/2$. The total leaves $(g-1)/2$. If $\mu$ is known to be even, the zero-offset reflection is already available, so one offset $1$ and the total suffice.

For a population of original sources $x$, substitute its pushforward under $z=3x$. At $3\nmid n$ this determines the original population. At $3\mid n$ the sums over the three-element source fibres are exactly the available information. In this case the plus branch alone, even without the total, determines the pushforward. Its outputs are all $1\bmod3$, so its odd differences separate each mass from an opposite class of mass zero.

## Which colors can be changed at Fermat primes?

Let $p=2m+1$ be prime. Replace $h_p$ by any choice of $+1,-1$ at each nonzero residue, subject to $h(-y)=-h(y)$, and set $h(0)=0$. **Every such coloring has a full-rank half-table if and only if $p$ is a Fermat prime**, including 3. Moreover in the Fermat case every such determinant has exact 2-adic valuation $m-1$.

Equivalently, choose any circulant tournament on the labelled additive group by declaring $u\to v$ when $h(v-u)=1$. Each cell of the new half-table records the arc direction between $0$ and $ay$, using the multiplier $a$ as a relabelling. The theorem characterizes the prime orders at which every such tournament can measure the two signed populations. The incidence path above uses the reflection matchings and needs no tournament orientation.

Choose a primitive root. In exponent coordinates one full row is $w,-w$ for a word $w$ of length $m$. Reindexing the half-table by powers of the root merely permutes or negates rows and columns. Up to those operations its determinant is that of $Q(U)$, where $Q(t)=\sum_{j=0}^{m-1} w_jt^j$ and $U$ is the signed cyclic shift with characteristic polynomial $t^m+1$. This follows by identifying a row with its coefficient vector in $\mathbb Z[t]/(t^m+1)$ and shifting it successively.

When $p-1$ is a power of two, $m$ is a power of two. Write $Q=S+2E$, $S=1+t+\cdots+t^{m-1}$. Then
$$
 Q(U)(I-U)=2[I+E(U)(I-U)] .
$$
Modulo two, $I-U$ is nilpotent because $(I-U)^m=0\bmod2$, hence the bracket has odd determinant. Since $\det(I-U)=2$, the valuation is $m-1$. Conversely write $p-1=2^a t$ with $t>1$ odd. Use the periodic word with period $2^a$, half plus then half minus. A shift by $m=2^{a-1}t$ negates it. Its translates span at most $2^{a-1}<m$ dimensions. At 7 this gives rank one. Ordinary parity at the same prime has determinant of magnitude 4. Finally a prime of shape $2^s+1$ must have $s$ a power of two by the odd-power factorization.

### The canonical determinant and the cyclotomic class number

For the actual parity function define $r=\operatorname{ord}_p(2)$ and let $h_p^-$ be the relative class number of $\mathbb Q(\zeta_p)$. Then
$$
 |\det P_p|=\frac{2^{m-1}h_p^-}{p}
 \begin{cases}
    (2^r-1)^{m/r},&r\text{ odd},\\
    (2^{r/2}+1)^{2m/r},&r\text{ even}.
 \end{cases}
$$
This is a specialization of classical relative class-number machinery. To see the precise normalization, the signed shift evaluates $Q$ once for every odd character of the units. For each such $\chi$, this evaluation up to conjugation is
$$
 \frac12\sum_{y=1}^{p-1} h_p(y)\chi(y)
 =\chi(2)\sum_{k=1}^{m}\chi(k)
 =\chi(2)(\chi(2)^{-1}-2) B_{1,\chi},
 \qquad B_{1,\chi}=p^{-1}\sum_{k=1}^{p-1} k\chi(k).
$$
The last equality follows by substituting $[2k]_p$ for $k$ in the weighted sum. Kummer's formula gives $\prod_{\chi\ {\rm odd}}|B_{1,\chi}|=2^{m-1}h_p^-/p$. For odd $r$, every $r$-th root occurs $m/r$ times as $\chi(2)$. For even $r$, $2^{r/2}=-1$ and the roots of $X^{r/2}+1$ each occur $2m/r$ times. Taking products proves the formula. [Agoh, equation (1.2), *On the relative class number of special cyclotomic fields*](https://mathsapplication.com/wp-content/uploads/2023/07/10.13164-ma-2012-01.pdf)

At a Fermat prime $p=2^s+1$, $r=2s$ since $2^s=-1$ and $s$ is a power of two. The determinant specializes to $2^{m-1}p^{m/s-1}h_p^-$. The values at $p=3,5,7,11,13,17,23$ are $1,2,4,48,160,2176,273408$, respectively.

## Reading individual cells in binary

For every $n=2^s+1$, including composite $n$, the $s$ parity readings of a nonzero $y$ in rows $2,4,\ldots,2^s$, in that order, spell $y-1$ in ordinary $s$-bit binary. Indeed if $r_j=[2^j y]_n$, then $r_{j+1}=2r_j-nb_j$, where $b_j$ is the next binary digit of $y/n$. Reading parity returns $b_j$. The full integer obtained is $\lfloor2^s y/n\rfloor=y-1$. All words occur. Consequently $s$ one-bit observations are optimal even with adaptive row selection. Negation complements all bits and doubling shifts left, appending the complement of the outgoing bit.

The Hamming distances between the codes of $z-1$ and $z+1$, over centers with neither output zero, have counts $2^{s-j}$ for $1\le j<s$ and one at $j=s$. Indeed at $z=0$ the words are complements. At $2\le z\le n-2$ the code integers are $z-2,z$. Adding 2 toggles bit one and propagates through subsequent ones, giving distance $1+v_2(\lfloor(z-2)/2\rfloor+1)$. For $s\ge2$, bit one alone distinguishes every such ordinary pair. Its row $2^{s-1}=-2^{-1}$ is exactly the middle row singled out by the general test.

**FINITE-EXACT.** From this directory run `python3 -B tables_check.py`. It checks individual raw probes through modulus 101, whole binary codes through $s=12$, determinants at every odd modulus through 61 and complete two-branch matrices through 39. All sign colorings on half-words of lengths 1, 2, 4, 8 pass the exact valuation test. Every non-Fermat prime through 101 has the predicted singular periodic countercoloring. [Replay](tables_check.py)
