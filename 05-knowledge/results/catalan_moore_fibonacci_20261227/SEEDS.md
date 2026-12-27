# Generating the two prime pairs from one seed

**PROVED.** This gives a second way to change coordinates. In [the translation experiment](QUARTET.md) all four entries moved by the same amount. Here the **two seeds** move by a Fibonacci step and we regenerate the other two entries. The experiments have different rank laws.

## Two operations on the same labelled tree

Use the strict two-parent convention of [Session 259](../session259_arithmetic_graph_growth_20261111/SYNTHESIS.md). Keep both parent labels and require them to be distinct. Take integers $2\le a<b$, starting at time zero. At each round keep the old set and adjoin all allowed results of the chosen operation. Follow the two paths that combine the first new value with one seed, then with the other.

| Place | Addition | Multiplication |
|---|---|---|
| First child | $a+b$ | $ab$ |
| Use $a$ again | $2a+b$ | $a^2b$ |
| Use $b$ again | $a+2b$ | $ab^2$ |
| Both orders of the two further steps | $2(a+b)$ | $(ab)^2$ |

Only the two displayed paths are compared. At $(2,3)$ the two columns give $5,7,8,10$ and $6,12,18,36$. The last equalities are legitimate even when doubling or squaring a child directly would repeat a parent. In particular $36=2\cdot18=3\cdot12$. The product shadow contains $6\to18$ and the quotient identifies the other factor 3. A static arc alone does not certify that 3 is available at a given round. [The graph conventions and the doubling exception](QUARTET.md#which-arrows-reverse) matter here.

## A whole interval of reversals

Retain the pairs $I=(b,a+b)$ and $E=(a,2a+b)$. Comparing outer minus inner,
$$
 \Delta_+=(3a+b)-(a+2b)=2a-b,\qquad
 \Delta_\times=a(2a+b)-b(a+b)=2a^2-b^2 .
$$
For the product comparison the pairs are the same **integer labels** as in the sum comparison. The second pair uses the additive child $2a+b$ as a factor. This differs from following the pure multiplication column above.

An arrow from lower to higher score reverses exactly when $\sqrt2<b/a<2$. At 2 the sums tie. The Fibonacci update
$$
 F=\begin{pmatrix}0&1\\1&1\end{pmatrix},\qquad
 (a,b)\longmapsto(b,a+b)
$$
acts on the ratio by $r\mapsto1+1/r$. It sends this interval inside $(3/2,1+1/\sqrt2)$, itself strictly inside the reversal interval. Hence **every subsequent step still reverses the comparison**. In fact from any $r>1$ the first step gives a ratio in $(1,2)$ and the second one in $(3/2,2)$.

The two directed unit gaps $\Delta_+=1,\Delta_\times=-1$ force $b=2a-1$ and then $2a(a-2)=0$. Thus **only $(2,3)$ works**, with no primality hypothesis on the seeds. Here
$$
 I=(3,5),\ E=(2,7),\quad 8=2^3,\ 9=3^2,\quad 15=3\cdot5,\ 14=2\cdot7.
$$
The next seed $(3,5)$ has gaps $1,-7$, so reversal persists while its magnitude changes. On the Moore line $a=n-1,b=n$ the entry $a+b$ is the spectral gap $2n-1$, and $2a+b=3n-2$ agrees with $d=n(n-1)+1$ precisely at $n=3$ for $n\ge2$. This explains why the [Moore construction](AXES.md#the-two-sums-meet-at-a-single-index) selects the same quartet.

**A second reading.** The defect $b^2-2a^2$ is a Pell norm. Keeping only the unit product gap gives the equation $b^2-2a^2=1$, whereas keeping only the unit sum gap gives a line. Multiplication of $b+a\sqrt2$ by $3+2\sqrt2$ preserves the norm, sending $(2,3)$ to $(12,17)$ with gaps $7,-1$. This separates the two possible ways of generalizing the initial example.

## All primitive seeds have four independent logarithms

Suppose $\gcd(a,b)=1$. Among $a,b,a+b,2a+b$ all pairs are coprime except possibly $b,2a+b$, whose gcd divides 2. The first and third entries therefore have private primes. For the remaining two to be dependent they would both have to be powers of two. If $b$ is such a power it is at least 4 and $a$ is odd, so $2a+b>2$ is 2 modulo 4. Thus the four entries are multiplicatively independent. By [the cited logarithm theorem](QUARTET.md#exact-use-of-schanuel) their real logs are algebraically independent. This holds at **each** Fibonacci step, since the step preserves the gcd. It makes no joint independence claim across overlapping steps. In contrast, translating the entire quartet by one gives rank two.
