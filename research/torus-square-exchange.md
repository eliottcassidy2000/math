# What changes when 32 + 32 becomes 31 + 33

**PROVED.** The move creates a square-sum edge and a primitive two-cycle term in tournament enumeration. On the marked subdivision it breaks the integer score. At order 64 the first surviving tournament bit comes from four cycles.

## Three marked parents at two scales

Take positive integers $a,b,c$ with $L=a+b+c$ a power of two. Use the **reciprocal** sides $x=1/a,y=1/b,z=1/c$ and require their strict triangle inequalities. The [fruit score](torus-fruit-collatz.md#1-a-fruit-test-for-adjacency) is
$$
 F=\tfrac12(x+y+z)(1/x+1/y+1/z)-3
 =\tfrac L2(1/a+1/b+1/c)-3.
$$
The [three marked barycentric coordinates](../05-knowledge/results/moore57_nonlinear_20261227/FRUIT.md#three-marked-parents) are $\ell=(a,b,c)/L$. Indeed $x\ell_1=y\ell_2=z\ell_3=1/L$.

**The only integral shape is $(1,1,2)$ up to scale and permutation, with $F=2$.** The distinction between sides and their reciprocals matters. The subdivision lengths themselves are degenerate at this solution.

Here is the proof using the [simultaneous congruences](../05-knowledge/results/moore57_nonlinear_20261227/FRUIT.md#recover-the-simultaneous-congruences). Divide by the common gcd and reuse $L$ for the reduced sum. Exactly one length is even. At each odd prime dividing a length, a unique highest valuation would give the reciprocal sum negative valuation. All three lengths cannot share the prime. Assigning the tied powers to their pairs therefore gives
$$
 a=sYZ,\quad b=ZX,\quad c=XY,
$$
with $s\ge2$ a power of two, $X,Y,Z$ odd and pairwise coprime, $Y\le Z$. Integrality forces $XYZ\mid X+s(Y+Z)$. Thus $X\mid Y+Z$, and $s\mid Y+Z$ by the perimeter. Write $Y+Z=srX$ with $r\ge1$. Then $YZ\mid1+s^2r$. The reciprocal triangle gives $s(Z-Y)<X$, whence
$$
 (s^2r^2-s^{-2})X^2 < 4YZ \le 4(1+s^2r).
$$
Writing $w=s^2r\ge4$ bounds $X^2$ by $4(1+w)/(w-1/4)\le16/3$. Thus $X=1$, $Z=Y=1$ and $sr=2$. Conversely $(2,1,1)$ works.

**Mixing law.** Each integral cell gives mass $(\mathbf1+e_i)/4$ with one distinguished parent $i$. Average the marked masses with positive weights summing to one, and let $t_i$ be the total weight distinguishing $i$. The resulting mass $\ell=(\mathbf1+t)/4$ still satisfies the reciprocal triangle. Its reciprocals lie between two and four, and equality in a triangle inequality would require two masses of $1/2$. Direct substitution gives
$$
 2-F=\sum_i\frac{t_i(1-t_i)}{1+t_i}.
$$
Since $F\ge3/2$ by Cauchy–Schwarz, integrality survives exactly when every cell chooses the same parent. Among $M\ge2$ equally weighted cells with at least two choices represented, the sharp bound is
$$
 2-F\ge \frac{3(M-1)}{(2M-1)(M+1)} .
$$
Indeed the summand is strictly concave. Transferring a cell from a smaller positive count to a larger or equal one decreases the sum strictly, until the counts are $(M-1,1,0)$ up to permutation. This bound does not require $M$ dyadic.

## From one exchange to a tournament term

For $0\le t<j$ put $(a,b,c)=(j-t,j+t,2j)$. Then
$$
 F=2+\frac{4t^2}{j^2-t^2},\qquad
 \text{reciprocal triangle}\iff t<(\sqrt5-2)j.
$$
The inequality follows by testing $1/(j-t)<1/(j+t)+1/(2j)$. At $j=32$ the first move replaces $(32,32,64)$ by $(31,33,64)$, raises the score by $4/1023$ and leaves the convex hull of integral cells, since $31/128<1/4$. The triangle still holds.

Write $T(n)$ for the number of unlabelled tournaments and $U_{2j}=T(2j)/2^j$ for $j\ge2$. Following the [even-sector calculation](euclid-a000568-every-even-cycle-sector-first-two-bits.md), an even permutation cycle precludes a fixed tournament. For odd cycle lengths $a_1,\ldots,a_h$ with multiplicities $m_q$, the normalized Burnside term is
$$
 \frac{2^{\sum_{i<k}\gcd(a_i,a_k)-h/2}}{\prod_i a_i\prod_q m_q!}.
$$
Indeed there are $(a_i-1)/2$ edge orbits within a cycle and $\gcd(a_i,a_k)$ between cycles. The valuation for $h\ge4$ is at least $h(h-2)/2-v_2(h!)\ge1$. An equal pair of odd lengths $j\ge3$ costs $j-2$ bits. Thus $U_{2j}$ is integral, and its parity counts unordered distinct coprime splits of $2j$. This gives
$$
 U_{2j}\equiv\varphi(2j)/2\pmod2.
$$
Factoring the totient gives odd parity precisely for $j=2$ or $j=p^a$ with $p\equiv3\pmod4$ prime and $a\ge1$. It is the base prime that has to be three modulo four, so $j=9$ qualifies.

For $j=2^d$, $d\ge1$, the two-cycle terms come exactly from odd $t$ in $[1,j)$. Their weights are
$$
 \frac1{j^2-t^2}=\frac{F+2}{4j^2}.
$$
Here $F$ denotes the rational formula even outside the triangle. At $j=32$ only $t=1,3,5,7$ of the 16 terms satisfy the triangle.

**The triangle restriction has a nonperiodic parity.** For $d\ge2$ the count of the retained terms is
$$
 \left\lfloor 2^d\alpha+\tfrac12\right\rfloor-2^{d-1},
 \qquad \alpha=(\sqrt5-1)/2.
$$
This counts the positive odd integers below $(2\alpha-1)2^d$. Since all terms are odd modulo two, their restricted sum has parity equal to the XOR of binary digits $d,d+1$ of $\alpha$ after the point. An eventually periodic XOR sequence would make the original digits eventually periodic with at most twice the period, contradicting irrationality. This is a restriction on cycle lengths. The full tournament parity vanishes for these $d$.

**The unrestricted fourth bit tests a Mersenne number.** For $d\ge5$,
$$
 U_{2^{d+1}}\equiv8[2^d-1\text{ is prime}]\pmod{16}.
$$
This specializes the [four-bit factorization](nemenyi-a000568-four-bit-factorization-and-fifth-cycle-sector.md). In fact the two-cycle sum $S(j)$ has exact valuation $d-1$. Start at $S(2)=1/3$. Pairing $t,t+j$ in $S(2j)$ gives $S(2j)\equiv2S(j)\pmod{2^{d+1}}$ because both odd denominators reduce to $j^2-t^2$. This proves the valuation by induction.

Sectors $h\ge6$ vanish modulo 16 by the same factorial bound. In the four-cycle sector only $(1,1,x,y)$ with $x<y$ coprime odd and $x+y=2j-2$ contribute, each giving 8, including $x=1$. Indeed four distinct parts already cost four bits, and a repeated part above one adds at least two bits per equal pair before the multiplicity factorials. The number of survivors is $\varphi(2j-2)/2$. Its parity is odd exactly when $j-1=p^a$ for $p\equiv3\pmod4$. Then $a$ is odd since $j-1\equiv3\pmod4$. For $a>1$ the quotient $(p^a+1)/(p+1)$ is odd and greater than one, impossible for $p^a+1=2^d$. This proves the test.

## The unique square boundary on the ternary ladder

On the [ternary ladder](collatz-7-21-63-square-sum-zsigmondy-chan-pak-ladder.md) the definitions $a_k=(7\cdot3^k-1)/2$, $b_k=a_k+1$ give $a_k+b_k=7\cdot3^k$ independently of any parity calculation. The new pair $(b_k-1,b_k+1)$ has square sum exactly when $k=2$. Indeed $(s-1)(s+1)=7\cdot3^k$ gives coprime odd factors differing by two. A factor one would give product three. The only remaining possibility splits $7$ and $3^k$, forcing $7,9$. Thus $b_2=32$.

In the square-sum graph on $1,\ldots,32$ there is no edge of sum 64. Adding 33 creates just one such edge, $31$–$33$. It occurs in the cycle edit of [THM-4851, square-sum prehistory](../01-canon/theorems/THM-4851-the-prehistory-of-the-square-sum-numbers-unique-cycles-at-32-and-33-terminal-spectrum-with-the-hole-at-39.md). The edit deletes $5$–$31$ and $20$–$16$, reverses the intervening segment and adds $5$–$20$, $31$–$33$, $33$–$16$. The equal pair $32+32$ was never a graph edge. The new pair gives a single two-cycle summand $1/1023$, while the surviving bit of $U_{64}$ comes from the four-cycle sector because $31$ is prime. In particular $v_2(T(64))=35$.

**FINITE-EXACT.** Run [the checker](../04-computation/experiments/torus_square_exchange.py) with `python3 -B 04-computation/experiments/torus_square_exchange.py`. The [output](../04-computation/experiments/torus_square_exchange.txt) includes all odd partitions at even orders through 64 and the cycle edit. Cycle uniqueness is inherited from THM-4851.
