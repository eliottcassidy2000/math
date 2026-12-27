# The prime pairs supply the next Fibonacci factor

**PROVED here.** The two matrices that measure the consecutive powers and their summands give successive factors on a quadratic orbit. The determinant 11 depends on the [placement of the four primes](../hyperelliptic_kernel_catalan_20261129/ADDITIVE.md). We put the outer pair in row one, the inner in row two, each in increasing order.

## An exact change of integer bases

For the [two-seed construction](SEEDS.md) put $q=b-a$ and write
$$
 W(a,b)=\begin{pmatrix}a&2a+b\\b&a+b\end{pmatrix},\qquad
 F=\begin{pmatrix}0&1\\1&1\end{pmatrix}.
$$
The same two unimodular matrices work for every $2\le a<b$,
$$
 U=\begin{pmatrix}0&1\\-1&1\end{pmatrix},\qquad
 P=\begin{pmatrix}1&2\\0&-1\end{pmatrix},\qquad
 \boxed{U W(a,b) P=bI+qF}.
$$
Indeed the rows after the first change are the inner pair and the difference of the two pairs. After the second they are $(b,q)$ and $(q,b+q)$. This identifies the source and target bases, which a determinant alone would leave unspecified. To recover the original row sums, act on $(3,-1)^\mathsf T=P^{-1}(1,1)^\mathsf T$ and undo $U$.

Since $F^2=I+F$, multiplication by the complementary factor gives
$$
 (bI-qF)\,U W(a,b)P=(b^2-q^2)I-q^2 F.
$$
Thus the rational coordinate $b/q$ changes by $x\mapsto x^2-1$, with denominator $q^2$ before cancellation. This is the quadratic $f_{-1}$ in [the convention of the attached manuscript](LOGS.md#changing-the-fibonacci-coordinate-and-the-attached-quadratic-family). Its positive fixed point is the golden ratio. Here we start at 2, whereas the critical orbit of 0 alternates between 0 and $-1$.

## Why five times eleven occurs

Put $C_n=nI-F$. The log matrix for the opposite-base arrows $3\to8,2\to9$ is precisely $C_3$, as [computed here](LOGS.md). On the consecutive line $a=n-1,b=n$, the identity for $n\ge3$ becomes
$$
 \boxed{C_{n^2-1}=C_n(nI+F)=C_n U W(n-1,n)P}.
$$
The first equality is valid for every real $n$. For $n=3$ we obtain
$$
 \underbrace{\begin{pmatrix}8&-1\\-1&7\end{pmatrix}}_{C_8}
 =
 \underbrace{\begin{pmatrix}3&-1\\-1&2\end{pmatrix}}_{C_3}
 U\underbrace{\begin{pmatrix}2&7\\3&5\end{pmatrix}}_{W(2,3)}P
 =
 C_3\begin{pmatrix}3&1\\1&4\end{pmatrix}.
$$
The two rows of $W$ sum to $3^2$ and $2^3$. The output $8=3^2-1=2^3$ is itself the **next coordinate**. The determinants give $55=5\cdot11$. Moreover $C_2(2I+F)=C_3$ and $\det C_2=1$. This gives an integer matrix explanation of the [previous golden norm split](../moore55_level11_signed_fibonacci_diagonals_20261201/README.md). The basis changes do not preserve positivity or the order of the original pairs.

There is a direct link to [the odd-function array](AXES.md). Put $d(n)=n(n-1)+1$, $u=d(n)-1$ and $t(n)=2n-1$. Then
$$
 \det C_n=d(n)-2=u-1,\qquad
 G_N(u)\equiv F_{N+2}\pmod{\det C_n}
$$
for integers $n\ge2$, by the recurrence. Here $F_j$ denotes an ordinary Fibonacci number. **The modulus is maximal for the scalar sequence.** Already $G_2(u)-F_4=u-1$. Hence the determinant is the exact greatest common divisor of the deviations over the entire moving diagonal. Equivalently the centered Moore operator satisfies $X^2-X-I=(\det C_n)I$ on the sum-zero space whenever the graph exists. At $n=8$ the summand rows and opposite-base arrows supply the factors of the exact modulus 55.

## A divisibility chain from adjacent sums

Use the orbit recovered from the [December 9 polynomial comparison](../collatz_stopping_zsigmondy_cycle_sieve_20261209/README.md#4-the-polynomial-comparison-why-a-fresh-cofactor-is-available-there). Write
$$
 n_0=2,\quad n_{j+1}=n_j^2-1,\quad
 D_j=n_{j+1}-n_j,\quad E_j=n_{j+1}+n_j.
$$
Now $D_j=\det C_{n_j}$ and $E_j=\det(n_jI+F)$. Consecutive differences of squares give the same multiplication law without matrices,
$$
 D_{j+1}=D_j E_j,\qquad D_j=\prod_{i<j}E_i.
$$

| $n_j$ | Spectral gap $t$ | Formal degree $d$ | Difference $D_j$ | Sum $E_j$ | Rank of the four translated logs at $t$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 3 | 1 | 5 | 2 |
| 3 | 5 | 7 | 5 | 11 | 3 |
| 8 | 15 | 57 | 55 | 71 | 3 |
| 63 | 125 | 3907 | 3905 | 4031 | 4 |

The orbit increases strictly. By [the all-translate theorem](QUARTET.md) its **first three terms and only those** pass both the rank-drop test and the integer Moore multiplicity test. The step from 3 to 8 is the only transition here with $n_{j+1}$ a proper power, by [Mihăilescu](https://doi.org/10.1515/crll.2004.048) applied to $n_j^2-n_{j+1}=1$. This use of Catalan’s conjecture is separate from the elementary rank proof.

The sums $E_j$ are pairwise coprime. Both $D_j$ and $E_j$ are odd and any common divisor divides $2n_j$ while $\gcd(n_j,D_j)=1$. Each previous $E_i$ already divides $D_j$. In fact
$$
 \gcd(E_i,n_j)=1\qquad\text{for all } i,j\ge0 .
$$
For a prime dividing $E_i$, $n_{i+1}$ is a fixed point modulo that prime since the prime divides $D_{i+1}$. A fixed point cannot be 0 or $-1$, and any earlier zero would force the alternating $0,-1$ orbit. This proves the assertion in both time directions.

## A complete logarithm relation theorem on the orbit

For $j\ge0$ take all the real logs of $n_j,E_j,D_j$. The ideal of polynomial relations over $\overline{\mathbb Q}$ is generated by
$$
 \log n_2-3\log n_0,\qquad
 \log D_0,\qquad
 \log D_{j+1}-\log D_j-\log E_j\quad(j\ge0),
$$
where each log denotes the corresponding formal variable. Each polynomial involves only finitely many variables.

Indeed the $E_i$ each have a prime found in none of the other $E$'s or any $n_j$. Among the $n_j$, discard $n_2=8$. Every remaining term has a prime new at that step. For completeness the two-step identity is
$$
 n_{j+2}=n_j^2(n_j^2-2).
$$
Any previously seen odd prime up through $n_{j+1}$ puts $n_j$ at 0 or $-1$ if it occurred by $j$, or at $\pm1$ if it first appears at $j+1$. It cannot divide $n_j^2-2$. For $n_j\ge3$ this factor has an odd prime, since it is odd for odd $n_j$ and exactly twice an odd number greater than one for even $n_j\ge4$. The initial 2 and 3 are independent. In any finite multiplicative relation a latest retained $n_j$ with nonzero exponent is therefore impossible. The displayed linear eliminations now leave rationally independent logs of algebraic numbers. [Schanuel's logarithm consequence](QUARTET.md#exact-use-of-schanuel) makes them algebraically independent. This proves ideal generation and excludes all additional nonlinear relations over that field.

For instance the first two new sums give 5 and 11. The first four orbit entries give 2, 3, a repeat $2^3$, and $63=3^2\cdot7$. Hence the logs of the four input primes are recovered from the orbit together with its first sum. This recovery is integral since $\log7=\log63-2\log3$.

## Why 18 sits between 6 and 36

Take the [Moore midpoint](AXES.md#where-18-and-36-enter) $m_n=(t(n)+d(n))/2=T_n$. It is also the triangular number at the meeting of the polygonal and simplex families. The quadratic orbit gives an exact law for **every** $n\ge2$,
$$
 \boxed{m_{n^2-1}=\frac{(n^2-1)n^2}{2}=n(n-1)m_n=u\,m_n}.
$$
The multiplier is exactly the weight of the moving Fibonacci diagonal. The same identity gives a product path from $m_n$ to $m_{n^2-1}$ through $nm_n$ or $(n-1)m_n$. Two conditions coincide at a unique integer $n\ge2$,
$$
 m_n-u=\frac{n(3-n)}2,\qquad t(n^2-1)-n\,t(n)=n-3.
$$
Thus only at **3** does the midpoint square, and only there does the first multiplication by $n$ already put the dilated gap at the final gap. This explains why the old [linear and quadratic midpoint computations](../moore_3_5_15_interpolation_hinge_spc_20261208.md) meet the [two-seed product paths](SEEDS.md).

| Starting index $n$ | Old midpoint | Multiply by $n$ first | Multiply by $n-1$ first | Next midpoint |
|---:|---:|---:|---:|---:|
| 2 | 3 | 6 | 3 | 6 |
| 3 | 6 | 18 | 12 | 36 |
| 8 | 36 | 288 | 252 | 2016 |

Start with the input 2 and its midpoint 3. Retaining the intermediate value on the $n$-first path through the three admissible indices gives precisely $2,3,6,18,36$ after removing repeats. At $n=2$ the factor 1 does nothing. At $n=3$ **both** paths are legal strict products even though the direct squaring $6\cdot6$ would repeat a parent.

This also recovers the distinction between the [two reciprocal budgets](../simplex_spc_cover_ledgers_20261208/README.md). Each of the three children $12,18,36$ is 6 times one of the original $2,3,6$. Replacing 6 by the three children preserves the reciprocal sum. Keeping 6 and omitting 12 gives $13/12$ instead. More generally the three children $(n-1)m_n,nm_n,n(n-1)m_n$ contribute $2/(n-1)$ times the reciprocal of $m_n$, exactly one copy only at $n=3$.
