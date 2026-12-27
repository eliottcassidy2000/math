# The two arrows, the index five and the quadratic fixed points

**PROVED here.** Integer matrices measure both linear changes of the real logarithms and monomial changes of the positive labels. Algebraic independence below uses only [the cited logarithm corollary of Schanuel](QUARTET.md#exact-use-of-schanuel). All logs are real.

## The missing direction in the graph

Write $X=\log 2,\ Y=\log3$ and $L=(X,Y)^\mathsf{T}$. There are two natural ways of applying the Fibonacci matrix $F$ in [the seed calculation](SEEDS.md).
$$
 F=\begin{pmatrix}0&1\\1&1\end{pmatrix},\qquad
 B=F^2=\begin{pmatrix}1&1\\1&2\end{pmatrix}.
$$
Applying $F$ to ordinary labels sends $(2,3)$ to $(3,5)$ and then $(5,8)$. Applying it to their **logs** gives the labels $(3,6)$ and then $(6,18)$. Thus $BL=(\log6,\log18)^\mathsf{T}$. The fifth label satisfies $\log36=2\log6$. In the second recurrence the next pair after $(6,18)$ would be $(18,108)$.

An arc $x\to z$ has directed log length $\log(z/x)$. On a product arc that reads the other factor. On a sum arc it reads a different quantity, $\log(1+y/x)$. Choose the two arcs from the **opposite power bases** in $3+5=2^3$ and $2+7=3^2$, namely $3\to8$ and $2\to9$. Then
$$
 \binom{\log(8/3)}{\log(9/2)}
 =CL,\qquad C=\begin{pmatrix}3&-1\\-1&2\end{pmatrix}
 =3I-F=I+B^{-1}.
$$
Since $B$ has determinant one and trace three, Cayley–Hamilton gives the exact return
$$
 \boxed{C^2=5 B^{-1}},\qquad (CF)^2=5I.
$$
The negative entries are the contributions of the parents divided out. In the underlying integer graphs both arcs increase. This is a reversal of a Fibonacci step **in the exponent coordinates**, different from the reversal of the two pair comparisons in [QUARTET](QUARTET.md#which-arrows-reverse).

**Rigidity.** Replace the two powers by $p^m,q^n$ and keep the same choice of opposite-base arcs from $q,p$, for integers $m,n\ge2$. Then $C_{m,n}=\left(\begin{smallmatrix}m&-1\\-1&n\end{smallmatrix}\right)$. If its square is a scalar multiple of $B^{-1}$, equating the off-diagonal entries and the lower diagonal gives $m+n=n^2+1$. Comparing the two diagonals gives $m^2+1=2(n^2+1)$. Alternatively $C_{m,n}$ commutes with its square, hence with $B$, forcing $m=n+1$. Substitution gives $n(n-2)=0$, so $(m,n)=(3,2)$ and the scalar is 5. This singles out the exponents even without the consecutive-powers requirement.

On the consecutive-exponent line $(m,n)=(k+1,k)$,
$$
 C_{k+1,k}^2=(2k+1)B^{-1}+k(k-2)I,\qquad
 \det C_{k+1,k}=k(k+1)-1=d-2.
$$
Here $t=2k+1$, $d=k(k+1)+1$ are exactly the [Moore parameters](AXES.md#where-18-and-36-enter). The three integral spectral gaps give determinants $1,5,55$. Only the middle one has zero residual term. The determinant 5 belongs to the crossed log lengths. The [determinant of absolute value 11 of the raw prime pairs](../hyperelliptic_kernel_catalan_20261129/ADDITIVE.md) supplies the complementary factor of 55, via a [fixed change of integer bases](ORBIT.md).

## What the integral and algebraic tests see

The rows of $C$ span the index-five subgroup of $\mathbb Z^2$ cut out by $i+3j=0\bmod5$. Indeed both rows satisfy the congruence and their determinant is 5. On the quotient $F$ acts by multiplication by 3 and $B$ by $-1$. In order $2,3,6,18,36$ the residues are
$$
 1,\ 3,\ 4,\ 2,\ 3.
$$
The only collision is explained by $36/3=(8/3)(9/2)$. The two lengths have full rational rank even though they miss four classes integrally. Iterating gives Smith factors $(5^a,5^a)$ at $2a$ and $(5^a,5^{a+1})$ at $2a+1$ by the square identity.

Now restore **both parents**. For an event $(a,b)\to z$ measure the signed difference
$$
 \delta=\log a+\log b-\log z.
$$
It vanishes at product events. At a sum event its sign says which operation is larger, and its value supplies the factor that an arc alone omits. For our two events let $U=\log(15/8)$ and $V=\log(14/9)$. Then
$$
 \begin{aligned}
 X&=2\log6-\log18,&Y&=\log18-\log6,\\
 \log5&=U+3X-Y,& \log7&=V+2Y-X .
 \end{aligned}
$$
Consequently $(\log6,\log18,U,V)$ is an **integral basis** of the group of logarithms of positive rationals supported on $2,3,5,7$. The two event differences recover exactly the two independent prime coordinates missing from the original five labels. By Schanuel these four numbers are algebraically independent over $\overline{\mathbb Q}$. Any polynomial identity over that field for a finite set of such log readings reduces to its linear relations by substitution in these four variables. This extends [the repo's prime-vertex example](../../../research/schanuel-release-audit-and-prime-log-tournament-kernel.md) to these composite labels.

For comparison, keeping the four one-parent lengths $8/3,8/5,9/2,9/7$ in logarithms gives a lattice of index **five**, by expanding the valuation determinant in the 5 and 7 columns. It has the same algebraic independence, so a transcendence-degree calculation alone cannot see which choice gives an integral basis.

## What a reversal under iteration measures

Iterating $C$ on $L$ amounts to repeatedly replacing a positive rational pair $(p,q)$ by $(p^3/q,q^2/p)$. This is a dynamical test on ratios. The first step already leaves the positive integer graph. Both logs remain positive through step five, then exactly one changes sign at step six. Indeed
$$
 C^5=25\begin{pmatrix}18&-11\\-11&7\end{pmatrix},
 \qquad C^6=125\begin{pmatrix}13&-8\\-8&5\end{pmatrix}.
$$
At step five $2^{18}>3^{11}$ and $3^7>2^{11}$. Since $C^{-1}$ has strictly positive entries, the same sign pair holds at all earlier steps. At step six $2^{13}>3^8$ but $3^5<2^8$. The quadrant $(+,-)$ is invariant under $C$. This gives a second, precisely timed orientation change, with the actual comparison $243/256<1$.

## Changing the Fibonacci coordinate and the attached quadratic family

For positive real $u$ the ratio of consecutive [moving diagonals](AXES.md#move-along-the-diagonal) satisfies $r_{N+1}=1+u/r_N$, where $r_N=G_{N+1}(u)/G_N(u)$. Its limit is
$$
 \lambda_u=\frac{1+\sqrt{1+4u}}2.
$$
The second root $1-\lambda_u$ has smaller absolute value, and the coefficient of the positive root in $G_N$ is $(1+\lambda_u)/(2\lambda_u-1)>0$. Thus $\lambda_u$ is simultaneously the positive growth factor and a fixed point of $f_{-u}(z)=z^2-u$. The same equation holds for the centered Moore matrix $X$ when $u=d-1$.

This gives a specific use of the attached Manvir Jaswal manuscript, *The Mandelbrot set is locally connected*, December 21, 2026, pp. 1–3 and Section 8. The common fixed point has multipliers
$$
 -\frac{\lambda_u-1}{\lambda_u}\quad\text{for the ratio map},\qquad
 2\lambda_u\quad\text{for the quadratic map}.
$$
Thus it attracts in the first system and repels in the second. Keeping only the point would obscure the change of dynamics.

For $u\ge0$ the critical orbit of $f_{-u}$ is bounded exactly for $u\le2$. Indeed $u\le\lambda_u$ is equivalent to $u\le2$, and then $[-\lambda_u,\lambda_u]$ is invariant. For $u>2$ the second image of 0 is $u^2-u>u>\lambda_u$, after which the orbit strictly increases and cannot converge to a fixed point. At $u=2$ the orbit is $0,-2,2,2,\ldots$. Thus among the five labels only $c=-2$ is in the Mandelbrot set, and it is strictly preperiodic. Jaswal's Theorem 1.2 gives its positive relative-disk conclusion for infinitely renormalizable parameters, a hypothesis absent here. His manuscript treats the preperiodic distinction on p. 3. We use his parameter convention and this scope distinction. No claim about global local connectivity, area or the companion proofs is needed for the arithmetic.

There is an exact change of logarithmic rank. Put $W=\{2,3,6,18,36\}$. Then
$$
 \begin{array}{c|ccccc}
 u&2&3&6&18&36\\ \hline
 1+4u&9&13&25&73&145\\
 \lambda_u&2&(1+\sqrt{13})/2&3&(1+\sqrt{73})/2&(1+\sqrt{145})/2
 \end{array}
$$
The five raw log labels have rank **two**. The five growth-factor logs have rank **five**. In fact adding $\log\lambda_1=\log\varphi,\log5,\log7$ to the latter gives **eight** algebraically independent numbers over $\overline{\mathbb Q}$.

To prove this stronger claim, $5,13,73,145$ represent independent rational square classes. First check the prime 29 in $145=5\cdot29$, then the other three primes separately. Consequently the multiquadratic field admits each individual sign change. One elementary justification is to adjoin the square roots successively. A square root already present with rational square would be an eigenvector for every prior sign change, hence a rational multiple of a single square-root monomial, contrary to square-class independence. Each new quadratic extension therefore doubles the degree and admits the extended sign changes.

In an integer-exponent product relation on the eight numbers **before taking logs**, flip just one irrational radical and divide by the original relation. Its conjugate $1-\lambda_u$ has smaller absolute value, forcing that exponent to vanish. The four remaining bases $2,3,5,7$ are distinct primes. This proves rational independence of the logs, and the cited logarithm theorem gives the algebraic claim. In particular one can see the original rank-two projection exactly by multiplying the absolute values of the two roots.
$$
 \log u=\log\lambda_u+\log(\lambda_u-1).
$$
This projection pairs the two absolute fixed-point magnitudes. Retaining the expanding root separately exposes the extra coordinates.
