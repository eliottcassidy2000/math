# What changes in the leading digits

**PROVED using the cited logarithm theorem.** This applies the [December 8 joint digit method](../schanuel_two_clocks_and_log_moments_20261208/TWO-CLOCKS.md) to a single common index $N$. The change of Fibonacci coordinate has an observable consequence for the exact five numbers in the question. For $u$ in
$$
 W=\{2,3,6,18,36\}
$$
compare the raw powers $u^N$ with the integers $G_N(u)$ defined by $G_0=1$, $G_1=2$, $G_{N+2}=G_{N+1}+uG_N$.

In base ten the five raw log mantissas fill a **two-dimensional** subtorus. The five Fibonacci log mantissas fill the **whole five-dimensional** torus uniformly. For example the limiting fraction of indices at which all five Fibonacci values start in decimal digit 1 is $(\log_{10}2)^5$. One can even include the ordinary Fibonacci sequence $G_N(1)=F_{N+2}$ as a sixth independent coordinate. Independence here refers to limiting frequencies under the common index.

## Exact criterion for simultaneous bases

Let $\mathcal B$ be a nonempty finite set of integer bases $b\ge2$, and take either $S=W$ or $S=W\cup\{1\}$. As $N$ runs through the nonnegative integers, the array
$$
 \big(\log_b G_N(u)\bmod 1\big)_{b\in\mathcal B,\,u\in S}
$$
is uniformly distributed on the full torus **if and only if** both conditions hold.

1. Every base has a prime factor greater than 3.
2. No two bases have equal positive integer powers, meaning $b^r\ne c^s$ for all distinct bases and all positive integers $r,s$.

This includes **every finite set** of the [adjacent sums](ORBIT.md#a-divisibility-chain-from-adjacent-sums) $5,11,71,4031,\ldots$. They are pairwise coprime and coprime to 2 and 3. One can use the same sample of $N$ for all of them.

**Proof.** Put $L_u=\log\lambda_u$ for the positive solution of $\lambda_u^2-\lambda_u=u$, and $B_b=\log b$. Solving the recurrence gives
$$
 \log_b G_N(u)=N L_u/B_b+
 \log_b\left(\frac{1+\lambda_u}{2\lambda_u-1}\right)+o(1).
$$
For any integer character $h=(h_{bu})$, the corresponding Fourier average tends to zero unless
$$
 \sum_b \frac{A_b}{B_b}=k\in\mathbb Z,\qquad
 A_b=\sum_u h_{bu}L_u .
$$
Indeed the main term averages a geometric progression and the error tends to zero. In the integer case the average tends to a complex number of modulus one. Vanishing for every nonzero character is equivalent to uniform distribution by approximation of continuous periodic functions by trigonometric polynomials.

If $b=2^r3^s$, then $r L_2+s L_6=B_b$ since $\lambda_2=2,\lambda_6=3$. This is a nonzero character that survives. Proportional base logs likewise give an integer character of slope zero using any single $u$. These prove necessity.

For sufficiency use the logarithms of all primes in the bases together with $\log2,\log3$ (remove duplicates) and the irrational-root logs in $S$. These are algebraically independent by the [individual sign changes and the cited logarithm theorem](LOGS.md#changing-the-fibonacci-coordinate-and-the-attached-quadratic-family). The sign-change proof works with any finite list of distinct rational primes. We may treat them as polynomial variables. Each $B_b$ is a linear form in the prime variables and the forms are pairwise nonproportional by condition 2. Clearing denominators and reducing modulo $B_b$ gives
$$
 A_b\prod_{c\ne b} B_c=0\pmod{B_b}.
$$
The quotient by a nonzero linear form is a polynomial ring, hence a domain. Therefore $A_b$ is a scalar multiple of $B_b$. By condition 1 the latter has a prime coordinate absent from $A_b$, forcing $A_b=0$. This holds for every base. Linear independence forces every $h_{bu}=0$.

For the raw powers in decimal the analogous vector is
$$
 (x,y,x+y,x+2y,2x+2y)\pmod1,\qquad
 (x,y)=N(\log_{10}2,\log_{10}3).
$$
Unique factorization at 2, 3 and 5 makes this last pair uniformly distributed modulo one, by the same character calculation. The first two entries preserve the pair. Hence the dimension is exactly two. For the moving diagonals, the interval for a leading decimal 1 is $[0,\log_{10}2)$, giving the stated product measure.

## The weight 56 restores a relation

The two simplex entries $S_{18}(2)+S_{36}(2)$ give 56. Adding **this** weight instead of 1 brings back the Catalan identity in every base,
$$
 \frac{G_N(56)}{G_N(2)^3}
 =\frac35+\frac25\left(-\frac78\right)^N.
$$
Indeed the roots at weight 56 are $8,-7$ and $G_N(2)=2^N$. Thus $\log_b G_N(56)-3\log_b G_N(2)$ tends to $\log_b(3/5)$. Under the two base conditions these are the only extra constraints modulo one, one for each base. The enlarged vector approaches the graph of those affine functions of the original uniformly distributed coordinates. This conclusion concerns asymptotic frequencies and supplies no finite-time discrepancy rate.
