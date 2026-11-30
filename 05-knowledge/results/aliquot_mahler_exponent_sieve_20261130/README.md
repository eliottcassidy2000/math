# The aliquot exponent sieve for Mahler, and an exact two-window runner law

November 30, 2026. Follows the [near-perfect dyadic chart](../near_perfect_dyadic_scaling_20261130/README.md) and [four-cycle Mahler margin](../mahler_lonely_runner_65_cut_clock_20261130/README.md). The results concern a specified family of integer parts and finite runner ladders, not a solution of either conjecture.

## 1. An exact Mahler sieve on the prime-core aliquot family

Let \(n_e=2^{e-1}(2^e-3)\), \(e\ge3\), the excess-two sources when \(2^e-3\) is prime. For a potential [Mahler Z-number](https://doi.org/10.4171/DMS/8/39) with integer part \(A\) and fractional part \(x\) in \([0,1/2)\), the integral evolution is \(T(A)=(3A+b)/2\) with \(b=A\bmod2\); its fractional part evolves by \(x'=(3x-b)/2\). In fact 3 times the fractional part minus twice the next one must be 0 or 1, which fixes \(b\) by parity. The first \(e-1\) carries from \(n_e\) are zero, then the integer part is
\[
 U_e=3^{e-1}(2^e-3).
\]
Any safe fractional part at that point can be preceded by the entire zero run, scaling backwards by \((2/3)^{e-1}\).

Even \(e\) fails immediately on \(11\) after that run: \(U_e\equiv3\pmod4\), and two ones force initial fraction at least \(1/3+2/9>1/2\). For odd \(e\ge L\ge3\), the length-\(L\) carries depend only on \(U_e\equiv-3^e\pmod{2^L}\). The residues as odd \(e\) ranges modulo \(2^{L-2}\) run bijectively through the class \(5\bmod8\), because 9 generates the subgroup \(1\bmod8\) modulo \(2^L\) (squaring gives \(v_2(9^{2^j}-1)=j+3\)). A length-\(L\) parity word specifies exactly one initial integer residue mod \(2^L\) by the carry recursion. Thus these exponents visit exactly the words beginning \(100\). On the prime branch with \(e>3\), 5 forbids \(e=3\bmod4\); the remaining odd exponents give exactly the words beginning \(1001\) for \(L\ge4\).

A carry word is realizable in the half interval for \(L+1\) phases iff all of its backward tails, ending at \(x_L=0\), stay below \(1/2\). This follows since the backward step is \(x_i=(b_i+2x_{i+1})/3\), increasing in the terminal value. The exact recursion prepends \(b_i\) by \((N,D)\mapsto(b_iD+2N,3D)\) and rejects \(2N\ge D\). At depth 24 it gives **7,736** words beginning \(100\), and **2,579** beginning \(1001\) out of \(2^{20}=1,048,576\) post-gate exponent classes. The omitted small exponents are handled directly: every \(3\le e\le24\) fails within depth 21, without assuming primality.

### An analytic exponent bound, independent of finite counts

Scaling the fractional part by 2 gives the greedy base-\(\beta\) map, \(\beta=3/2\), on \([0,1)\). Let \(a_L\) be the number of admissible words. Let \(d_i\) be the greedy digits starting at 1, so \(\sum_{i\ge1}d_i\beta^{-i}=1\) by the bounded remainder. Every admissible word is lexicographically no greater than this length-\(L\) prefix: until the first difference the iterates use identical digits and preserve their order. The first smaller digit must be a zero at a place where \(d_i=1\), after which the suffix is itself admissible. Hence
\[
 a_L\le 1+\sum_{i=1}^L d_i a_{L-i}.
\]
Dividing by \(\beta^L\) and inducting gives \(a_L/\beta^L\le \sum_{j=0}^L\beta^{-j}\le3\), since the coefficient weights sum to at most one and each previous index is at most \(L-1\). Taking \(L=\lfloor\log_2 X\rfloor+2\), at most two exponents through \(X\) hit any one class, and the \(O(L)\) exceptions \(e<L\) are harmless. Thus the count of possible markers \(e\le X\) whose integer part can support a Z-number is \(O(X^{\log_2(3/2)})\). This improves the bound \(O(X^{\log_2(58750)/26})\) obtainable solely from the exact word census at length 26. It supplies a necessary condition, not a prime-counting estimate.

### Why one residue always survives a finite sieve

The local periodic word \((100)^\infty\) has phases \((9,4,6)/19\) and integral 2-adic reading \(-9/19\) (three steps give \((27A+9)/8\)). Its exponent equations are \(19\cdot3^e\equiv9\bmod2^L\) on the odd branch and force \(e=1\bmod4\) for \(L\ge4\). Every finite depth therefore has an exponent class that survives even the mod-five prime gate. Writing \(e=2u+1\), these nested classes give \(9^u=3/19\) in the 2-adic units. The solution \(u\in\mathbb Z_2\) is not rational: if \(u=p/q\), raising to \(q>0\) would give the rational equality \(9^p=(3/19)^q\), contradicted by valuation at 19. Thus even the full numeric exponent cannot stabilize on this particular channel. Primality of representatives and the existence of another surviving channel are separate questions.

## 2. Exact near-optimal runner windows

For coprime \(A>B\ge1\) with \(D=A+B\) odd, let \(v_j=B^{K-j}A^j\), \(0\le j\le K\), \(K\ge1\), and \(\delta=1/(2D)\). The optimum of \(\min_j\|v_jt\|\) is \(1/2-\delta\). For all \(0\le\epsilon<(B/A)\delta\), the times with gap at least the optimum minus \(\epsilon\) are exactly two closed intervals modulo one. Their centers \(t_*=a/D\) are determined by \(B^K a=(D\pm1)/2\bmod D\). Writing \(\theta_j^*=\{v_jt_*\}\), their endpoints are
\[
 t_*-\frac{\epsilon}{\max_{j:\theta_j^*<1/2}v_j},\qquad
 t_*+\frac{\epsilon}{\max_{j:\theta_j^*>1/2}v_j}.
\]
These denominators are \(A^K\) and \(BA^{K-1}\), in opposite orders at the two centers. At \(A/B=3/2\) this applies for \(\epsilon<1/15\); the two window widths decay at scale \(3^{-K}\). Every such time alternates sides of \(1/2\), sharply distinguishing this high-gap runner regime from Mahler's one-sided guard.

To prove it put \(x_j=\{v_jt\}-1/2\). The quantity \(Ax_j-Bx_{j+1}\) is a half-integer, giving the upper bound by the triangle inequality. The centers attain it since \(A/B=-1\bmod D\). At the proposed tolerance \(|x_j|\le\delta+\epsilon<1/(2A)\); adjacent phases must have opposite nonzero signs, or the half-integer would have magnitude less than \(1/2\). Also \(D(\delta+\epsilon)<1\), so the half-integer is exactly \(\pm1/2\). Subtracting the alternating exact phases of the same sign gives deviations satisfying \(A z_j=B z_{j+1}\), hence all are \(v_j\) times one common displacement. Removing it gives an exact optimizing time (all \(D v_j t\) must then be integral, hence \(Dt\) is by coprimality of the end speeds). The tolerance inequalities now give precisely the indicated endpoints; in the reverse direction the largest displacement times \(A^K\) is at most \((A/B)\epsilon<\delta\), so all signs remain valid.

Run node verify.js for the carry counts, the first 50 bits of the periodic exponent channel, and exact rational checks of both runner endpoints.
