# How the two prime sums change the Fibonacci coordinate

December 27, 2026 · [Operation graphs](SEEDS.md) · [Four translated primes](QUARTET.md) · [Odd functions and figurate numbers](AXES.md) · [Logarithms](LOGS.md) · [Quadratic orbit](ORBIT.md) · [Leading digits](DIGITS.md) · [Exact tests](verify.out)

For the two prime pairs, increasing the sum by one decreases the product by one.
$$
 3+5=8=2^3<3^2=9=2+7,\qquad
 3\cdot5=15>14=2\cdot7.
$$
Three operations on this example give different results. **Regenerate** the four labels from two seeds to explain the reversal. **Translate** the four labels together to find the Moore spectral gaps. **Change the Fibonacci coordinate** to recover the five simplex ranks. The equations below say which information survives each operation.

## Start with the two parents

Generate $a,b,a+b,2a+b$ from $2\le a<b$. Keep the two pairs $(b,a+b)$ and $(a,2a+b)$ as the objects to compare. Their orders by sum and product disagree exactly when $\sqrt2<b/a<2$. The Fibonacci step $(a,b)\mapsto(b,a+b)$ preserves this interval. Requiring both gaps to be one singles out **$(2,3)$**, even without requiring any primality. [Proof and a Pell comparison](SEEDS.md).

On the original integer vertices each proper-divisor arrow $x\to xy$ is a forward sum arrow since $xy=x+x(y-1)$. If both operations require distinct parents, the exceptions to inclusion are $x\to2x$ for $x\ge3$. Reversal occurs on the **pair comparison**, where the primes above give the smallest possible nonzero gaps. [Conventions and the general reversal test](QUARTET.md#which-arrows-reverse).

## Translate the four labels

For **every** integer $t\ge2$,
$$
 \dim_{\mathbb Q}\operatorname{span}\{\log t,\log(t+1),\log(t+3),\log(t+5)\}<4
 \quad\Longleftrightarrow\quad t\mid15.
$$
These are precisely the integral spectral gaps greater than one that pass the diameter-two Moore multiplicity test. Here $t$ is the smallest translated entry, so the original quartet is at $t=2$.

| $t$ | Four labels | Log rank | Rank using only ratios | Moore degree $(t^2+3)/4$ |
|---:|---|---:|---:|---:|
| 3 | 3, 4, 6, 8 | 2 | 2 | 3 |
| 5 | 5, 6, 8, 10 | 3 | 3 | 7 |
| 15 | 15, 16, 18, 20 | 3 | 3 | 57 |

The offsets have product $1\cdot3\cdot5=15$. Prime supports reduce the issue to powers of 3 and 5. In the mixed case a power of 2 and a power of 3 must differ by one. This forces $16/2+1=18/2$, returning to the original $8+1=9$. [All cases and the exact ideals](QUARTET.md). Retaining one absolute scale distinguishes 5 and 15 from ordinary translates. The cited logarithm theorem turns the two rank columns into transcendence degrees.

## Read the same coefficients in three directions

With $a(D,k)=\binom Dk$ counting the odd sign choices having $k$ positive representatives, the simplex numbers take one column and polygonal numbers combine two columns. The degree-two expansion of the Moore bound has coefficients $a(D,k)+2a(D,k+1)$, an invertible transformation of each row. Following a weighted diagonal of its **shells** gives
$$
 G_0=1,\quad G_1=2,\quad G_{N+2}=G_{N+1}+uG_N,\qquad
 G_4(1)=G_3(2)=G_2(6)=8.
$$
Here $G_4(1)=3+5$. At weight $u=6$ the roots of the recurrence are $3,-2$, the degree is $u+1=7$, and the other sum is $2+7=9$. [Coefficient proof and the exact meeting at degree seven](AXES.md).

For a positive integral growth root $n\ge2$, the weight is $u=n(n-1)$, the gap $t=2n-1$ and the midpoint of gap and degree is $T_n=n(n+1)/2$. The key change of coordinate is
$$
 n\longmapsto n^2-1,\qquad T_{n^2-1}=uT_n.
$$
Starting at 2 gives $2,3,8,63,\ldots$. The initial three indices give exactly the gaps in the table. Start with 2 and its midpoint 3. Record the multiplication by $n$ before multiplication by $n-1$ on each of the first two transitions, suppressing the identity step. The successive labels are
$$
 2,\quad T_2=3,\quad T_3=6,\quad 3T_3=18,\quad T_8=36.
$$
Only at $n=3$ is $T_n=u$, so the midpoint squares. Taking the other factor first visits 12 instead of 18. [The general law, strict products and reciprocal budgets](ORBIT.md#why-18-sits-between-6-and-36).

## What joins these calculations

Let $F$ send $(a,b)$ to $(b,a+b)$. Acting twice on $(\log2,\log3)$ gives $(\log6,\log18)$. The crossed lengths of the sum arrows $3\to8$ and $2\to9$ are obtained by $3I-F$. The original pair matrix with rows $(2,7),(3,5)$ becomes $3I+F$ under [two fixed integral basis changes](ORBIT.md#an-exact-change-of-integer-bases). Consequently
$$
 (3I-F)(3I+F)=8I-F,\qquad 5\cdot11=55
$$
on taking determinants. The resulting 55 is the **largest modulus** for which $G_N(56)$ agrees with $F_{N+2}$ for every $N$. The same factorization at $n$ advances the coordinate to $n^2-1$ for all $n$. It gives [the complete logarithm relations on the forward orbit](ORBIT.md#a-complete-logarithm-relation-theorem-on-the-orbit).

There is also a way to observe the change in rank. The five raw powers $u^N$ for $u=2,3,6,18,36$ have two independent decimal phases. For the same five weights the $G_N(u)$ have **jointly Benford** leading digits in base ten. The extra weight $56=S_{18}(2)+S_{36}(2)$ restores the relation $G_N(56)/G_N(2)^3\to3/5$. [Proof, including the complete criterion for simultaneous integer bases](DIGITS.md).

## Inheritance and scope

* **PROVED in these notes** means mathematical arguments subject to review. No local Lean proof or literature-priority claim is made. The arithmetic tests give no construction or exclusion of a Moore graph of degree 57. No mixed-simplex coverage conjecture follows from a reciprocal sum.
* **CITED.** The [December 12 intake](../../../research/schanuel-release-audit-and-prime-log-tournament-kernel.md) is supplemented with [Andrew Sutherland’s December 19 verification report](https://math.mit.edu/~drew/schanuel/). Only the [logarithm consequence of Schanuel](QUARTET.md#exact-use-of-schanuel) enters algebraic independence and joint digit claims. The rank, matrix and coefficient arguments are elementary. [Mihăilescu’s theorem](https://doi.org/10.1515/crll.2004.048) is used for the global perfect-power assertion on the orbit.
* **Attachment.** Manvir Jaswal, *The Mandelbrot set is locally connected*, December 21, 2026, pp. 1–3 and Section 8. Its quadratic family gives a [fixed-point comparison](LOGS.md#changing-the-fibonacci-coordinate-and-the-attached-quadratic-family). The positive root attracts for the ratio map and repels for the quadratic. No global claim in that manuscript is a dependency. The file `jaswal-mandelbrot-locally-connected.pdf` has SHA-256 `96e28e9171933ce47965346e875ab0ab43d496b01b063132baa0a7338bdc078e`.
* **Earlier mechanisms.** [LEM-004(a), odd functions](../../../01-canon/theorems/LEM-004-tournaments-are-odd-functions.md), [THM-362, graph shadows](../../../01-canon/theorems/THM-362-natural-operation-graph-shadows.md) and [THM-2422, operation fibres](../../../01-canon/theorems/THM-2422-operation-fibres-summand-closure-and-twin-center-ancestry.md) fix the types. [HYP-3003](../../hypotheses/HYP-3003-summand-multiplicand-farey-basis-merge.md) supplies the two readings of one pair. The [older Catalan calculation](../hyperelliptic_kernel_catalan_20261129/ADDITIVE.md) gives the prime switch. The [Fibonacci diagonal](../../../07-reflections/farey-fibonacci-additive-basis-carrier-s169.md), [Moore interpolation](../moore_3_5_15_interpolation_hinge_spc_20261208.md), [Collatz session’s polynomial comparison](../collatz_stopping_zsigmondy_cycle_sieve_20261209/README.md) and [two-clock digit argument](../schanuel_two_clocks_and_log_moments_20261208/TWO-CLOCKS.md) supply the less immediate steps.
* **Limits of the comparison.** [MISTAKE-222](../../../01-canon/MISTAKES.md) warns against inferring geometric equivalence from a shared binomial array. [THM-2000, support and multiplicity](../../../01-canon/theorems/THM-2000-support-harmonic-abel-dini-figurate-surface.md) separates the set of distinct outputs from indexed choices. The [lost-coordinate test](../../../00-navigation/META-PATTERNS.md#find-the-hidden-second-coordinate-in-a-nearly-true-theorem) matters here for the strict arc $3\to6$, for the difference between shell 8 and ball 19, and for the translated log ranks with the scale removed.

## Reproduction

**FINITE-EXACT.** From this directory, using standard Python 3 with assertions enabled,

```sh
python3 verify.py | diff -u verify.out -
```

The [script](verify.py) and [output](verify.out) specify all ranges. These are independent finite checks of integer identities, prime-exponent ranks and square classes. No numerical test of transcendence or of the limiting digit law is used.
