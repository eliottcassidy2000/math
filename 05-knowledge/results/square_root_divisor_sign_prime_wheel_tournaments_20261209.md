# The square-root sign law, the prime wheel, and the hidden last-digit bit

The new clue “odd square roots” identifies the missing normalization from the [previous signed-divisor comparison](signed_divisor_frobenius_and_grounded_three_plus_one_20261209.md). All four supplied percentages are reproduced from one exact factor coordinate. The same sign, read on prime endings, has a one-bit decimal repair and an explicit tournament construction. This also uses the [guarded ternary parity chart](guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md), [998001 lift](decimal_998001_complement_lift_and_digit_cubes_20261209.md), [prime port decoder](squaresum_prime_ports_ferrers_65_20261209.md), and [reciprocity current](relational_circuit_reciprocity_6_12_24_20261209.md). [Exact replay](../../04-computation/square_root_divisor_sign_and_prime_wheel_replay_20261209.js).

## 1. The right conductor is the squarefree kernel of the split

Take the proper divisors \(d\) of \(k^2\), including 1 and excluding \(k^2\). Put \(m=k^2/d\). Strip powers of 2 from \(d,m\), and use the odd quadratic-reciprocity interchange sign: negative iff their odd parts are both \(3\bmod4\). This is the reciprocity **exchange factor**, not an evaluation of a Jacobi symbol on noncoprime operands. Weight the split by \(d\).

There is a unique parametrization
\[
 k=abc,\qquad d=ac^2,\qquad m=ab^2,\qquad a\text{ squarefree}.
\]
The shared squarefree kernel \(a\) is exactly the orientation mark, since both odd parts have the same mod-four class as the odd part of \(a\). The sign is negative iff \(a_{\rm odd}\equiv3\bmod4\). The entire properness cut is the deletion of \((a,b)=(1,1)\), with no corresponding negative mass removed. This is the handoff where a sign change becomes possible: deleting the trivial cofactor removes only positive weight.

Let \(\zeta_o(s)=(1-2^{-s})\zeta(s)\), and put
\[
 K=\zeta_o(3)\frac{\zeta_o(2)}{\zeta_o(4)},\qquad
 N=\zeta_o(3)\frac{\zeta_o(2)-L(2,\chi_4)}{2\zeta_o(4)}.
\]
Here \(N\) is a constant, not the integer being factored. For \(k\le X\) odd, sum the weight \(a c^2\) first over odd \(c\); the signed and unsigned squarefree factors use \(\sum_{a\ {\rm odd}}\mu^2(a)\chi_4(a)/a^2=L(2,\chi_4)/\zeta_o(4)\) and its untwisted counterpart. The total and negative masses are \(X^3(K-1)/6\) and \(X^3N/6\), up to \(O(X^2\log X)\). For the error use \(\sum_{c\le Y,c\ {\rm odd}}c^2=Y^3/6+O(Y^2)\) and \(\sum_{ab\le X}a^{-1}b^{-2}=O(\log X)\); extending the main series beyond \(ab\le X\) costs only \(O(X^2)\).

For unrestricted \(k\), the even local factors at \(a,b\) multiply both Euler terms by \((1+2^{-2})/(1-2^{-3})=10/7\), and the outer cube moment becomes \(X^3/3\). Subtracting the odd-root result gives the even-root formula. Consequently the exact limiting negative shares are

| Roots | Formula | Negative share |
|---|---|---:|
| Odd | \(N/(K-1)\) | 59.059835% |
| Even | \((13/7)N/((13/7)K-1)\) | 22.242770% |
| All | \((10/7)N/((10/7)K-1)\) | 28.450172% |

In particular the earlier all-input comparison was sampling nonsquares too; this new square-root chart reproduces the stated numbers and explains their difference.

**Even finer local ledger.** At fixed \(v_2(k)=r\), let \(\alpha\in\{0,1\},\beta,\gamma\ge0\) denote the three two-adic valuations of \(a,b,c\), with sum \(r\). The local multiplier on both masses is
\[
 C_r=\sum_{\alpha+\beta+\gamma=r}2^{-2\alpha-3\beta-\gamma}
     =2^{-r}(2-4^{-r}).
\]
The forbidden unit cofactor subtracts \(2^{-r}\) instead. Hence the exact negative share is
\[
 \frac{N}{K-(2-4^{-r})^{-1}}.
\]
It falls monotonically: \(59.06\%,23.28\%,21.59\%,21.25\%,\ldots\). The archimedean cube moment and the finite valuation choices are separate inputs; forgetting which root band was used cannot recover the sign.

## 2. Why the function-field value is exactly \(13/20\)

Use monic \(a,b,c\in\mathbb F_q[t]\) and \(q\equiv3\bmod4\). The same normal form holds. The norm weight is \(|a||c|^2\); the sign is negative iff \(\deg a\) is odd, regardless of parity of the total degree of \(k\). This last point differs from the old nonsquare-root model: it is \(k^2\) whose degree is automatically even. The chart excludes exactly \(a=b=1\).

If \(\deg k=R\) and \(\deg a=i,\deg b=j\), summing over \(c\) leaves the normalized weight \(Q_q(i)q^{-2i-2j}\) after dividing by \(q^{3R}\), where \(Q_q(i)\) counts squarefree monic polynomials of degree \(i\). The generating function \(\sum_iQ_q(i)u^i=(1-qu^2)/(1-qu)\) follows by dividing the usual polynomial Euler factor by its even-degree copy. The normalized total tends to \(K_q-1\) with
\[
 K_q=\frac{1-q^{-3}}{(1-q^{-1})(1-q^{-2})}
     =\frac{q^2+q+1}{q^2-1}.
\]
Replacing \(u\) by \(-u\) and taking the odd part gives normalized negative weight \(K_q/(q+1)\). Geometric tails justify both limits and give the same ratio for cumulative degree cutoffs. Thus the limiting share is
\[
 \frac{q^2+q+1}{(q+1)(q+2)}.
\]
At \(q=3\) this is exactly \(13/20=65\%\). No alternation between odd and even terminal root degrees remains. The previous analysis of a constant-field degree character was correct for its unrestricted model, but the square was the missing restriction linking it to these specific numbers.

For the absolute program this restores a precise three-coordinate arithmetic incidence, not merely an agreement of signs: \(a\) carries the mark, \(b\) the cofactor, \(c\) the large weighted leg. On integers the exact Dirichlet series of the total weight, for \(\Re s>3\), is
\[
 \sum_{k\ge1}\frac{s(k^2)}{k^s}
 =\zeta(s-2)\left(\frac{\zeta(s-1)\zeta(s)}{\zeta(2s-2)}-1\right),
 \quad s(n)=\sum_{d\mid n,\ d<n}d .
\]
The subtracted 1 is the same endpoint in the function-field expression. The degree character and the residue character still have different geometric origin. Matching incidence coordinates and retaining the endpoint is a useful transfer test; it does not construct an absolute shtuka or justify identifying the two L-functions.

## 3. Decimal endings are a four-state quotient with a hidden bit

For primes \(p>5\), the four allowed endings \(1,3,7,9\) are equally frequent by the prime number theorem for the fixed progression modulus 10 (see [Montgomery–Vaughan](https://www.cambridge.org/core/books/abs/multiplicative-number-theory-i/primes-in-arithmetic-progressions-i/834816762696231E5804B552023CB256)). Multiplicatively the four form a cycle generated by 3:
\[
 1\to3\to9\to7\to1.
\]
The sign of multiplication on this four-element set is \(\chi_5\), the quadratic character mod 5: the generator is an odd four-cycle and its square is even. But the reciprocity sign needs \(\chi_4\), invisible to the ending alone. Exactly one carry bit recovers it:
\[
 \chi_4(10j+d)=(-1)^j\chi_5(d),\qquad d\in\{1,3,7,9\}.
\]
So the \((\bmod20)^\times\) chart consists of the four cyclic endings and an independent residue sign sheet. The quartet \(101,103,107,109\) lies on the diagonal where the two signs agree; \(11,13,17,19\) and \(191,193,197,199\) lie on the other sheet. This exact two-lift count and PNT modulo 20 explain why prime endings cannot predict the missing sign asymptotically.

The \(\{2,3,5,7\}\) wheel is a second exact chart. The 48 reduced classes mod 210 give precisely 12 classes for each ending, since the independent mod-3 and mod-7 registers contribute \(2\cdot6\). For the dense four-site pattern \(\{p,p+2,p+6,p+8\}\) with all primes \(>7\), the filters mod 2,3,5 force \(p\equiv11\bmod30\); avoiding all four forbidden mod-7 starts leaves precisely
\[
 p\equiv 11,\ 101,\ 191\pmod{210}.
\]
The reversal \(p\mapsto-p-8\) exchanges the end lanes and fixes 101. Lift to mod 420 and it exchanges the two parity sheets as well, since it sends the three lower representatives to 401, 311, 221. There are literally three allowed arithmetic lanes and a binary lift, not a claim that the three lanes contain equally frequent genuine prime quartets. The infinitude question for simultaneous prime quadruplets remains independent.

## 4. What the mark does to a tournament

For distinct primes sorted by size, orient the pair \(i<j\) forward when \((p_i/p_j)=+1\), and choose the reverse arrow otherwise. Use the opposite report by replacing this read with \((p_j/p_i)\). Quadratic reciprocity flips **only** edges whose endpoints are both \(3\bmod4\). Thus any complete four-prime decade has just one affected edge: the outer endpoints if the tens index is odd, and the middle endpoints if it is even. The exact path totals in the three wheel exemplars are \(5\to3,\ 3\to1,\ 3\to1\), respectively. These totals are for this stated order convention, not an intrinsic orientation on four residue classes.

There is a universal construction once simultaneous small spacing is dropped. For any labelled tournament choose arbitrary desired last digits and arbitrary \(\chi_4\) marks for its vertices. Inductively place \(p_j\) after the earlier primes: prescribe its class mod 20, and for each earlier \(p_i\) prescribe a class mod \(p_i\) with the desired quadratic sign (using reciprocity and the two fixed marks to reverse the read). CRT produces a coprime class and Dirichlet supplies infinitely many possible next primes. Hence fixed ending frequencies do **not** constrain which tournament occurs; the hidden local comparisons carry the extra information. If all the primes have \(\chi_4=-1\), the raw Legendre relations are antisymmetric and the numerical order convention is unnecessary. This is a constructive separated-primes theorem, not a route to simultaneous prime \(k\)-tuples.

## 5. Two distinct square-root cuts on the same wheel

Fix any reduced residue class \(r\bmod Q\) with \(Q\) an even wheel. Then \(a,b,c\) must all be units at \(Q\); for each \(a,b\) the condition selects exactly one class \(c\equiv r/(ab)\bmod Q\). Its cubic moment has the same leading coefficient for *every* \(r\). Consequently the negative share is independent of the chosen lane once the wheel and unit requirement are fixed. Remove the Euler factors of \(p\mid Q\) from \(K,N\) (starting from the odd-root formulas) and keep the subtraction 1. This gives **71.4606%** across all four unit last-digit lanes of arbitrary square roots, and **52.0522%** across the 48 lanes of the 210 wheel. The sign is sensitive to which small primes the wheel erases, not to which one of its surviving lanes is chosen.

If the square root is itself prime, only divisors \(1,p\) remain. The negative weight is \(p\) precisely when \(\chi_4(p)=-1\). PNT in the two mod-20 lifts and partial summation give **50%** asymptotically for every unit ending in this prime-root sample. A concrete prime quartet centered at \(m=p+4\) has two negative roots adding to \(2m\), and negative share \(2m/[4(m+1)]\), whichever of the two signs is active. At the quartet centered at 105 this is \(105/212\), with the \(+1\) terms from the four proper unit divisors. Thus “frequency of prime endings”, “negative weight of prime squares” and “negative weight of arbitrary squares on that residue lane” are three different exact reads. The carry bit and the cofactor exclusion identify when they can and cannot be transferred.
