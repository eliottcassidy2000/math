# Actual large primes in the erased binomial row at a fixed binary gap

Fix an integer l>=1, put L=2^l, let Q=2^h grow, and set M=LQ. Let G_Q(M) be the gcd of the proper binomial coefficients with lower index a multiple of Q. Then the number of distinct prime divisors of G_Q(M) above sqrt(M) is
\[
(A_L+o(1))\,\frac{Q}{\log Q},\qquad
A_L=\sum_{\substack{a\ge1\\a\ {\rm odd}}}\frac1{a v_a},\qquad
v_a=\min\{v\ge1:Lv\equiv1\bmod a\}.
\]
In particular when L=2, A_2=2 log 2. The count of integer rail candidates above sqrt(M), before requiring primality, is A_L Q/2+O_{L,epsilon}(Q^(1/2+epsilon)). The result uses the prime number theorem and the usual upper bound O(Y/log Y) for primes in an interval of length Y (e.g. Brun–Titchmarsh), not a conjecture about prime values of shifted powers.

## 1. From a congruence to a whole interval of ordinary primes

For a prime p>sqrt(M), write M=ap+c. For large Q, a<Q; c>=Q would immediately allow the proper carry-free index Q using only ones. At c<Q the Lucas empty rectangle applies. If a is even, c is even and the half rectangle already gives the carry-free index M/2 (since L is even), so a,c must both be odd. Because c=M-ap, gcd(a,c)=1 for odd a. The positive-certificate criterion says exactly Q=au+cv with u,v>=1.

Fix any odd a and impose integrality of the formal quotient p=(M-c)/a. Then c≡M mod a, whence the certificate requires Lv≡1 mod a. Its smallest accessible positive v is v_a, so the certificate exists iff c<= (Q-a)/v_a. All allowed c are the odd members of a single progression modulo 2a. Under c↦(M-c)/a they give **every odd integer** in the corresponding interval, of length (Q-a)/(a v_a), with endpoint rounding of size O(1). There is no extra progression restriction on p.

These intervals, one for each a, do not overlap in their integer candidates. For a>1, Lv_a=1+ka>=a+1 since L>=2. Thus c< Q/v_a <= M/(a+1), which gives c<p and pins floor(M/p)=a. At a=1, v_1=1, and c<=Q-1<M/2 or equals neither endpoint, giving the same conclusion. Hence the rail is automatically in the original two-digit region whenever p>sqrt M. All surviving primes p>sqrt M have exponent exactly one, since their base-p row has only two digits and the binomial valuation has at most one borrow.

## 2. Integer census and the prime asymptotic

The series for A_L converges since v_a> a/L for a>1. For a<=sqrt(M), summing the progression counts gives Q/(2 a v_a)+O(1) per a, up to candidates p<=sqrt M. Such candidates can occur in a unique a within distance 1 of sqrt M: the interval has p in (M/(a+1),M/a), so either lies entirely on one side or crosses once. That crossing interval contributes O_L(1) candidates, using a v_a > a^2/L. For a>sqrt M, each candidate has c<=QL/a<sqrt M and a divides M-c. Thus even if all these lower candidates were counted they cost O_{L,epsilon}(Q^(1/2+epsilon)) by the divisor bound. Equivalently one can omit those a by the p>sqrt M condition. The skipped main sum over a>sqrt M is O_L(sqrt Q). This proves the integer asymptotic.

For primes, any fixed finite set a<=D contributes asymptotically
\[
\frac Q{\log Q}\sum_{a\le D,\ a\ {\rm odd}}\frac1{a v_a}
\]
by the prime number theorem in the finitely many proportional intervals. For D<a<=(log Q)^2, the interval length is at least of order Q/(log Q)^4 since v_a<=a; the standard prime interval upper bound gives a total O_L(Q/(D log Q)). For a>(log Q)^2 the integer count above is O_L(Q/(log Q)^2+sqrt Q) (use a<=sqrt M for all actual candidates), which is o(Q/log Q). Let D grow to get the limit.

For L=2, v_a=(a+1)/2 for every odd a including 1. Thus A_2=2 sum_{a odd}(1/a-1/(a+1))=2 log 2. This sharpens the formal geometric frontier into a prime count in a regime where the target row moves with the erasure: the integer filter changes the apparent quotient rails into intervals, not thin polynomial sequences.
