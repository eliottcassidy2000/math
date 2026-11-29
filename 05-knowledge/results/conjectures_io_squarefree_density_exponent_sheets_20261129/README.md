# Conjectures.io overnight: rare squarefree obstructions and two exponent sheets

Partial progress on [Erdős 11](https://conjectures.io/problems/erdos11-erdos-11) and [Erdős 9](https://conjectures.io/problems/erdos9-erdos-9). These are mathematical notes with executable arithmetic checks, not Lean submissions. Neither all-target conjecture is resolved.

## Erdős 11: a limiting representation law and a very small exceptional upper density

Let $R(n)=\#\{e\ge1:2^e<n,\ n-2^e\text{ is squarefree}\}$ for odd $n$. Using the finite numerical inputs below, the **upper natural density among odd integers of $R(n)=0$ is less than $10^{-322}$**. Also the upper density of $R(n)<(1/100)\log_2 n$ is less than $10^{-310}$. Using an independent short replay of all primes only up to one million, the corresponding bounds are $10^{-70}$ and $10^{-69}$, respectively. These are bounds on density, not a claim of zero exceptions or a further interval verification of Hercher's [check through $2^{50}$](https://arxiv.org/abs/2411.01964).

### The probability space and the transfer to integers

Take independently uniform residues $n_p\bmod p^2$ for odd primes $p$. Write $d_p=\operatorname{ord}_{p^2}(2)$, $A_p=\mathbf1_{\{n_p\in\langle2\rangle\bmod p^2\}}$. A prime contributes either nothing or a single exponent class modulo $d_p$. The fraction it blocks is $Y_p=A_p/d_p$, with $\mathbb E Y_p=1/p^2$.

For fixed $P$, let $Z_P$ be the fraction of exponent residues avoiding all primes $3\le p\le P$, over the least common multiple of their orders. This random variable depends on finitely many $n_p$ and decreases pointwise to some $Z\in[0,1]$. The union bound gives $Z_P\ge1-\sum_{p\le P}Y_p$, hence $Z\ge1-\sum_p Y_p$ almost surely; the sum is integrable.

The ratio $R(n)/\log_2 n$ for uniform odd integers tends **in distribution** to $Z$. Here are the details needed for the transfer. On odd $n\in(X,2X]$, keep exponents $1\le e\le J=\lfloor\log_2(X/2)\rfloor$; at most a bounded number of omitted positive exponents can contribute. For each fixed $P$, the fraction passing its truncated tests differs uniformly from $Z_P(n)$ by $O_P(1/J)$ because exponent tests are periodic. The joint residues for $p\le P$ become uniform by the Chinese remainder theorem. For the remaining primes and each fixed $e\le J$, there are at most $N_X/p^2+1$ odd integers in the interval where $p^2\mid n-2^e$, where $N_X$ is the number of odd integers in the interval. Only $p\le\sqrt{2X}$ can contribute, by positivity. Thus the expected fraction of good exponents lost to primes above $P$ is at most $\sum_{p>P}p^{-2}+O(X^{-1/2})$, uniformly in $J$. This proves convergence of expectations against bounded Lipschitz functions, by first sending $X$ to infinity and then $P$ to infinity. Summing over dyadic intervals proves the same limiting distribution up to $X$. For a closed threshold $R(n)/\log_2 n\le\delta$, the upper density is therefore at most $\Pr(Z\le\delta)$. This proof does not identify the mass at zero with the density of exact failures.

### Bounding the small tail of the law

A non-Wieferich prime has $d_p=p\,\operatorname{ord}_p(2)$. [Granville and Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf), pp. 8–9, give $\sum_{p>2}1/(p\operatorname{ord}_p(2))<0.372$ and report that below $4\cdot10^{12}$ the only base-2 Wieferich primes are 1093 and 3511, with orders 364 and 1755. The latter two contribute at most $1/364+1/1755$, so all non-Wieferich primes plus these two contribute less than $0.376$ for *every* residue input. For an alternate cutoff $P=10^6$ the short replay independently checks the Wieferich part. We use the published $0.372$ estimate in both versions. The stronger cutoff is a published finite computation, not an assumption about all larger primes.

Thus $Z\le\delta$ requires $S=\sum_{p>P,\ p\text{ Wieferich}}Y_p\ge h=0.624-\delta$, where $P=10^6$ or $4\cdot10^{12}$. For these cutoffs each summand is bounded by $M=1/20$ or $1/42$, respectively: $p>P$ implies $d_p>\log_2 p$, with $2^{19}<10^6$ and $2^{41}<4\cdot10^{12}$. Also $\mathbb E S\le\sum_{m>P}m^{-2}\le1/P$ without any assumption on future Wieferich primes.

For an integer $\ell$ with $h>(\ell-1)M$, the ordered product sum over $\ell$ distinct prime indices satisfies
$$
\sum_{\substack{p_1,\dots,p_\ell\\\text{distinct}}}Y_{p_1}\cdots Y_{p_\ell}
\ \ge\ \prod_{j=0}^{\ell-1}(h-jM)
\qquad(S\ge h).
$$
Indeed, once $j$ distinct factors have been chosen, the available mass is at least $S-jM$. On the other hand, by CRT independence the expectation of the ordered distinct product sum is at most $(1/P)^\ell$. Both statements extend to infinite prime sets by nonnegative sums. Therefore
$$
\Pr(Z\le\delta)\ \le\ \frac{P^{-\ell}}{\prod_{j=0}^{\ell-1}(0.624-\delta-jM)}.
$$
Use $\ell=13,27$ at $\delta=0$, and $\ell=13,26$ at $\delta=0.01$, for $P=10^6,4\cdot10^{12}$ respectively. BigInt comparisons in the replay establish the four decimal inequalities stated above. This distinct-prime moment bound keeps track of how many genuinely different large-prime contacts are needed; a single high-multiplicity congruence cannot be reused in the product.

For comparison, Granville and Soundararajan prove a zero-density result under a hypothesis on the sum of reciprocal orders. The present argument gives unconditional tiny positive bounds by putting a distribution on active contacts, rather than requiring a deterministic bound for every prime. A route to zero density would need more than the rarity bound above, for example a structural argument that positive-probability total exclusion always reduces to an impossible finite cover.

## Erdős 9: two short exponent sheets rule out enlargements of the standard CRT bank

For [Erdős 9](https://conjectures.io/problems/erdos9-erdos-9) a sufficient construction would assign one residue $c_p\bmod p$ at each prime in some finite bank $P$, so that for every pair of exponents $(a,b)$ some $p$ divides $c_p-2^a-2^b$. Indeed the CRT would give a positive-density progression of odd targets; cases where the remaining prime equals one of the finite bank primes account for only $O_P((\log X)^2)$ exceptions. This is stronger than constructing infinitely many exceptions, as in [Crocker](https://msp.org/pjm/1971/36-1/pjm-v36-n1-p09-s.pdf), and is not the only conceivable route to a positive-density result.

A useful test is to hold the exponent difference fixed: for $b=a+d$ the target to be covered is $(1+2^d)2^a$. At each bank prime, if the first factor vanishes the entire sheet is covered only by $c_p=0$; otherwise at most one progression modulo $\operatorname{ord}_p(2)$ is covered. In particular, on the two sheets $d=0,1$ the coefficients are 2 and 3. The prime 3 can contribute to at most one sheet: it covers all of $d=1$ if $c_3=0$, and otherwise contributes to $d=0$ only. Thus in any complete two-power bank,
$$
\sum_{p\in P,\ p\ne3}\frac1{\operatorname{ord}_p(2)}\ \ge 1.
$$
If $3\in P$ with $c_3\ne0$, a further capacity bound follows by summing the required unit coverage on each sheet: weighting each $p\ne3$ by 2 if $3\in\langle2\rangle\bmod p$ and 1 otherwise, the resulting reciprocal sum is at least $3/2$. This is because a nonzero $c_p$ can occur on both sheets only when their two multiplicative cosets coincide.

The six classical primes $\{3,5,7,13,17,241\}$ (see the single-power cover in §2 of Granville–Soundararajan) have non-3 reciprocal sum $5/6$. So **regardless of residue choices**, they cannot block both sheet types. The failure persists on the ten-prime bank
$$
\{3,5,7,11,13,17,73,97,241,257\}
$$
by the exact finite replay. Its common period is 720, and only 1,440 ordered probes are needed: $(a,a)$ and $(a,a+1)$ for $a\bmod720$. The diagonal alone *can* be covered. To decide both sheets, take any uncovered probe. Each unassigned prime has exactly one residue that can cover it, so branch on which prime to assign next and force that residue. This is a complete case split: in a successful completion some unassigned prime must cover the probe. Memoizing the failure states only needs the pair consisting of the remaining prime subset and the covered probes. The final replay checks both the diagonal witness and exhaustion of the two-sheet tree. This excludes this bank and its subbanks, not arbitrary prime banks, and does not imply the existence of a prime representation for the uncovered exponent pair.

The two-sheet rejection is analogous to the repo's guarded Collatz and tournament searches: retain exact residue compatibility across two views of the same variable, rather than score either view separately. It can be used before attempting much larger full pair tables.

