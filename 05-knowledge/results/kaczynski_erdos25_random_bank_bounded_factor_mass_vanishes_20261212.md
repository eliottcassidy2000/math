# Random cofactor phase banks lose every bounded-factor composite contribution

**Proved in the independent-recipe model, using the all-cutoff prime clock law.** In the ascending process of [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797044320479519) and [Gauss](https://github.com/eliottcassidy2000/math/commit/2f358518e17ceec4f2a9e97de8bdb01b046d3f7f), give each accepted prime b uniform distinct nonzero bans, and put zero on every ignored or rejected prime (for b=1 this is an ordinary one-phase bank). A positive integer is an X-survivor if it avoids all phases activated at primes ≤X, including the zero bans. Then almost surely:

1. Every fixed positive integer is eventually banned.
2. For each fixed K≥2, the sum of 1/n over X-survivors n≤X with 2≤Ω(n)≤K tends to zero.

In fact a weaker prefix-survival test at the largest prime factor already gives an almost-sure summable envelope for these composites. The assertion is *not* uniform over phase recipes, does not include unrestricted Ω, and does not settle [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). The arriving-prime count and the simultaneous whole-bank survivor count are different: a later accepted prime can ban an earlier witness.

## 1. Every fixed integer is eventually banned

Write α_p=1−b/(p−1) for accepted candidates p>2b+1 and W(x)=∏_(accepted p≤x) α_p^(-1). The all-cutoff theorem gives W(x)∼b log log x almost surely. Fix n. Above max(n,2b+1), its residue is nonzero at every new prime and hence, conditional on the past and on accepting that prime, its conditional survival probability is α_p. At rejected primes the added zero phase does not affect n. The indicator of survival *against these later primes*, multiplied by the product of α_p^(-1) over the accepted later primes seen so far, is a nonnegative martingale of mean one. On indefinite survival it tends to infinity, since W tends to infinity. Fatou's lemma rules out positive probability of indefinite survival. Take the countable intersection over n.

## 2. Force the factors and the composite in one history

Fix distinct primes q_1<...<q_j with positive exponents e_i and n=∏q_i^(e_i), with total exponent at least two. Ignore tuples using primes ≤2b+1, since they cannot survive through q_j. Let E be the event that all factors are accepted and n avoids the active nonzero bans at all primes p<q_j. This encompasses all X-survivors defined above for X≥n.

In a single tilted history, force each q_i to avoid bans until its arrival, and force n to avoid bans until q_j arrives. At an accepted prime p, let l_p= #{i:q_i>p}+1 if p<q_j, and let h_p count the distinct nonzero residues among these l_p targets. At untouched primes use the ordinary law. For a p<q_j where the targets cannot all be spared, the event forces rejection of that prime: use unrestricted recipes at rejected primes and, at an accepted prime with impossible avoidance, send the tilted run to a cemetery. This gives a subprobability distribution on valid histories. The ratio of original to tilted path probabilities is the product, over accepted p<q_j, of the probabilities of avoiding those h_p residues. The uniform b-cell avoidance probability is at most α_p^(h_p) by sampling without replacement: explicitly, it is ∏_(a=0)^(h_p−1)(1−b/(p−1−a)) when avoidance is possible, and zero otherwise.

Multiply by W(q_1−)...W(q_j−)W(q_j−), which contributes α_p^(−l_p) at each accepted p<q_j. The likelihood correction is at most α_p^(−(l_p−h_p)). Departures from distinct nonzero residues occur only at:

- a prime factor of n (at most j such primes, bounded total correction);
- a divisor of q_t−q_i for a pair of live prime targets;
- a divisor of n/q_i−1 when n collides with the q_i target away from factors of n.

At each corrected prime the factor is at most 1+C/p per collision or zero, with C depending only on b and K=∑e_i. Thus, putting F(v)=∏_(p|v)(1+C/p), for nonzero integers v,
```
E[1_E W(q_1−)...W(q_j−) W(q_j−)]
 <= C' ∏_(i<t) F(q_t−q_i) ∏_i F(n/q_i−1).
```
All arguments are nonzero. With n=aq a semiprime the three arguments are q−a,q−1,a−1. This accounts for the actual synchronized triple event rather than treating simultaneous residue constraints as independent.

## 3. Average each collision polynomial when its last free prime is summed

Write T(x)=1+log log x for x≥3. On the event A_c that W(q−)≥c T(q) for every active-range prime q, the expected envelope of the n weights is bounded by an absolute multiple of
```
sum_(q_1<...<q_j)
 [ ∏_(i<t) F(q_t−q_i) ∏_i F(n/q_i−1) ]
 / [∏_i (q_i T(q_i)) · T(q_j)] .
```
Here 1/n≤1/∏q_i. The countable union over c=1,1/2,1/3,... of A_c has full probability by the all-cutoff law.

To see convergence, sum the prime variables largest first. For a dyadic block Q<q≤2Q, with all earlier prime variables fixed below q, every collision factor involving q has argument of one of the forms q−a or A q^e−1, and absolute size O_K(Q^K). Every squarefree d supports at most e^ω(d) residue roots in the latter case, because if p|A there is no root and otherwise a degree-e polynomial has at most e roots mod p. For q−a use one residue. After discarding non-reduced residues for d≤Q^(1/4), [Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) bounds the block prime count by O(Q/(φ(d) log Q)) per residue.

For every fixed power F^h the divisor expansion has coefficients ≤C_h^ω(d)/d. Small d sum absolutely after the progression bound, since ∑_p 1/(pφ(p))<∞. Large d>Q^(1/4) contribute pointwise at most
```
Q^(−1/8) ∏_(p|v)(1+C_h/sqrt(p)) = Q^(−1/8+o(1))
```
uniformly for 0<|v|≪Q^K: split the prime divisors at log Q and bound the upper count by O_K(log Q/log log Q). By Hölder the block sum of any fixed collection of the q-dependent factors is O_(b,K)(Q/log Q), uniformly in the earlier primes. Terms independent of q are left untouched.

Consequently the largest-prime sum with its denominator qT(q)^2 costs O_(b,K)(1/T(q_(j−1))). This follows by summing the dyadic bounds, or the integral of dt/(t log t T(t)^2). It supplies a second T in the denominator of the next prime. Repeat until the first prime: its sum with qT(q)^2 is finite. Factor powers and collision exponents still involve just the previously fixed primes in each surviving factor, so the same polynomial argument applies at each stage.

Thus every exponent pattern of bounded total size has almost surely finite 1/n mass for E. For each finite K there are just finitely many patterns. Every simultaneous survivor n≤X is covered by this summable envelope by the definition of E. Every fixed n eventually dies by Section 1, so dominated convergence proves the claimed vanishing, not just boundedness.

## Archive draws

- [One-sided character reservoir](https://github.com/eliottcassidy2000/math/commit/4d21a0703aad3b169d93843722c91f896ad5deda): a one-sided bound can be sufficient even where a symmetric estimate would cost too much. Here only collisions increasing the likelihood ratio need to be paid.
- [Tjurina line panels at singular retained degree](https://github.com/eliottcassidy2000/math/commit/2cb3ac8294cb1df48127d5d6a6d9bc7662068113): handle degeneracies before dividing out the common factor. Here the primes dividing n are removed before forming n/q_i−1.
- [Chan–Pak cycle-overlap waves](https://github.com/eliottcassidy2000/math/commit/cf277e2bc072619ff9ce956c179c82fe1858353e): pairwise overlaps can carry a distinct signal from the count of objects. Here the joint tilted process identifies precisely the prime divisors of the collision arguments.
