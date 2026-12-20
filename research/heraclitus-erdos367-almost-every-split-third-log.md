# Erdős #367: the third-log gain for almost every real split

The fixed-ratio [rational preload](https://github.com/eliottcassidy2000/math/blob/main/research/erdos367-rational-split-third-log-preloaded-odd-clock.md) and [prescribed third-log allocation](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-erdos367-prescribed-balanced-third-log-splits.md) tune a long odd Pell clock using congruences. Here a metric lacunary selection reaches Lebesgue-almost every ratio, rather than selecting ratios with special rational approximations. This keeps the third logarithm with no further iterated-log loss in the same Pell family. It is not an upper bound for [Erdős #367](https://github.com/google-deepmind/formal-conjectures/blob/052e41081fc7cd924311c33dbde51b56b2d6dd40/FormalConjectures/ErdosProblems/367.lean) and does not include all individual irrational ratios.

**Theorem.** Fix `0≤δ≤1`. For almost every positive real ratio λ, put α=3/(2(1+λ)) and β=3/2−α. For infinitely many positive consecutive integers N,N+1, the largest cubefull divisors satisfy
```
B3(N)   >> N^(3/4) (log N)^α (log log log N)^δ     / (log log N)^(2α),
B3(N+1) >> N^(3/4) (log N)^β (log log log N)^(1−δ) / (log log N)^(2β).
```
Constants may depend on λ and δ. In particular one can take the same full-measure set for any countable list of prescribed allocations δ.

## Metric preload: a block of H trials suffices

Write a=2+sqrt(3), κ=1−δ/(2α), T=5^(e+1), and H=6T. Fix the residue class of positive integers m given by
```
m ≡ 3 (mod 6),       m ≡ 5^e (mod 5^(e+1)).
```
For s=2^j we want an m in that class within 1/8 of
```
F_(e,j)(λ) = 2λs + 2κ log(T)/log(a).
```
This is affine in λ: κ=1−δ(1+λ)/3. For all sufficiently large e and H≤j<2H its slope lies between 2^j and 2^(j+2). On a fixed compact dyadic interval of positive ratios, a trial event is the inverse image of the intervals of radius 1/8 around the residue class. Keep only full dyadic cells of depth j+8 contained in that event. Each full interval of the event still retains a fixed positive fraction: its length is at least 2^(−j−4), longer than sixteen such cells. These inner events are measurable at the stated dyadic depth.

On every dyadic interval I of depth L with L≤j−log₂H−O(1), a trial has conditional measure between c/H and C/H. Indeed its image has length much greater than H, and each complete period contains the same fixed-width target interval, with a fixed fraction retained after rounding. For **any** dyadic interval of depth L the upper bound is C(1/H+2^(L−j)), by counting complete periods and at most two partial intervals. Thus for j<k, conditioning on a retained cell at trial j gives an upper bound C(1/H+2^(j−k)) for trial k (absorb the depth offset 8 into C).

Let Z count successes in the H consecutive trials, conditional on a dyadic cell of the preceding exponent stage. The previous stage has depth at most 2H/5+8, so E[Z] is bounded below and above by positive constants. The pair estimate gives
```
E[Z²] <= C + (C/H) sum_(H≤j<k<2H) (1/H + 2^(j−k)) = O(1).
```
By Cauchy–Schwarz the conditional chance of at least one success is uniformly bounded below by a positive constant. All preceding outcomes are measurable on the partition into those preceding dyadic cells. Consequently the chance that every stage e0,…,e1 fails is at most (1−c')^(e1−e0+1). Letting e1 grow and then taking all e0 proves infinitely many successful stages for almost every λ. Cover the positive line by countably many compact dyadic intervals. This conditional second moment avoids throwing away all but every O(e)-th trial: it gives T comparable to j, not j/log j.

## Arithmetic transfer

Take a successful stage for a fixed λ that is not an even integer. Use the [pinned dyadic/odd Pell promotion](https://github.com/eliottcassidy2000/math/blob/206095b416d7d24d104121aba37c7617c943c12f/research/erdos367-balanced-cubic-third-log-gain.md). Put P=X_s=(a^s+a^(−s))/2, S=a^(−(m−1)/2)(a^m−1)/(a−1), and S0=S/T. The order of a mod 5 is three, with lifting constant one; hence v5(S)=e+1. The calibrated m gives S comparable to P^λ T^κ. All primes of P have a-order 4s and therefore have the shape 4us±1. Primes of S have odd order and do not divide P. If a prime 4us±1 dividing P also divided m, write m=l(4us±1). The positive integers l,u would be bounded for our fixed λ since m/s→2λ, forcing an eventual equality 2λ=4lu along a subsequence. This is impossible for the chosen ratio. Thus the two moduli 2sP² and mS0² are coprime for large stages.

The standard CRT t-index from the pinned promotion satisfies t<<s²P²S0² and t≥1+sP². Its associated consecutive pair has the two base cubefull factors of order N^(3/4), multiplied respectively by at least P³ and T S0³; these promoted primes are disjoint from the relevant base. The clock identities also give log N comparable to t. As in the prescribed-allocation calculation,
```
P³     >> t^α T^δ     / s^(2α),
T S0³  >> t^β T^(1−δ) / s^(2β).
```
For example the second expression follows from T S0³ comparable to P^(3λ) T^(3κ−2), and 3κ−2+(2−2κ)β=1−δ. The bounds for t imply log t comparable to s, and hence j comparable to log log t. Since j is between H and 2H, T is comparable to log log log N. Substitution proves the claimed gain. Successful exponents tend to infinity, so the generated t and N do as well.

This is a measure statement in the desired logarithmic split, built from exact deterministic Pell and CRT identities. It does not assert independence of Pell residual primes or that a specifically named irrational lies in the full-measure set.
