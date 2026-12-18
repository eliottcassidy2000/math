# Middle-band carry reduction for any fixed admissible prime tuple

The [middle-radix twin criterion](https://github.com/eliottcassidy2000/math/blob/77d61ab3255ef54a323e3265db26edf8fa24e48a/research/armstrong-carry-middle-prime-band-twin-deficit.md) applies to every fixed prime pattern and any extra marked position outside that pattern. This adds an independently selectable center, not a new prime asymptotic.

Fix k distinct integer offsets H, and an integer c not in H. Let A_H(X) count n≤X with every n+h prime. Ignore the finitely many n with n+c≤1. For 2≤Y≤X^(1/4), set

    M_H,c(X,Y) = sum_{Y<ell≤X/Y, ell prime} log(ell)
                    times #{n≤X : n+H all prime, ell divides n+c}.

Then uniformly in Y,

    A_H(X) log X = M_H,c(X,Y) + O_H,c(X(1+log Y)/log^k X).

For admissible H and log Y=o(log X), its Hardy–Littlewood asymptotic is therefore equivalent to this one weighted (k+1)-prime pool having the expected main term, S(H) X/log^(k−1) X. Each choice of center gives the same pooled statistic to within the error above; no matching of the individual radix marks is implied.

**Proof.** Prime factorization of n+c gives the exact log-weight identity with all powers ell^j. The usual k-form upper sieve gives A_H(t)≪_H t/log^k t, so replacing log(n+c) by log X costs O_H,c(X/log^k X) by partial summation. For q=ell^j≤sqrt X impose n+c≡0 mod q and sieve the k forms qt+h−c over an interval of length comparable to X/q. At primes not dividing q or the fixed pair differences, the root count is k; the finitely many small and collision primes contribute a bounded factor. The one additional prime ell dividing q changes the singular factor by a bounded amount, with a local obstruction handled by the bounded number of exceptional tiny-prime values. This gives O_H,c(X/(q log^k X)) uniformly. Thus ell≤Y and repeat powers q≤sqrt X contribute O_H,c(X(1+log Y)/log^k X). For larger proper powers, the trivial count O(X/q+1), the O(sqrt U log U) count in a dyadic shell, and logarithmic weighting give O(X^(3/4) log² X).

For ell>X/Y, write n+c=a ell, where 1≤a≤2Y. The forms are t and at+h−c for h∈H. Away from primes dividing a or the fixed nonzero product of all offsets h−c and pair differences, they have k+1 distinct roots. At sufficiently large primes dividing a and not the fixed product, the root count drops to one. The upper sieve therefore bounds the level-a count by
     
    O_H,c((X/a) g(a)/log^(k+1) X),
    g(a)=∏_{r|a, r>2(k+1)} (1+O_k(1/r)),

with a fixed nonnegative choice of the constant in g. Bad primes in the fixed product only change the implicit bound. A local obstruction forces some linear form to equal its obstructing prime, yielding O_H,c(1) exceptional t per a: such an obstructing prime is at most k+1. The uniform sieve uses length X/a≥X^(3/4)/2 and a fixed sufficiently small power of that length as cutoff; excluding values equal to sieve primes costs a smaller power uniformly after summing a. The divisor expansion of g gives Σ_{a≤Z}g(a)/a≪_k log(2Z), because the squarefree divisor coefficients are O_k(1/r) at primes and are weighted by another 1/r. Multiplying by log X and summing gives the stated budget. The inequality uses upper sieving only, as in the original middle-band proof; it does not supply the target asymptotic.

For H=(0,2,6), centers c=1 and c=3 both give equivalent four-prime pools. Their difference is bounded by O(X(1+log Y)/log³X) despite the generally different individual marked divisors. Taking Y=exp(sqrt(log X)) makes the difference smaller than the expected X/log²X pool by a factor O(1/sqrt(log X)).
