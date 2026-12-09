# Five zeta-quotient families and a Frobenius extension of the prime sign

The [explicit prime-knot cutoff](../rh_prime_knots_explicit_cutoff_20261208/README.md) combined three logically different devices: reveal a spectral pole rather than cancel it, keep a real bias large enough to give a sign, and control the remaining tail. They extend beyond primes, but not in exactly the same way. Here are five infinite or classical coefficient families, plus a single-progression criterion for Dirichlet GRH and a degree-one-prime criterion for Dedekind zeta functions. The equivalences are not claimed as a wholly new literature list.

## 1. An exact common method: Riesz smoothing and one-sided bounds

Put R_m(a;X)=sum_(n<=X) a_n(1−n/X)^m and K_m(s)=m!/[s(s+1)...(s+m)]. The Mellin transform in X is K_m(s) times the Dirichlet series of a_n (extend the sum by zero below 1), initially in its domain of absolute convergence. Subtract explicit main pole terms to form the error E(X).

If the remaining transform is regular at every real s>alpha, and an off-line nontrivial zero forces a surviving pole with Re s>alpha, then **either upper bounds alone or lower bounds alone** of order X^(alpha+epsilon) for every epsilon>0 exclude that zero. For example if E(X)<=C X^(alpha+epsilon) eventually, the transform of C X^(alpha+epsilon)−E(X) has a nonnegative tail. Landau then precludes any surviving pole with real part greater than alpha+epsilon, since there is no real singularity there. The opposite inequality uses the opposite sign. The threshold and smoothing must be matched to the actual numerator, denominator, and pole order.

| Coefficients | Dirichlet series | Riesz order | Main term | alpha |
|---|---|---:|---|---:|
| Möbius mu(n) | 1/zeta(s) | 1 | 0 | 1/2 |
| Liouville lambda(n) | zeta(2s)/zeta(s) | 1 | 0 (the real pole at 1/2 is on the boundary) | 1/2 |
| indicator of k-free integers, k>=2 | zeta(s)/zeta(ks) | 1 | X/[2 zeta(k)] | 1/(2k) |
| Jordan J_d(n), d>=1 (d=1 is Euler phi) | zeta(s−d)/zeta(s) | d | K_d(d+1) X^(d+1)/zeta(d+1) | 1/2 |
| Dedekind psi(n)=n prod_(p|n)(1+1/p) | zeta(s)zeta(s−1)/zeta(2s) | 2 | zeta(2) X²/[12 zeta(4)]−X/[6 zeta(2)] | 1/4 |

For each row either one-sided condition is equivalent to ordinary RH. Under RH shift the smoothed Mellin integral to Re s=alpha+epsilon (with epsilon sufficiently small). Use the classical RH bound 1/zeta(s)<<_(delta,eta)(1+|t|)^eta on fixed strips to the right of 1/2, and functional equation/convexity for the numerators. For Jordan at s=1/2+epsilon the numerator costs O(|t|^(d−epsilon)), while K_d is O(|t|^(−d−1)); pick eta<epsilon. For Dedekind psi at 1/4+epsilon, zeta(s−1) costs O(|t|^(5/4−epsilon)) and convexity for zeta(s) adds less than 1/2, so K_2 makes the vertical integral absolutely convergent. The other rows are simpler. This proves the two-sided error bounds on RH. For the classical reciprocal bound and standard equivalents see [Titchmarsh](https://sites.math.rutgers.edu/~zeilberg/EM18/TitchmarshZeta.pdf); for adjacent work see [smoothed totient distributions](https://arxiv.org/abs/2207.07722) and [Riesz means of the Dedekind function](https://www.jstage.jst.go.jp/article/kyushujm/71/1/71_105/_article/-char/en).

Conversely, the Möbius and Liouville poles at an off-line rho cannot cancel (zeta(2rho) is nonzero for Re(2rho)>1). For Jordan, zeta(rho−d) has nonzero imaginary part and lies to the left of the critical strip, so again there is no cancellation. In the k-free row, take an off-line rho to the right of 1/2 of **least absolute ordinate** among such zeros. If zeta(rho/k) were zero, reflection would give a right-of-line zero with smaller ordinate, impossible. Thus rho/k is a surviving pole. The same minimum-height argument works for the Dedekind-psi row with k=2; the extra numerator zeta(rho/2−1) also cannot vanish. After the listed main terms are removed, there are no real poles to the right of alpha. This gives all of the converses. A zero of a numerator by itself is not detected, which is why an ordinary lattice-counting Dirichlet series such as 4 zeta(s)L(s,chi_−4) gives no such RH converse by this method.

## 2. Degree-one prime ideals: the positive bias is a swappable pair count

Let K be any fixed number field, G the Galois group of its normal closure acting transitively on its embeddings, and m_j(g) the count of j-cycles of g in that action. At an unramified rational prime p the first-prime coefficient in the logarithmic derivative of Dedekind zeta is m_1(Frob_p) log p. This is the weighted count of degree-one prime ideals above p. The second coefficient is (m_1+2m_2)(Frob_p) log p, or Fix(Frob_p²) log p. See [Sutherland on Frobenius and permutation traces](https://math.mit.edu/~drew/conm14904.pdf) and [MIT's Chebotarev and Frobenius notes](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/pages/lecture-notes/).

Define the first-prime read P_K(X)=sum_(p unramified) m_1(Frob_p) log p W_r(p/X), with the same r>1 ramp as in the ordinary prime proof. By Chebotarev the mean of the second coefficient without its log weight is

    a_K = E_G Fix(g²) = 1 + 2 E_G m_2(g)
        = 1 + (number of unordered pair orbits whose stabilizer can swap the pair).

The last equality is a literal tournament symmetry bridge: sum over unordered pairs, and for each pair orbit the average number of swapped pairs is 1/2 if its stabilizer acts onto the two-element swap group, and zero otherwise. Thus an odd order action has a_K=1; a two-transitive action has a_K=2. For a regular Galois action a_K is the number of group elements satisfying g²=1.

Removing the square prime terms therefore supplies the positive bias b_r a_K after division by sqrt(X), where b_r=(2/3)(r−sqrt(r)). Higher powers and ramification are o(sqrt(X)). The integrated explicit formula has poles from zeros of Dedekind zeta with coefficients −m_rho M_r(rho); M_r(1)=0 removes the main pole. Under Dedekind RH a real central zero adds a nonnegative constant because M_r(1/2)<0. The rest are absolutely summable oscillations. This gives the same spectral setup as for zeta, with a bias computed from a finite permutation action.

## 3. One progression suffices, even guarding against real exceptions

Use U_(K,N)(X)=N^(-2) sum_(0<=i,j<N) (4^i5^j)^(-1/2) P_K(4^i5^j X). Put a_N=max(1,floor(sqrt(log N))) and form a single guarded read

    J_(K,N)(X)=(1+a_N)U_(K,N)(X)−(a_N/sqrt(2)) U_(K,N)(2X).

Dedekind RH for K holds **iff** for every sufficiently large N this read is eventually nonnegative as real X grows (the cutoff can depend on K,N). The guard is part of the test, not an added deterministic square-root term.

Why the forward direction works: the 4–5 filter preserves the positive bias and any central constant. The noncentral coefficient sum is O_K,r(log log N/log N), by exactly the elementary two-clock argument in the [compact filter](../rh_four_five_compact_filter_20261208/README.md). For bounded ordinates near zero use the positive gap from zero to the first noncentral ordinate for this fixed K; high ordinates use the standard log T/T tail. The guard costs at most 1+2a_N on the critical line and fixes constants. Its effect on the remaining oscillation thus tends to zero as N grows. For each chosen N, the analytic remainder is o(1) after normalizing as X grows. This yields eventual positivity from the bias alone.

For the converse, the 4–5 factors have no right-of-line zeros. The guard's multiplier at a zero rho=1/2+lambda is 1+a_N−a_N 2^lambda. For any fixed Re(lambda)>0 it is nonzero once N is sufficiently large, since any root has real part log_2(1+1/a_N). If there are off-line poles but no real one, an eventual one-sided sign is impossible by Landau. If there is a real off-line zero, its unguarded residue is positive (−M_r(rho)>0 and both clock factors are positive on the real axis). At the largest such real zero the guard eventually reverses that residue. A nonnegative Laplace tail cannot have a negative residue at its real abscissa. If a nonreal pole farther right instead forces a larger abscissa, that point would be regular on the real axis, also impossible. Thus the guard detects a real exceptional zero rather than allowing it to masquerade as positive bias.

For K=Q(zeta_q), the degree-one primes are exactly p=1 mod q (each with the same multiplicity phi(q)). Dedekind zeta factors into the primitive Dirichlet L-functions belonging to the characters mod q; Euler factors at removed primes are irrelevant in the critical strip. Hence **the single progression p=1 mod q suffices** for this guarded GRH test for every character at that modulus: no character-by-character signed counting is needed to retain the zeros. Dividing multiplicities by phi(q) simply scales the read; the bias for ordinary log-p weights on that progression becomes b_r times the number of square roots of 1 mod q divided by phi(q). For q=24 this equals b_r, while for q=120 it equals b_r/2; the replay checks both. The real pole guard is deliberately retained.

This final generalization gives a criterion for arbitrary Dedekind zeta functions, not a proof of their RH from the ordinary or Dirichlet result. The transfers that work are precisely the ones where the unproved zero is still a pole of a measured quantity and cannot hide in a cancellation. The residue guard and swap-count bias make those requirements explicit.
