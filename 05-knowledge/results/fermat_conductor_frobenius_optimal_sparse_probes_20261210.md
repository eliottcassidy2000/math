# Optimal arithmetic Frobenius probes for saturated conductor windows

Fermat, Session 124, 2026-12-10. [Session 123](https://github.com/eliottcassidy2000/math/blob/43c0641e1338ee5166f5297970b8a1998f0691a5/05-knowledge/results/fermat_actual_habiro_finite_local_conductor_density_20261210.md) varied the saturated conductor and held a finite bank of places fixed. Here we reverse the roles. For an n-dimensional arithmetic window spanned by distinct saturated conductors, one can choose unramified Frobenius probes with optimal worst-case distance, avoiding every saturated conductor prime. A single arbitrarily sparse bank also detects the entire countable arithmetic conductor span at the sharp asymptotic frequency. These are arithmetic detectors, not constructed local comparison maps on the actual Habiro chart.

## 1. Any finite row is realizable away from all conductors

Fix an odd p, set k=F_p, and enumerate the primes q_i with v_p(q_i−1)=1. Pick each χ_i as a nonzero degree-p conductor character. The first n characters are independent by their distinct ramification. Their joint extension L_n/Q is abelian with Galois group k^n, via the χ_i. It is linearly disjoint from Q(ζ_p), by the coprime degrees. Pick any b∈(Z/p)^× with b≠1. For every v∈k^n the primes ℓ with
```
 (χ_1(Frob_ℓ),…,χ_n(Frob_ℓ))=v,     ℓ≡b mod p
```
have density 1/((p−1)p^n) by [Chebotarev](https://math.mit.edu/classes/18.785/2018fa/LectureNotes28.pdf). Indeed this is a specified element of the product Galois group. In particular new primes satisfying any such row can be chosen above arbitrary lower bounds. The congruence ℓ≡b mod p ensures ℓ is not any saturated conductor, including any future one.

## 2. Optimal finite error and erasure resistance

For a bank of h probes, the reading on a coefficient vector x∈k^n is the vector (v_j·x)_(j≤h). Its least distance is the minimum number of nonzero readings on a nonzero x, because differences of candidate vectors give the same linear code. Put N=(p^n−1)/(p−1). One can take a bank of h=mN distinct primes with any fixed b≠1 and use every projective row direction exactly m times. Then every nonzero x is detected m p^(n−1) times: precisely p^(n−1) of the N projective rows are outside its orthogonal hyperplane. This is a replicated simplex code realized by actual rational primes.

The minimum distance of any h-row bank is at most floor(h p^(n−1)/N). Average the weight over the N projective nonzero x; each nonzero row contributes p^(n−1), and a zero row contributes nothing. Thus the displayed bank attains the bound at h=mN. It uniquely recovers any character with e erroneous and f erased readings whenever 2e+f<m p^(n−1). Conversely if that inequality fails, take two codewords at the minimum distance and erase up to f of their differing positions; split the remaining differences between the two error allowances. The same observed word can then have come from either.

At h=mN, equality forces the projective row multiplicities to be uniform. Equality in the average first forces no zero rows and equal weight for all projective x. Let A be the square indicator matrix with entries 1 when x·v≠0 for projective x and v. For n≥2 the rows have squared norm p^(n−1), and distinct rows have inner product (p−1)p^(n−2), by counting the simultaneous nonzero values of two independent linear forms. Thus AA^t is a positive multiple of the identity plus a constant all-ones matrix, so A is invertible over Q. The only multiplicity vector giving these equal weights is the constant one. For n=1 there is just one projective row direction.

For p=3, n=2, choose the saturated conductors 7 and 13, normalizing their characters by discrete logs to bases 3 mod 7 and 2 mod 13, reduced mod 3. The primes 2,5,11,29, all 2 mod 3, give rows (2,1),(2,0),(1,1),(0,1). They realize all four row directions and have distance three.

## 3. One sparse detector for the full arithmetic span

Index probes by j≥1. Choose an increasing prime ℓ_j as above whose first j readings are the first j base-p digits of j, in order from least significant, allowing leading zeros. Impose any prescribed increasing lower bounds; for example ℓ_j>2^(2^j) makes the bank a zero-density set of rational primes. For every fixed n and j≥n the first n readings then depend on j modulo p^n and cycle through all of k^n. Every nonzero finitely supported linear combination of conductor characters is consequently detected at limiting frequency 1−1/p in the ordered bank. Deleting any set of probe indices of upper density less than 1−1/p leaves a nonzero reading for every nonzero character, in fact infinitely many.

The uniform detection frequency 1−1/p cannot be improved even if only a liminf is required. If every nonzero finite conductor combination had liminf frequency at least δ, fix n and average over the finitely many projective x in the first n-dimensional window. The same finite averaging bound forces δ≤p^(n−1)/N. Let n→∞. No quantitative prime-in-short-interval estimate, actual analytic comparison, or claim about the Habiro exponent enters this sparse construction.
