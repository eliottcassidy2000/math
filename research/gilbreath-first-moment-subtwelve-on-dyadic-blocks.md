# The affine Gilbreath first moment is strictly below 12 on arbitrarily large dyadic blocks

Assume RH, as in the [short-band reduction](https://github.com/eliottcassidy2000/math/blob/96dbe2ec84bace832e2155c6f14514b3ea0c7ef9/research/gilbreath-affine-phase-first-moment-short-band-tail.md). Write M_X for the normalized first absolute moment on X≤L≤2X, L≡3 mod 8, and B_X for its normalized medium-band read. Then

```
liminf_(X→∞) M_X ≤ 4 + 4 sqrt(3.40) = 11.37563556…
```

More locally, for every large X at least one of the three adjacent dyadic blocks partitioning [X/8,X] has M at most 4+4 sqrt(3.40·8/7)+o(1) < 11.885+o(1). This rules out sustained saturation across those blocks, not limsup saturation on a sparse sequence. It is a bound for the affine phase statistic, not a proof of Gilbreath.

## 1. The sieve estimate is a prefix estimate, uniform in the small shift

Use [Lichtman, *Primes in arithmetic progressions to large moduli, and Goldbach beyond the square-root barrier*](https://arxiv.org/abs/2309.08522), Proposition 7.1 with the α=1 parameters in (7.14). This is the upper bound for the sifted set of absolute differences |p−a|, not just the specialization to the Goldbach count in Theorem 1.2. For even 0<d≤(log X)^2 take a=−d and the prefix endpoint Y=X+O((log X)^2). A prime p+d in this set survives the sieve unless p+d≤Y^ρ; those exceptions contribute O(Y^ρ), uniformly. The resulting upper bound for the number of prime pairs p,p+d with p≤Y is

```
(3.40+o(1)) · 2 Γ(d) Y / (log Y)^2,
```

where Γ is the odd-prime factor of the pair singular series in the short-band note. The α=1 distribution calculation in the proof uses the uniform range |a|<Y^(1+ε) (Theorem 1.7 and its linear-sieve implementation in §6), not the fixed-residue corollary. The α=1 choices in §7.3 give a numerical factor below 3.40. The shift enters the dimension-one density by omitting primes dividing 2d, as in the earlier pair sieve; its prime divisors are all below any fixed positive-power cutoff used in the switching integrals. The local product normalizations are uniform here by Mertens with these omitted primes, or by the divisor expansion in the short-band note. The use of the α=1 bound has deliberate slack: it does not require transferring the fixed-shift twin-prime record to growing shifts.

## 2. Average the square before restoring the mod-8 phase

Freeze the band endpoints and normalization at X. Put ℓ=log X, b=(log ℓ)/ℓ, and let a_s=log((s+1)/(s−3)) on its even-offset band and zero elsewhere. Then B_X(L)=(4b)^−1 Σ_s a_s 1_(L+s prime). The β_s=a_s/(4b) sum to (ℓ/2)(1+o(1)); their maximum is O(1/log ℓ). On all odd starts up to X, for distinct even s,t the pair count is at most the prefix bound of §1, because L+s≤X+ℓ². Dividing by the number of odd starts, it gives an upper pair probability (3.40+o(1))·4Γ(s−t)/ℓ². The diagonal sum is o(1) by the one-prime prefix bound and max β_s. The same divisor expansion as in the short-band note makes the normalized weighted Γ-average 1+o(1). Thus the all-odd prefix average of B_X² is at most 3.40+o(1).

For any fixed even h, the zero-extended weight sequence has ℓ¹ translation error O_h(a_at_left_endpoint), by monotonicity. Consequently |B_X(L+h)−B_X(L)|=O_h(1/log ℓ) uniformly in L. Translate the other three odd classes by h∈{0,2,4,6} to match 3 mod 8. The endpoints cost O(ℓ²/X) in the second moment since B_X=O(ℓ). Each class separately has bounded second moment by nonnegativity and the all-odd bound. Cauchy–Schwarz now shows that all four second moments differ by o(1). In particular the frozen prefix second moment on 3 mod 8 is at most 3.40+o(1). This uses no arithmetic progression refinement of the sieve and does not assert any uniform estimate for individual mod-8 prime-pair counts.

## 3. Extract a genuinely improved dyadic block

For fixed J, the J blocks with bases Y_j=X/2^j, j=1,...,J, occupy an asymptotic fraction 1−2^(−J) of the prefix in the selected phase. Nonnegativity yields at least one block where the frozen second moment is at most 3.40/(1−2^(−J))+o(1). On each of these finitely many blocks, replacing B_X by its native B_(Y_j) changes the normalized second moment by o(1). Indeed the lower band endpoint moves O_J(1) offsets of weight O(1/log ℓ), the upper one O_J(ℓ) offsets of weight O(1/(ℓ log ℓ)), and the normalization changes by a factor 1+o(1). Use the resulting uniform additive o(1) estimate for the endpoint edits, multiplicative 1+o(1) for the normalization, and the bounded block second moment (its prefix mass is bounded below for fixed J).

By the short-band reduction, E B_Y=1+o(1) and
```
M_Y = 8+8 E(B_Y−2)_+ + o(1)
    = 4+4 E|B_Y−2| + o(1)
    ≤ 4+4 sqrt(E B_Y²) + o(1).
```
The scalar inequality is optimal with just mean one and second moment K≤4: the law supported at 2−√K and 2+√K with mean one attains equality for 1≤K≤4. Use J=3 for the finite-block result; let J grow *after* taking the liminf for the stated constant.

**Remaining distinction.** Subtracting two upper sieve bounds on prefixes does not give an upper bound on their difference. Improving the original limsup 12 uniformly on every dyadic block requires a localized shifted-prime sieve on [X,2X], or another positive weighted pair deficit there. The phase transfer in §2 would also apply to that localized estimate, provided it controls the whole odd-start block.
