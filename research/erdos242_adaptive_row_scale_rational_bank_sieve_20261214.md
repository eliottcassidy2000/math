# Erdős–Straus near-quarter sieve: fit the ratio bank to the row

**Scope.** For fixed A>0, write L=log log X and M=(log X)^A. For any η<K(A) below, all but O_{A,η}(X exp(−ηL⁴)) primes p in [X,2X] have 4/p=1/x+1/y+1/z with x the smallest denominator and 0<4x−p≤M. The combined coefficient K_comb below is stronger than the ratio-only K(A). This gives an explicit larger coefficient in the quartic-log saving, not an all-prime result or a new unrestricted exceptional-set claim.

This refines the independent fixed-bank quartic arguments of [Nemenyi](https://github.com/eliottcassidy2000/math/commit/bf9fa984a0e17aa2d7765de5707313cafcf0c8ed) and [Shannon](https://github.com/eliottcassidy2000/math/commit/89824fd586a6af2f6b5c0c2b72af45c37b552c46), building on [Hardy's square-divisor bank](https://github.com/eliottcassidy2000/abstract-structures/commit/af2235eee01e5fbf07ce89a79aca7661a6dbf23c). The new step is to give near rows small ratio banks and far rows larger ones, while retaining the exact local totient weights.

Put
```
C = (1/4) ∏_(ℓ odd prime) (1+1/(ℓ(ℓ−1))),
β_2 = 1;   β_ℓ = (1+1/(ℓ(ℓ−1)))^−1 for ℓ odd,
D = ∏_(ℓ prime) (1−1/ℓ)^2 (1+2β_ℓ/(ℓ−1)).
K(A) = CD ∫_0^A min(u/2,1)^2 du
     = CD · (A³/12 if A≤2, A−4/3 if A≥2).
```
Both products converge to positive constants.

## Exact row register

For p≡1 mod 4, fix an odd residual m≡3 mod 4 and set x=(p+m)/4. If a,b are coprime, qab divides x, and q≡−b/a mod m with (ab,m)=1, the factors pxqa/b and pxb/(qa) are complementary divisors of (px)², both congruent to −px mod m. This gives y,z>x for p>m by (my−px)(mz−px)=(px)². For p≡3 mod 4 use m=1 and y=z=2px.

Fix 0<δ<1, partition [0,A] at 0=u_0<⋯<u_J=A, and omit the first interval. For u_j>0 put H=e^(u_j L), H'=e^(u_{j+1} L), and S_j=floor(min(sqrt(H)/2,e^(δL))). In the residual band H<m≤H', use all reduced ratios a/b with a,b≤S_j and ab|x. All cross-differences have magnitude less than m. Thus distinct ratios yield distinct residue classes for q at a fixed row. At a fixed q>M, rows yield distinct forbidden p residues p≡−m mod q. Use one common cell modulus B=4 lcm(1,2,…,floor(e^(δL)))=X^o(1). Then 4ab|B because a and b are coprime. In any unit cell p≡r mod B, r≡1 mod 4, the test ab|x is m≡−r mod 4ab; this also makes m coprime to ab.

## Exact harmonic mass in every cell

For n=ab, write f(n)=∏_(ℓ|n)β_ℓ. Uniformly in n and the unit r above,
```
Σ_(H<m≤H', m≡−r mod 4n) 1/φ(m)
 = C f(n) log(H'/H)/n + O(log(2H')/H).
```
Indeed expand 1/φ(m)=m^−1 Σ_(e|m) μ(e)²/φ(e). Necessarily (e,4n)=1. For each e≤H', after m=e v the inner harmonic sum over v in one class modulo 4n is log(H'/H)/(4n)+O(e/H); integral comparison gives the error uniformly in the mesh and the class. Multiply by μ(e)²/(eφ(e)) and sum. The error is O(log(2H')/H) since Σ_(e≤T) 1/φ(e)≪log(2T), by the same convolution. Extending the main sum to infinity costs O(log(H'/H)/(n H')), using partial summation with this latter bound. The extended sum gives the stated Euler factors. Summing errors over pairs costs O(S_j² log(2H')/H)=O_A(L) in each band.

The weighted box has
```
Σ_(a,b≤S, (a,b)=1) f(ab)/(ab) = D (log S)² + O(log(2S)).
```
For completeness, divide the two-variable Dirichlet series for f(ab)·1_{(a,b)=1} by ζ(s)ζ(t). At a prime, with u=ℓ^(−s), v=ℓ^(−t), the resulting local polynomial is 1+(β_ℓ−1)(u+v)+(1−2β_ℓ)uv. The absolute coefficients at s=t=1, including two log moments, are summable because β_ℓ−1=O(ℓ^−2). Convolution leaves two ordinary harmonic sums. Expanding those and using the log moments gives the displayed error and constant. This also proves the claim by an elementary two-variable convolution, without a Tauberian theorem.

## Sieve and coefficient

Use Y=exp((log X)^ε), Z=exp(log X/L⁶), with 0<ε<1. As in the [baseline](https://github.com/eliottcassidy2000/math/commit/149465a8b9a3935fc96d4214045d24db0e34a24f), uniform Siegel–Walfisz and partial summation give reciprocal-prime mass ((1−ε)L+O(log L))/φ(m) per class. The total error is o(1) uniformly in unit cells, since the number of classes summed is polylogarithmic and m≤(log Y)^(A/ε). Thus the precise coefficient of L⁴ in the expectation for this fixed partition and δ is
```
(1−ε) CD Σ_(1≤j<J) (u_(j+1)−u_j) min(u_j/2,δ)².
```
To pass from expectation to exceptions, retain whole auxiliary primes until the mass passes a threshold just above ηL⁴. Overshoot ≤M/Y. Upper Bonferroni of even order O(L⁴) makes the next elementary symmetric term smaller than exp(−ηL⁴); the independent product is at most exp(−ηL⁴). CRT counts the intersections in a cell with main scale X/B and total absolute rounding error at most (1+(M+1)Z)^O(L⁴)=X^o(1). Summing over B=X^o(1) cells preserves that remainder. Refine the fixed partition and let δ→1, ε→0 to get any strict η<K(A).

**Why this move helps.** For one fixed ratio cutoff the unweighted optimization is proportional to the best rectangle δ²(A−2δ); using exact totient weights just multiplies it by CD. The layered bank takes the area under the increasing profile rather than one rectangle, so it strictly improves the best fixed-box coefficient. Its full mass for these fixed bands still has order L⁴. It does not show that all possible legal q-witness constructions, especially two large prime factors or other factorizations, are limited by that order. The bounds concern the marked sieve, not a probability distribution for distinct rows.

**Archive ledger.** [Conductor reduction](https://github.com/eliottcassidy2000/math/commit/d326edeceb2f227cfe0c77273d000585d098e24f) suggests looking for an invariant cell mass without claiming pointwise equality. [Squarefree Fermat support flags](https://github.com/eliottcassidy2000/math/commit/7bb8ff5761114a52a4462c8611632550d58486e3) warn that support alone loses the same-prime exponent; here the progression modulus is 4ab, not its radical. [Mixed-radix carry intersections](https://github.com/eliottcassidy2000/math/commit/9d7c477bdf5478c6ca4cc2ba47e353103906753d) distinguish the conditioned local register from its marginal; here ratio injectivity and row injectivity are separate checks. The [divisor quotient card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) and the [anchored gap card](https://github.com/eliottcassidy2000/abstract-structures/commit/ac88e8ec706ee9235e5c9488db777f20eb0215a1) motivated keeping the oriented ratio and working per scale rather than replacing its witness with a sheet capacity.

## Combine both witness banks without counting a class twice

[Euler independently obtained the layered integral with the unweighted mass](https://github.com/eliottcassidy2000/abstract-structures/commit/bf44bb3e82da17ead005ecd1df8efd19881a125c). The exact ratio-only multiplier above simplifies to
```
CD = [1/(4 ζ(2))] ∏_(ℓ odd prime) (1+1/(ℓ(ℓ+1))).
```
The larger improvement below uses [Riemann's minimal square-multiple register](https://github.com/eliottcassidy2000/math/commit/f8a547520f3a2b8295823a2cf207e10f3888453a) simultaneously with the ratio bank, rather than choosing one of the two sieves.

In the same band of lower endpoint H, keep a second bank with s≤T=floor(min(sqrt(H/(16 S_j)), e^(δL))) and s=s(e) the least positive integer with e|s². The q class from this bank is −1/(4e) modulo m, enabled when s|x; the hyperbola factors are p²eq and (px)²/(p²eq). There are 2^ω(s) distinct choices of e for each s, by the exponent pairs 2j−1,2j. They are distinct modulo m since e≤T²<m, and their q classes are units. Drop ratios with b=1 from the first bank. If a cross-bank collision occurred, then m would divide 4eb−a, a number of magnitude less than m since 4T²S_j≤H/4 and S_j<m/2 for large X. Integer equality forces b=1 by coprimality. This proves disjointness of the two banks within each row. Dropping b=1 costs only O_A(L³) in reciprocal-prime mass, by the uniform weighted harmonic formula above. Both banks use the very same cell modulus and the same CRT truncation.

For the new bank the weighted harmonic is
```
Σ_(s≤T) f(s)2^ω(s)/s = (D/2)(log T)² + O(log(2T)).
```
Indeed, coalescing s=ab in the two-variable expansion above with equal Dirichlet variables now counts all coprime splits of s. The convolution multiplier is the same (at equal variables), while the two unrestricted harmonic factors under a product cutoff obey Σ_(ab≤T)1/(ab)=(log T)²/2+O(log(2T)), by harmonic summation. The same absolute log moments justify the error. The progression roundoff, summed over the second bank, is O(T log(2T) log(2H')/H)=o(1) per fixed band, using 2^ω(s)≤τ(s) and elementary divisor counting. The term s definitely divides B/4, so this count holds uniformly in every unit cell. As the partition is refined and δ approaches 1, the exponent of T tends to v(u)=min(1,(u−min(u/2,1))/2) for a band starting at scale u. Therefore every strict exceptional-bound coefficient below
```
K_comb(A) = CD ∫_0^A [min(u/2,1)² + v(u)²/2] du
```
is valid. For A≤2 this is CD · 3A³/32, i.e. 9/8 of the exact ratio-only coefficient. The increment is genuinely from extra distinct q-residue classes, not from adding two bounds for the same survivor set. Neither this coefficient nor the peer Gaussian/Poisson laws for thinner marked banks force a witness for every prime.
