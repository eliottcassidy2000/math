# Inverse Pell dictionary for every doubled short Type II row

**Status:** Exact classification of the two-element divisor fibers behind the [universal short-window ceiling](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md). It does not find a decomposition for a general prime. It uses the atlas's [row/label overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/d9ae29c02506b5200ada915b6e40664e79323ac0/abstract-concepts/finite-rational-menu-crt-gluing.md) in the opposite direction: retain the complete collision fiber, then invert the descent rather than only bounding the number of its elements.

Fix m≥4. For row Y, put D=mY−1. Call two distinct positive divisors of Y² a collision when they agree modulo D. Write the collision as (ga,gb), a<b and gcd(a,b)=1. The ordinary collisions have (a,b)=(1,mY), with g|Y/m. There are no others before
```
Y = m(m²+1)(m²+2).
```
For fixed m, the number of rows Y≤K allowing any nonordinary collision is Θ_m(K^(1/3)). Each such row is attainable as a doubly represented short Type II row for some prime, not necessarily the same prime from row to row.

## Complete construction

Choose H≥1, squarefree d≥1 (including 1), and set M=mH. Make weights w_i=1 for even i and d for odd i, and coordinates
```
x_0=1, x_1=M,
x_(i+2)=x_i+M w_(i+1) x_(i+1) .
```
For every even i≥0 set
```
Y = H d x_i x_(i+1),
a = w_i x_i²,  b = w_(i+1) x_(i+1)².
```
The full set of collisions consists of (ga,gb) for those triples (H,d,i), with g ranging over divisors of H²d. In particular any displayed collision requires mH²d |Y. This yields a finite row query using only H²d dividing Y/m and the strictly growing recurrence.

## Proof, including no missing fibers

Start with [the weighted descent](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md). It writes the normalized factors as αs²,βt² with α,β squarefree, H=Y/(αβst), and shows the quotient q=(b−a)/(mY−1) is 1. Descent keeps M=mH, swaps α,β each step and flips the sign of the constant term. The last *positive* pair is (α,s;β,t)=(1,1;d,M), with sign + in βt²−αs²=Mαβst−1. The original sign is also +, so it is an even number of inverse steps away. Inversion swaps the weight-coordinate pairs and adds M times the weighted larger coordinate to the smaller coordinate. This is precisely the displayed recurrence and determines every collision's (H,d,i) uniquely.

Conversely, the recurrence gives
```
w_(i+1)x_(i+1)²−w_i x_i²
  = M d x_i x_(i+1)−(−1)^i .
```
It holds at i=0 and follows at the next step by expanding the square. Weighted coprimality follows from the base gcd(1,dM²)=1: a prime dividing w_(i+1)x_(i+1)² divides w_(i+1)x_(i+1), so it sees x_(i+2)≡x_i; also w_(i+2)=w_i. Thus at even i the reduced pair has difference D and indeed gives divisors of Y². With coprime a,b, scaling produces divisors of Y² exactly when g divides Y²/(ab)=H²d, as claimed. To realize the resulting residue as actual Type II witnesses, choose p congruent to −ga/Y modulo D (division here is modular); it is a unit since Y,ga are each coprime to D. Dirichlet gives primes arbitrarily large, and p>mY² makes the ordering guard automatic.

## First new row and sharp sparsity

The i=0 family has Y=mH²d and (a,b)=(1,mY), and every Y divisible by m occurs in that family by the squarefree decomposition of Y/m. At i=2,
```
Y_2 = H d M(dM²+1)(dM²+2),
(a,b) = ((dM²+1)², dM²(dM²+2)²).
```
This is strictly increasing in H,d, and Y_i increases with i. Thus the first nonordinary row uses H=d=1. At m=4 this is Y=1224, (a,b)=(289,5184), whose difference is 4895=4·1224−1. Its prime residue is p≡3739 mod 4895.

For fixed m and even i≥2, x_(j+1)≥M x_j, so Y_i≥m^{2(i−2)}Y_2 and Y_2≥m^5 H^6 d^3. Counting all triples with these necessary inequalities gives
```
∑_(even i≥2) ∑_(H≥1) K^(1/3)/(m^((5+2(i−2))/3) H²)
  = O_m(K^(1/3)).
```
For the lower bound use H=1, i=2 and squarefree d up to c_m K^(1/3). Their values of Y_2 are distinct. Squarefree integers have positive lower density, e.g. the elementary union bound ∑_(j≥2) 1/j²<1 for multiples of any j². This proves the order of the exceptional row set, not just sparse behavior in a sample.

**Independent bounded replay:** Directly bucketed the divisors of Y² modulo mY−1 for m=4,…,8, 1≤Y≤3600 and matched every pair against the inverse construction (18,000 rows, 21,205 collisions). The only nonordinary rows in that rectangle are (m,Y,a,b)=(4,1224,289,5184) and (5,3510,676,18225). The theorem uses the descent and recurrence, not the finite scan.

**Next use:** Away from Θ(K^(1/3)) rows, having two witnesses is precisely one of the simple residues p≡−g/Y with g|Y/m (and the ordering guard if p is not large). That is a much smaller, explicitly marked residue set than the collection of all rows with m|Y. One can now ask how many such double rows a near-extremizing prime can realize while avoiding a common rational chart.

## Exact asymptotic for nonordinary row–residue pairs

A row is counted once in the sparsity theorem above. Count it once *for each nonordinary doubled residue of p* instead, and write the result as N_m(K). The classification also gives the sharper asymptotic
```
N_m(K) ~ K^(1/3) log K / (3 m^(5/3)).
```
Indeed, there are τ(H²d) allowed scale factors g. They give distinct classes: any equality of two different pairs within a row would put at least three distinct divisors in one bucket. Multiplication by −1/Y transports the divisor residue to the prime residue bijectively. The recurrence has x_i≡0 mod M for odd i, establishing the divisibility used in the row query, and its first even layers give
```
Y_2 ~ H M^5 d³ as d→∞ with H fixed,
Y_4 ≥ H M^9 d^5.
```
The latter follows from x_4≥d²M⁴ and x_5≥d²M⁵. For even i≥4 also Y_i≥m^(2(i−4))Y_4. Use τ(H²d)≤τ(H²)τ(d), the elementary sum bound ∑_(d≤X)τ(d)≤X(1+log X) for X≥1, and ∑_H τ(H²)/H²<∞ (for example τ(H²)≤τ_3(H)). Summing those height inequalities gives O_m(K^(1/5) log(2K)) total pairs from i≥4. Only i=2 controls the main term.

For each fixed H write e_q=v_q(H) and c_q=(2e_q+2)/(2e_q+1), indexed by prime q. For squarefree d, τ(H²d)/τ(H²)=∏_(q|d)c_q. Its sum up to X is asymptotic to A_H X log X, where
```
A_H = ∏_q (1+c_q/q)(1−1/q)² .
```
For a direct proof, its Dirichlet series is ζ(s)² times ∏_q(1+c_q q^(−s))(1−q^(−s))². The latter has absolutely summable coefficients weighted by n^(−σ) at every σ>1/2, since c_q=2 except at finitely many primes. Convolving with the divisor summatory formula X log X+O(X) gives the asserted asymptotic: the terms with log n/n and 1/n are absolutely summable. The allowable d cutoff uses Y_2≤K, which for fixed H is asymptotic to K^(1/3)/(m^(5/3)H²). Interchanging limit and sum over H is justified by the uniform upper bound O_m(τ(H²)/H²) after division by K^(1/3) log(2K). This comes from the cruder cutoff d≤K^(1/3)/(m^(5/3)H²) and τ(H²d)≤τ(H²)τ(d). The resulting constant is
```
(1/(3 m^(5/3))) · ∑_(H≥1) τ(H²) A_H / H² .
```
The sum is exactly 1. Factor it over q; with z=1/q its local factor is
```
(1−z)² ∑_(e≥0) [(2e+1)+(2e+2)z] z^(2e)
  = (1−z)² (1+z²+2z)/(1−z²)² = 1.
```
Factorization is allowed since the baseline product A_1 converges absolutely and the positive H-series is dominated by ∑_H τ(H²)/H². This cancellation is why the pair count has no remaining sieve constant. It counts possible residues, not distinct primes and not necessarily simultaneous witnesses on different rows.

## Exact one-parameter compression and the next scale

There is a stronger way to read the local-product cancellation. Compress H,d into the single integer n=H²d. This is a bijection since d is squarefree. Set z=m²n, and define integer polynomials
```
P_0=Q_0=1,
P_(j+1)=P_j+z Q_j,
Q_(j+1)=Q_j+P_(j+1).
```
Then x_(2j)=P_j(z), x_(2j+1)=M Q_j(z). The row and its two normalized divisors are
```
Y_j(n)=mn P_j(z) Q_j(z),
a=P_j(z)²,  b=z Q_j(z)² .
```
The two affine shears have become a fixed 2×2 matrix in z: the matrix has rows (1,z) and (1,1+z) and determinant 1. No extra H-mark remains in the row. Every n has exactly τ(n) scales g at each rung. In particular the i=2 count is *exactly* the ordinary divisor summatory function at the greatest n satisfying the cubic row bound. The parameter compression explains both the unit Euler-product constant and the ordinary divisor-problem second coefficient found [independently here](https://github.com/eliottcassidy2000/math/blob/38e47b80bf9fd91f55c528358c7a241341f5f6b9/research/erdos_straus_pell_ladder_low_numerators_and_second_term_20261214.md).

This gives a further expansion, resolving the contribution of the **second nonordinary rung**. Write D(X)=∑_(n≤X)τ(n), and let B_j(K) be the real root of Y_j(B_j)=K. Each Y_j is strictly increasing on positive inputs. By the full collision classification the exact answer is ∑_(j≥1) D(B_j(K)). The polynomials P_j,Q_j are monic of degree j, so for j=1,2 we have
```
B_j(K)=X_j+O_m(1),   X_1=(K/m^5)^(1/3),   X_2=(K/m^9)^(1/5).
```
For the tail j≥3, monicity and positivity yield Y_j(n)≥m^(4j+1)n^(2j+1). Moreover Q_j≥P_j and the recurrence implies that the product P_jQ_j increases by a factor ≥z² per step. Thus Y_j(n)≥ m^(4(j−3)) m^13 n^7, and summing the upper bound D(X)≤X(1+log X) gives O_m(K^(1/7)log(2K)) for that tail. Dirichlet's elementary hyperbola estimate D(X)=X log X+(2γ−1)X+O(√X), where γ is Euler's constant, now gives
```
N_m(K)
 = X_1 log X_1 + (2γ−1)X_1
   + X_2 log X_2 + (2γ−1)X_2
   + O_m(K^(1/6)).
```
The error in the second rung is smaller than the first-rung error. Thus the K^(1/5) log K correction comes from a distinct Pell rung, not from the cubic cutoff or from uncertainty in the first rung's divisor sum.

## Four visible scales via the Gauss-circle/divisor connection

[Huxley's primary paper](https://academic.oup.com/plms/article-abstract/87/3/591/1452590) gives Dirichlet divisor exponent 131/416 up to logarithms, using a method that also treats the Gauss circle problem. Absorb the logarithms into exponent 8/25. With X_j=(K/m^(4j+1))^(1/(2j+1)) and F(X)=X log X+(2γ−1)X, the exact rung sum now gives
```
N_m(K) = F(X_1)+F(X_2)+F(X_3)+F(X_4) + O_m(K^(8/75)).
```
The first four roots differ from the corresponding X_j by O_m(1) by the fixed-rung polynomial degrees, contributing O_m(log(2K)) to the smooth terms. The largest divisor error is O_m(X_1^(8/25)) = O_m(K^(8/75)). The remaining rungs are bounded starting with degree 11 by O_m(K^(1/11)log(2K)), via the same geometric tail argument. Since 8/75<1/9, even the nonlogarithmic term of rung four lies strictly above the error. This transfers an established lattice discrepancy estimate; it does not improve that estimate. The conjectural Dirichlet divisor exponent 1/4+ε would resolve rung five by the same argument, while rung six still lies below the resulting first-rung error.
