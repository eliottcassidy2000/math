# Erdős #25: polynomial-size bodies need no overlap budget when tags are private

The [unrestricted problem](https://www.erdosproblems.com/25) asks for logarithmic density of a delayed system with distinct moduli, as in the [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/25.lean). This note gives a different restricted theorem in the [disjoint-body/private-tag model](https://github.com/eliottcassidy2000/math/commit/24077adfd237b2f5d0f90ee2d8ffdf3d495821ee). It uses the tag's size rather than charging a residue overlap.

## Result

Fix C. Let the finite body moduli D_j have disjoint prime supports, outside C; prime powers in the bodies are allowed. A rule i in body j has any divisor d_i of D_j, a private distinct prime tag r_i outside C and **all** bodies, modulus m_i=C d_i r_i, arbitrary residue and activation A_i≥m_i. If
```
D_j ≤ K r_i^B             for fixed K,B and every rule with d_i>1,
```
the natural and logarithmic density of the actual survivors both exist and equal the Haar mass of the unactivated survivors. There is **no** restriction on directional, face-local, pooled, or fractional comparable-overlap budgets.

The proof uses two ideas separately: replacing delayed activation by full-body activation has no cost in density under the polynomial condition; after that change one can condition on the whole body inside the second moment and see only independent tags. Neither step would follow just from deleting unobserved residue marks. This is not a resolution of #25.

## 1. Delaying to the full-body scale is harmless

For d_i>1 put M_i=C D_j r_i and enlarge activation to max(A_i,M_i). Leave d_i=1 rules alone; they already use only the core and their tag. We show that the discarded hits have upper natural density zero.

Fix epsilon>0 and first ignore n<epsilon X, costing at most epsilon. Every discarded hit at epsilon X≤n≤X satisfies M_i>epsilon X and r_i≤X. Each rule contributes at most X/m_i+1 hits; the sum of the extra ones is at most π(X)=o(X) by private tags. For any fixed T>1 there are only finitely many bodies having a retained divisor 2≤d_i≤T, because each such body contains a prime ≤T and body supports are disjoint. Their D_j have a finite maximum. Those rules have r_i in [cX,X] for c>0 depending only on T and epsilon, and their summed reciprocals tend to zero by Mertens' estimate.

For the other rules d_i>T, and
```
r_i ≥ (epsilon X/(C K))^(1/(B+1)).
```
Summing 1/m_i over distinct tags in this range costs at most (log(B+1)+o(1))/(C T) (and in particular O_B(1/T)). Send X to infinity, then T to infinity and epsilon to zero. This proves the delay claim and also makes the logarithmic loss zero by partial summation. No size hypothesis is needed on a body for a d_i=1 rule because it is never lifted.

For ordinary counts after the delay, we may further discard lifted rules with M_i>X/ρ, where ρ=sqrt(log X). The identical proof applies, replacing epsilon by 1/ρ in the lower bounds on r_i. For ordinary unlifted rules of modulus m_i>X/ρ, each contributes at most ρ+1 hits, and π(X)(ρ+1)=o(X). There is no trimming for the logarithmic bound.

**Alternate logarithmic hypothesis.** Without any polynomial size condition, the same logarithmic conclusion holds if
```
sum_{i : d_i>1, A_i≤X} log⁺(C D_j r_i/A_i) / m_i = o(log X).
```
Indeed the harmonic weight in the discarded interval is at most (1+log⁺(M_i/A_i))/m_i per rule, by spacing and A_i≥m_i. The additive 1/m_i terms sum to at most a constant times log log X by private prime tags.

## 2. Full-body atoms before applying the second moment

Choose a finite prefix of original rules and condition on a residue class modulo P containing the core, every full body touched by the prefix, and the prefix's tags. P stays fixed until after X tends to infinity. Keep only classes accepted by the unactivated prefix. In a remaining class assign each actual late hit (after the delay and, for ordinary counts, trimming) to one witness. Denote its normalized load by c_i, using P/X or P/H_X as multiplier for ordinary or harmonic mass. Let α be the total load and β the conditional Haar mass of the entire unactivated tail.

For an untouched body j, divide its load among **full body residues** z mod D_j, then multiply by D_j to normalize inside the atom. Each surviving witness there uses only a private tag r_i; write u_(i,z) for its scaled load and α_z for their sum. The following two bounds hold with a common K_X→1 at fixed P:
```
r_i u_(i,z) ≤ K_X,       α_z ≤ K_X.
```
For the first, assigned hits are spaced by P D_j r_i and start at n≥C D_j r_i, so the harmonic first hit after scaling costs at most P/H_X and all later hits cost at most log X/H_X. The ordinary first hit costs at most P/ρ by the trim. For α_z use the same class-count estimate with D_j instead of D_j r_i, because all assigned hits on this atom are distinct and start at least at D_j. Unlifted d_i=1 rules and rules from touched bodies get the same bounds in a single tag-only block with D=1 (their physical moduli already contain their private tag). Also α≤K_X.

On the Haar atom let Z_(j,z)=sum_i u_(i,z) r_i 1_(tag cylinder i). Different tags are independent even though all original body residues can overlap; thus the conditional mean is α_z and the conditional second moment is at most α_z²+K_X α_z ≤2K_X α_z. Average over the full body atoms to obtain a variable Z_j with mean α_j and second moment ≤2K_X α_j, supported on its own rule union. The Z_j for different untouched bodies and the tag-only block are independent, since this conditioning removed every common prime. Therefore for Z=sum_j Z_j,
```
E Z = α,     E Z² ≤ α² + 2 K_X α,     support mass ≤ β.
```
It follows that α≤3K_X β, uniformly in the number and compatibility of omission types. Average over the prefix-accepted classes, let X tend to infinity at fixed P, and then send the finite prefix to the whole family. The average β is exactly the Haar measure of the full union outside that prefix, which tends to zero by continuity. A finite activated prefix has its ordinary periodic density, so the required equality follows.

## 3. Separation from uniformly bounded pooled or comparable prices

For each j choose a body with m_j→∞ omitted-prime types plus a retained selector prime ℓ_j, with ∑1/ℓ_j<∞. For every type allow all retained residues at selector value zero and no other selector values. Instantiate each body residue with a divergent-reciprocal pool of private tags, taking every r>D_j^j. This is possible by reserving a summable-reciprocal set for all body primes and dividing the remaining primes into countably many disjoint divergent pools. Finite lower cutoffs do not spoil divergence. For instance all tag residues may be zero.

Now each directional fraction on the zero selector face is full; when omissions are single distinct primes, the coarse gcds at one type are all distinct, so the [pooled price](https://github.com/eliottcassidy2000/abstract-structures/commit/729adcea9dbd1846ffdd0b1d17357daba63b18d7) is (m_j−1)/2. Picking an all-zero representative for every type gives mutually compatible incomparable omissions, so the [fractional comparable-set criterion](https://github.com/eliottcassidy2000/math/commit/07df69e9173d456fc068dd954731178a74723df5) cannot keep every such rule with a uniform positive chance. Those obstructions persist after deleting any rules of summable reciprocal modulus. Meanwhile the present theorem applies with B=1, and the Haar survivor mass is the genuine nonzero product ∏_j(1−1/ℓ_j). The example separates certificates; it is not claimed to be inaccessible to every other density method.

The [face-local projection theorem](https://github.com/eliottcassidy2000/math/commit/756b704b9e20780bc6b7794b035a53b9182d614a) moves partway toward a full atom. Here large tags make it possible to delay a little further and use the whole atom. The arithmetic price is paid in actual early-hit mass instead of distinct overlap labels.
