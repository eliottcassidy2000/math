# Sharp shared-wheel rejoin clock for entire Pascal mask histories

The [single mixed-mask fork](https://github.com/eliottcassidy2000/abstract-structures/blob/bb0cc34f0b8d44721c9c60e53a10cda8e05d78b5/concepts/guarded-computation/gilbreath-mixed-mask-sharp-linear-rejoin-exponential-band.md) costs s/β+O(1) to rejoin in a gap band of width 2^(βi). For prescribed histories with several differing masks, the relevant integer is not the first differing index. It is the **binary diameter of the entire collection**.

Fix width eight, the original 770 prefix and its C=10,K=40, a limit λ above the minimum for that prefix, an exponent 0<β<1, and a fixed finite number r≥2 of arms. Prescribe distinct finite full/alternating words on the same interval [s,u], where s is sufficiently late. For word j, write a_(j,i)=1 for full and 0 for alternating, and set
```
V_j = Σ_(i=s..u) a_(j,i) 2^i,      D=max_j V_j−min_j V_j.
```
Use a common alternating tail after u. Among completions having marks λ2^i+O(2^(βi)), the sharp first simultaneous rejoin **at or after the last prescribed block** is
```
max(u, β^(-1) log₂ D) + O(1).
```
The lower constant is uniform when the band constant is fixed. The constructed upper constant depends only on λ, β, r and the fixed initial model, not on s,u or on the words. Distinct arms need not rejoin before the designated seam; in the construction, once any two mask histories have split, they do not share an end seam before that rejoin. All arms use one permanent bank of omitted residues. This is a synthetic admissibility result.

## The lower clock

Divide actual seam advances by 4. If w_(j,i)=1+a_(j,i), the advance is w_(j,i)E_(j,i)+(2−w_(j,i))C. At any later seam T≥u, take the difference between arms attaining max and min V. Their nominal mark contribution is λD. The actual contribution differs from it by at most a constant times Σ_(i=s..T)2^(βi), including the fillers. Thus a common end seam needs λD=O(2^(βT)), which gives the lower bound. No assumption is made about equality of marks on arms that have the same mask.

## A common wheel bank and one final alignment

Use a strict band
```
I_i = [λ2^i−(1+ε)2^(βi), λ2^i−(1−ε)2^(βi)],
```
where ε>0 is small enough that the bottom of I_i exceeds twice the top of I_(i−1). This automatically imposes the required first hit at each local seam. Enter the band with one common, even-alternating warm-up at s−1: a prefix on a train with smaller limiting mark ratio is dominated by the new band near s. Existence of the smaller ratio and legal warm-up follows from the [fixed-prefix limit and single-path interval sieve](https://github.com/eliottcassidy2000/math/blob/ce5db302adfddd27065a1993f181402d5d6fee4c/research/gilbreath-infinite-doubling-train-limit-spectrum-closed-ray.md) and the [prescribed-mask extension lemma](https://github.com/eliottcassidy2000/math/blob/e294f430ba457810a8a1a991fecf077ca5259156/research/gilbreath-infinite-extension-any-prescribed-full-alternating-schedule.md). The warm-up makes both x and x−C already visited at the common end seam x.

Protect these two addresses on every small wheel p≤8r: require stationary full marks E≡0 and even-alternating marks E≡−C mod p. They leave x,x−C unchanged as residues. Combine them with the mark progression E≡C mod K by CRT; the only primes dividing K are 2 and 5, which already divide C. In particular the ternary choice gives the correct source-letter rail. At stage i, keep a common omitted residue at all primes through 8ri+1. Newly entering primes exceed the number of old combined addresses, so always admit a hole. Larger primes cannot fill by cardinality.

For any large bank prime p>8r, one mark or its fixed translate supplies the new block on each of at most r arms. Every new address is affine in that mark, with nonzero coefficient between 1 and 8, so at most 8r residue classes are forbidden. The common mark progression is a unit step on those primes. For completeness, inclusion–exclusion with q protected large primes gives density at least (8r+1)^(−q) and interval count discrepancy at most (8r+1)^q. This follows by counting each selected tuple of forbidden residues as one CRT class with rounding error at most one. Since q=O_r(i/log i), any interval of size exp(O_r(i/log i)) with a sufficiently large constant supplies arbitrarily many legal marks, as needed here; the band width grows exponentially faster. These choices preserve one bank, not merely separate banks on the arms.

Before and through u, use one free mark per mask at each step across all arms currently using that mask. If both masks occur, choose the first mark and then the other, avoiding at most r(r−1)/2 individual equality values between opposite-mask arms that would make their new seams coincide. Same-mask arms translate by the same amount, so already separated ones stay separated. Thus the first different masks split the corresponding arms, which do not meet again by accident. After u, take a single common alternating mark per step to keep their differences constant.

At the end of u the real spread in normalized seam positions is ≤λD+O(2^(βu)). The normalized differences are divisible by K and by every parked prime: modulo K every block advances by 2C in these units, and on parked wheels its normalized advance is zero by construction. At
```
T = ceil(max(u, β^(-1) log₂ D)) + k
```
choose a bounded k large enough that the spread is less than half the width of I_T. If x_j are the normalized seams entering T, place mark M+(max_j x_j−x_j) on each alternating arm, using M in the shared subinterval for which all these marks lie inside I_T. These translates obey the same fixed CRT rail. Sift M across the entire set of new addresses, as above. Every end seam then equals max_j x_j+M+C. From there one common alternating tape maintains the bank and the limit.

## What Hamming distance alone can say

For two words with exactly h≥2 differing indices, first s and last u, the minimum possible D is
```
D_min = 2^(u−h+2)−2^s.
```
Make the last difference positive, then subtract the mandatory 2^s and the largest h−2 available lower powers. No other choice can cancel more; these signs and locations are realizable. For one mismatch D=2^s. Thus a sparse late disagreement usually fixes the clock much later than the first split. For β=1/2, first difference at s and last near 3s/2, a two-flip pair cannot rejoin before 3s−O(1). A dense carry pattern with every intervening bit flipped in the opposing direction pays only 2^s and can rejoin at 2s+O(1). The difference is an actual signed binary carry, not a rotation or a count of masks.

The comparisons are between named end seams. None of these constructions imply consecutive primes, convergence at the original Gilbreath wall, or a single integer origin valid for infinitely many wheel constraints.
