# The first wild determinant can hide on exactly a finite divisor ideal

The [sharp p=23 split witness](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b847f9fb5db2b79f101df31326e857393adf3375/sources/project11-fully-split-wild-determinant-minimum-at-twenty-three.md) has 415 nonzero roots. In the return determinant, its first difference from the zero witness, divided by the wild power of p and reduced mod p, is a nonzero multiple of y^p−y. Fix such a pair at any prime p where it is available. Putting the same return on h cyclic shores replaces y by x^h in the [formal one-step determinant](https://github.com/eliottcassidy2000/math/blob/5d0f89de30584fb09481b687c12574a9f3133921/research/project11-unmarked-tournament-determinant-precision-and-point-probe-repair.md). We classify when *every* numerical read of that particular pair over an unramified extension is still blind at the first wild precision. The formal coefficient read continues to distinguish the pair.

## Exact blind degrees

Write R_f=(p^f−1)/(p−1). All point queries at unramified degree f are blind **iff R_f divides h**. In the residue field this says every hth power is in F_p. The nonzero powered images are a cyclic subgroup of F_(p^f)^*, so they lie in F_p^* exactly when p^f−1 divides h(p−1). Zero never contributes a distinguishing point. The reduction suffices because the determinant difference has precisely the single marked coefficient digit under consideration.

Here is the exact inverse problem. Let S be a finite collection of positive degrees. The family S is realizable as the **entire** blind extension menu iff it contains 1 and is closed under taking divisors. Its least positive cyclic length is
```
L_p(S) = lcm_{f∈S} R_f = product_{d∈S, d>1} Φ_d(p).
```
If requiring at least three shores and L_p(S)<3, multiply by a large enough power of p; no R_f is divisible by p. This last remark guarantees realizability, not minimality among h≥3 when L_p(S)<3.

Necessity follows from R_d|R_f when d|f, and from R_f growing without bound. For the product identity and for exactness, use a prime-by-prime chain. For odd ℓ≠p, the cyclotomic factors Φ_d(p) divisible by ℓ have indices r,rℓ,rℓ²,…, where r=ord_ℓ(p) (r=1 allowed). At r the valuation is v_ℓ(p^r−1), and the later terms have valuation one. These assertions follow by applying the lifting-the-exponent identity to v_ℓ(p^n−1) and subtracting the smaller divisor contributions. For ℓ=2 with p odd the corresponding indices are 1,2,4,…, with the first two valuations v₂(p−1),v₂(p+1) and later ones equal to one. For ℓ=p the chain is empty. Remove index 1 when passing to R_f.

For a divisor-closed S the indices from each chain lying in S form an initial segment. Its last member realizes the entire ℓ-valuation of the chain product in a single R_f. That proves the lcm identity. Conversely if f>1 lies outside S, pick any prime ℓ dividing Φ_f(p) (Φ_f(p)>1). No index at or above f on that ℓ-chain can lie in S, because it would be a multiple of f. Therefore v_ℓ(L_p(S)) is strictly less than v_ℓ(R_f). No further degree is blind at the minimal length. This chain argument works even where a primitive divisor is unavailable, such as p=2,f=6; it does not require exceptions to a Zsigmondy call in the algorithm.

## Exact prefix cost and a common-length obstruction

To hide every extension through F the least length is the product Φ₂(p)⋯Φ_F(p). In particular p=23 first distinguishes at degree two when h=3. To stay blind through degree two or degree three needs respectively **24** or **13,272** shores. On the [24-root unramified cubic witness at 23](https://github.com/eliottcassidy2000/absolute-shtuka/blob/03bf49d15ef564f1ad644aa0ca9df81ec512e813/sources/project11-first-wild-unramified-minimum-cubic-frobenius.md), h=3 detects already at degree two, while h=13,272 first detects at degree four. In both cases the same roots split first at degree three. The second h is not divisible by Φ₄(23)=530. As F grows with p fixed,
```
log L_p({1,…,F}) = (3/π²) (log p) F² + O_p(F log F).
```
Indeed log Φ_d(p)=φ(d)log p+O(1), from Möbius inversion and the uniformly bounded sum of |log(1−p^(−j))|. The elementary summation of φ by Möbius inversion gives Σ_{d≤F}φ(d)=3F²/π²+O(F log F). Thus the longest hide-all-prefix that any h≤H can buy has asymptotic (π/√3)√(log_p H). Individual very large degrees need not be in an initial prefix.

At several primes with one common h, let L be the lcm of the requested L_p(S_p). All requested blind menus are simultaneously attainable **iff** R_(p,f) does not divide L for every f outside the prescribed S_p. If some does, it remains blind at every multiple of L; otherwise h=L works. The test is finite because R_(p,f)>L cannot divide L. This is a real compatibility constraint: making degree two blind at p=61 requires a factor 62 in h, whose factor 31 makes degree three blind at p=5 regardless of whether p=5's degree two is blind (at h=62 it is not). This example concerns the polynomial contrasts at those primes when available, not a claim that one constructed split product realizes all the local contrasts.

## Relation to the fixed-product census

Changing h does not change the 415-root witness or the cost hidden at a blind place, only the evaluation address. The ancestor [finite-log flow](https://github.com/eliottcassidy2000/absolute-shtuka/blob/acca50f8943be88d454c1869c688e7e2beb38031/sources/project11-split-wild-finite-log-hole-flow.md) prices roots; this result prices whole extension degrees after a collision has been produced. It is an exact instance of the [marked cycle-root distinction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-cycle-observations), and neither result supplies the terminal auxiliary witness.

Integer replay: for p=2,3,5,7,23, enumerate the 252 divisor-closed subsets of {1,…,12} containing 1, compute the cyclotomic factors recursively from p^d−1, and compare the displayed product with the lcm of R_f and each resulting blind test up through f=12. All 1,260 menus agree.
