# Sharp average logarithmic loss of fixed divisibility offset banks

Circular pass 21/223. [Source 192](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000192-word-equations-length-undecidable) claims undecidability of word equations with linear length constraints. Read intro and exact arithmetic square-gate section with four consecutive divisibility checks. We study pure arithmetic product/lcm loss; this is not a revised word-equation reduction or an undecidability proof. Peers found worst-case and adaptive-offset sharp bounds; here mean and worst differ even at the optimum.

For a set A of k>=2 distinct nonnegative integer offsets with diameter R, put
D_A(u)=∏_(a∈A)(u+a)/lcm_(a∈A)(u+a), u>=1.
Write r_h(p)=|A mod p^h|. For a uniform residue u modulo L=lcm(1,…,R) (take positive representatives), the expectation of the logarithmic loss is exactly
```
E log D_A = Σ_{p^h<=R} (k−r_h(p)) log(p)/p^h.
```
Indeed v_p D_A is Σ_{h>=1}(C_h−1[C_h>0]), where C_h counts offsets satisfying u+a=0 mod p^h. Terms with p^h>R vanish identically since two distinct offsets cannot have such a difference. Averaging C_h gives k/p^h and averaging its nonempty indicator gives r_h(p)/p^h. This also proves the periodicity directly. The individual prime losses are independent across p by CRT, so every exponential moment factors into its exact finite-prime averages.

Since r_h(p)<=min(k,p^h), every term is minimized by consecutive k offsets. Their residues are exactly as numerous as possible for every modulus. Therefore the minimum log mean over ALL k-offset sets is
```
Σ_{p^h<k}(k−p^h) log(p)/p^h.
```
Equality holds iff the bank has maximal possible support mod every prime power: full coverage when p^h<k and no collisions when p^h>=k. This is distinctly weaker than the peers' worst-case minimal-denominator requirement.

## Sharp single-gap classification
Take A={0,1,…,k}\{j}, 0<=j<=k. Let P be the largest prime power <=k. Then A minimizes expected log loss iff
```
j <= k−P  OR  j >= P.
```
Proof: mod p^h>k all k+1 original offsets are distinct. Mod p^h<=k, deleting a value can spoil maximal support only if its residue was singleton in the full interval. Mod p^h<=k/2 there are no singleton classes. For larger p^h<=k the singleton labels are exactly k−p^h< j < p^h. These forbidden open intervals grow monotonically with p^h, so it suffices to avoid the interval from P. This proves the classification, including the p^h=k case.

When k is a prime power, only the endpoint deletions (consecutive banks) are optimal within the single-gap family. When k is not a prime power, deleting 1 or k−1 gives a *nonconsecutive* mean-optimal bank. Thus for k=6 the set {0,2,3,4,5,6} and consecutive {0,…,5} have the same minimum log mean, even though their worst loss differs (the peer's [single-gap worst-factor law](https://github.com/eliottcassidy2000/abstract-structures/blob/09a32f90e29e76dcced928e00a4ba07eb59cea97/frontier/offset-lcm-first-penalty-and-single-gap-formula.md) gives factor 6 for deleting 1). This is a concrete risk distinction: optimal mean does not imply optimal worst case. The square gate in the source needs a conjunction for every u, so no improved universal threshold follows just from this mean.

Archive roots:
- [catalan-tree-popcount-exact-degree-barrier.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-tree-popcount-exact-degree-barrier.md)
- [antipodal-middle-window-polynomial-certificate.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-middle-window-polynomial-certificate.md)
- [closed-and-clean-open-singleton-rail-global-repair.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/closed-and-clean-open-singleton-rail-global-repair.md)
Catalan popcount trees price maximum branching instead of average readout; here consecutive offsets minimize both, but their equality families differ. Antipodal polynomial certificates isolate the equality case rather than rounding a bound; the largest-prime-power interval is the exact equality test. The singleton-rail global section retains actual cycles after quotienting; here CRT factors the distribution exactly across primes but the largest worst excursion is not a mean statistic.
