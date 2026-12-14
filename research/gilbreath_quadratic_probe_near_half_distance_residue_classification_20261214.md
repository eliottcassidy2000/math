# Near-half distance: exact even lengths and a high-dimensional rigidity law

The [physical odd-depth probe reduction](https://github.com/eliottcassidy2000/math/blob/b53d0d9ac0f92432d62b53110448ed0a49ead843/research/gilbreath_quadratic_apex_one_error_exact_probe_budget_20261214.md) gives a bank of N masks on F₂^m, m=d−1, q=2^m. Every nonzero displacement of the true state can produce complementary read-difference words, so the exact minimum distance is (N−B_*)/2, where B_* is the maximum absolute nontrivial Walsh coefficient of the integer multiplicity profile. The [full/adjacent bank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/27d3bd679118fe18d71be2eef2ce015e6b7f7e32/cards/marked-ray-escape/quadratic-apex-half-distance-optimal-banks.md) classifies B_*=0 or 1. Here we close the first even loss and a general high-dimension regime.

## Even N: the exact N/2−1 threshold

For even N the criterion B_*≤2 holds in precisely these residue classes:
```
q ≥ 32:  N ≡ 0,±2 (mod q).
q = 16:  N ≡ 0,±2,±6 (mod 16).
q ≤ 8:   every even N.
```
The physical odd-depth model only uses even m, but the combinatorial statement holds for the displayed q throughout. In particular at depth five the 6/16 exceptional bank does not come from modifying a full bank by just two probes: put one probe on each of the six masks on which x1 x2 + x3 x4 equals 1 in F₂. Its nontrivial Walsh coefficients have magnitude 2, because the Walsh transform of the sign of the form factors into two two-bit transforms of magnitude 2. Taking complements gives the residue −6.

Proof. Write N=lq+r with 0≤r<q. The smallest possible squared multiplicity sum is attained by l/l+1 values, yielding by Parseval
```
r(q−r) ≤ Σ_{u≠0} |f_hat(u)|² ≤ 4(q−1).
```
For q≥32, by symmetry around q/2 and even r this leaves only distances 0,2,4 from a multiple of q, since 6(q−6)>4(q−1). For q=16 it only excludes r=8 at this step. At distance 4 the unused square budget is merely 12. Any multiplicity profile not balanced between its two adjacent integers increases the sum of squares of the multiplicities by at least 2, hence the transformed sum by at least 2q. Thus the profile is forced to be uniform plus (or minus) four distinct masks. If m≥4, their affine span has dimension at most three, so some nontrivial character is constant across them and the coefficient has magnitude 4. This excludes ±4 at all q≥16. At q=8 choose four affinely independent masks; no nontrivial character is constant across them, so magnitude ≤2. The remaining classes 0,±2 use a uniform bank and up to two added or removed distinct masks, and q≤4 has no other even class. These constructions are all nonnegative at the stated positive lengths.

## Fixed absolute loss B, sufficiently high mask dimension

For an integer B≥1 suppose m≥B² and q≥4B^4. A bank with all nontrivial coefficients of absolute value at most B exists **iff**
```
dist(N,q Z) ≤ B.
```
In any such bank the deviations from the nearest uniform profile are supported on at most B² named masks. Indeed put N=lq+r with |r|=dist(N,q Z), and write z_x=f(x)−l. Parseval and the minimum sum of squares give |r|(q−|r|)≤B²(q−1), hence |r|<2B². Also
```
Σ_x z_x² ≤ B² + (r²−B²)/q < B²+1.
```
The deviations are integral, so there are at most B² nonzero ones. Their affine span has dimension less than m, so some nontrivial character is constant on the support. Its absolute coefficient equals |Σ z_x|=|r|. This proves necessity even if some sites have extra copies and others have deficits. For sufficiency, add or subtract |r| masks from the nearest full bank; triangle inequality gives the required coefficient bound, and choose distinct sites if removing.

A useful difference from Parseval alone is the affine-span step: near half distance, an apparently diffuse fractional repair is forced to be a genuine small set of physical deviations, and some complementary XOR perspective sees them all. At q=16 the six-site quadratic exception survives precisely because its deviations can already span the small mask space. Error correction is then read from the exact distance as usual: at positive distance δ it corrects floor((δ−1)/2) arbitrary wrong reports.

Three routes in the atlas: [Hadamard equality in a narrow Lucas cycle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/lucas-cycle-extremal-width.md) for support dimension rather than a sum-of-squares alone; [odd Walsh directional rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/odd-walsh-minimal-shell-rigidity.md) for recovering a compulsory marked shape at equality; and [mod-nine query budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-even-ternary-power-exact-reads-through-nine.md) for transferring a symbolic probe only after checking physical availability. This is a fixed-bank result for the physical symbolic apex experiment, not a claim that actual prime appends realize these banks.
