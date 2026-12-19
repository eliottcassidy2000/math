# An Eulerian carry obstruction to simultaneously minimizing seams and hiding the full grid

Combine [the minimal number of sum thresholds with all proper marginals independent](https://github.com/eliottcassidy2000/absolute-shtuka/commit/85603d3163958f3b40301342dad3508f11c7e0fc) and [the independent grid requirement](https://github.com/eliottcassidy2000/math/commit/e61598762cea6cf19ee88997fbf33b4d6c20b3eb). Let r≥3 uniforms on [0,1) have independent proper marginals. Also require their full equal-bin k^r grid to have probability k^(−r) per cell. Then for k≥2 **r−1 thresholds recover all mass exactly when k=2 and r is odd**. Outside that case at least r thresholds are required, even with unrestricted phases.

## Carry law of the unique candidate

With just r−1 thresholds, the proper-marginal theorem forces the threshold set to be 1,…,r−1 and the law to be modular: X_r=−Σ_(i<r)X_i mod 1. Write s=r−1, kX_i=B_i+U_i for i≤s, where B_i are iid uniform bin digits and U_i iid continuous uniforms independent of the bins. Then almost surely
```
B_r ≡ −Σ_(i≤s) B_i − 1 − floor(Σ_(i≤s) U_i) (mod k).
```
For example this follows by multiplying the modular constraint by k, writing the fractional part of −ΣU_i, and reading the integer part. Thus the full grid is independent iff the extra carry L=floor(Σ U_i) is uniform modulo k. Its exact probabilities are Eulerian numbers A(s,j)/s!, j=0,…,s−1, by the unit-cube slab volume formula (inclusion-exclusion on the upper bounds U_i<1). In particular the exact total-variation distance of the modular law's full k^r grid from the independent grid is
```
(1/2) Σ_(j mod k) |Σ_(h≡j mod k) A(s,h)/s! − 1/k|.
```
Indeed every conditional final-bin law is just a translated reflected copy of this residue law, and all first-bin vectors already have the correct weights.

## Why parity is the only possible uniform carry

Let A_s(z)=Σ_j A(s,j)z^j. Uniform residues modulo k would make A_s vanish at all nontrivial kth roots of unity. [Frobenius's Eulerian root theorem](https://www2.math.ethz.ch/EMIS/journals/SLC/wpapers/s69vortrag/visontai.pdf#page=9) says all its roots are simple and negative real, so k≥3 is impossible. For completeness, the usual recurrence A_(s+1)=(1+sz)A_s+z(1−z)A'_s gives this by sign alternation between consecutive negative roots, with an extra root on each outer interval (use the positive constant and leading coefficient for the ends). The only candidate root of unity is −1. The polynomial is reciprocal of degree s−1 by reflection of the cube sums (or permutation descents). All other negative roots pair with their reciprocals, so simplicity makes −1 a root iff s−1 is odd, i.e. r is odd. The modular law then actually attains both requirements with the r−1 integer thresholds.

Examples: for r=4 and k=2 the residue law is (1/3,2/3), giving TV 1/6; for r=5 and k=3 it is (2,11,11)/24, giving TV 1/4. The obstruction is not the number of cells a seam intersects; it is the carry that remains after proper-marginal rigidity. It does not determine the new threshold minimum outside the parity case, and concerns the measure model only.
