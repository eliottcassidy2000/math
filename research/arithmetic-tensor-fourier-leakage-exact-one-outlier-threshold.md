# Exact leakage threshold at every integer mass: one outlier is extremal

Extend [Euler's exact orbit budget](https://github.com/eliottcassidy2000/math/blob/6e569f722ff968a484c3a13ec46a07c4707b390c/research/arithmetic-tensor-fourier-leakage-exact-orbit-budget.md) and [the positive-defect concentration theorem](https://github.com/eliottcassidy2000/math/blob/044b3473e0e9ab9b147f541a23bc83e7b2cae7aa/research/arithmetic-tensor-fourier-leakage-integral-concentration.md). Let G be a finite abelian group, S the good characters, and E a nonnegative integral measure of total mass m≥2. Define
    L(E) = −Σ_{χ∈S} log |Ê(χ)/m|.
Zero Fourier coefficient gives +∞. Let H be the intersection of kernels of all characters in Frobenius orbits with no missing comparison; differences of any feasible defect must lie in H (Euler's orbit budget). We allow any support contained in a coset of H. If H={0}, concentration is already compulsory. Otherwise:

**Theorem.** The exact minimum total leakage among all nonconcentrated E of mass m is attained by E=(m−1)[0]+[d] for some d∈H∖{0}. In particular it is
    min_{0≠d∈H} −Σ_{χ∈S} log |(m−1+χ(d))/m|.
This works for every m and every set S, not necessarily character-symmetric. Combined with the exact finite-orbit budget it is the sharp *total* formal norm-register threshold on the specified missing comparisons. It does not say one chosen d minimizes the leakage separately on each orbit.

## Mass five and higher, and four distinct atoms
For any measure define w(d)=Σ_{χ∈S}(1−Re χ(d)), and w*=min_{d∈H∖{0}}w(d). If w*=0 the claimed two-point measure gives zero and is trivially optimal. Otherwise write positive site masses n_x. Let P=Σ_{x<y}n_x n_y. If there are ≥3 occupied sites, P≥2m−3. The inequality −log t≥(1−t²)/2 and the two-sample expansion give
    L(E) ≥ P w*/m².
For the one-outlier measure at a distance minimizing w, each squared-modulus deficiency is tχ=2(m−1)(1−Reχ(d))/m² ≤ M=4(m−1)/m². Since −log(1−t)/t is increasing,
    L((m−1)[0]+[d]) ≤ ((m−1)/m²) K(M) w*, 
    K(M)=−log(1−M)/M.
For m≥5, M decreases and K(M)≤K(16/25)<7/4≤(2m−3)/(m−1). (For the strict numeric inequality log(25/9)<28/25, use the first four terms of the positive exponential series.) Thus no ≥3-site measure can beat the best one-outlier measure. A two-site measure with weights k,m−k has pointwise cost monotonically increasing with k(m−k), so k=1 or m−1 is optimal. This also handles m=4 with four occupied sites: P=6, K(3/4)=log4/(3/4)<2=P/(m−1).

## Four mass with pattern (2,1,1)
For any character denote its values at the doubled atom and two singles by u,v,w on the unit circle. Put x=|u+v|/2,y=|u+w|/2, in [0,1]. Triangle inequality gives |2u+v+w|≤2(x+y), while |3u+v|²=4(1+3x²), |3u+w|²=4(1+3y²).
Since x+y≤1+xy and 
    (1+xy)^4 ≤ (1+3xy)^2 ≤ (1+3x²)(1+3y²),
we obtain |2u+v+w|⁴ ≤ |3u+v|² |3u+w|². After normalization by four, negative logarithms show the cost of this defect is at least the average of the two one-outlier measures based on the doubled atom and either single. Summing over S preserves the inequality, so one of those two measures wins. Both differences belong to H.

## Three mass with three distinct atoms
For any character write a=Re(u vbar), b=Re(u wbar), c=Re(v wbar), s=a+b+c, t=abc, where u,v,w are the three unit values. Their real unit-vector Gram matrix has determinant zero, giving a²+b²+c²=1+2t. Now
    (5+4a)(5+4b)(5+4c) − (3+2s)^3
      = 58+46s+4s²−8s³−16t
      ≥ (3−s)(8s²+20s+14) ≥ 0.
Here t≤1, s≤3, and the quadratic has negative discriminant. The left compares the product of the squared norms of the three choices of 2+1 pair to the cube of the squared norm of u+v+w. After normalization and logarithms, the cost of three distinct atoms is at least the average of the three pair measures. Summing again gives one fixed pair winning simultaneously in total cost. For m=2 there is no other split pattern.

These cases exhaust all positive integral masses. The exact threshold is therefore a **single marked difference** even though the competing integral defect could have arbitrarily many atoms. This is not true for unrestricted independently normalized local chart objects: the proof uses one E and common character values throughout.
