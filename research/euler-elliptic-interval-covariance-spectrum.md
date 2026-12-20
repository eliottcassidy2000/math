# Exact Fourier spectrum of the interval code and its rooted cycle gap

Use the uniform sign words on all cyclic intervals of lengths m−1,m,m+1 on a 2m-cycle, m≥2, as in [the diamond-center separation](https://github.com/eliottcassidy2000/math/blob/0ffb6f41616d2c8163f9b30f74073d538db241d5/research/gauss-elliptic-glued-cycles-detect-diamond-centers.md). Their covariance M is circulant. Its eigenvalues indexed by Fourier frequency j=0,…,2m−1 are exactly

    λ_j = 4/(3m)                                      if j is even,
    λ_j = (2/m) csc²(π j/(2m)) − 4/(3m)               if j is odd.

Indeed at nonzero frequency the Fourier coefficient of a sign interval is twice the geometric sum over its ones. Using an orthonormal Fourier basis, its squared magnitude at length l is (2/m) sin²(πjl/(2m))/sin²(πj/(2m)). Average over the three lengths. For even j≠0 the middle numerator vanishes and the two outer numerators equal sin²(πj/(2m)); for odd j the three numerators are cos²(πj/(2m)),1,cos²(πj/(2m)). At j=0 the total signs are −2,0,2, giving the same even-frequency value.

The vector w formed by subtracting the two middle extensions of a shorter interval has entries ±2 on one antipodal pair and zero elsewhere. Its spectral mass is exactly 8/m at each odd frequency and zero at each even frequency. Consequently the middle-versus-outer gap of YᵀM^kY is not just bounded below: it equals

    Δ_k = (2/m) Σ_(j odd) λ_j^k − 2(4/(3m))^k.

All loop and glued-loop moment formulas can now be evaluated from one explicit m-term sum. For m≥3 the largest odd eigenvalue occurs exactly at j=1,2m−1 and is strictly above the even eigenvalue. Thus for fixed m≥3 and k→∞ the root-type gap is asymptotic to (4/m) λ_1^k. For m=2 the two odd frequencies already exhaust the odd sector and the exact formula applies directly. This is a metric property of the interval code and transfers by signed isometry to the elliptic corner; it does not identify the marked arithmetic operations.
