# Sharp positivity on the fixed Grassmannian, not the entire subspace lattice

Circular pass 36, directory 000198. Source abstract only; independent finite geometry inspired by Gauss's full-lattice Gram positivity theorem.

Let Gr(k,n) be all k-subspaces of F_q^n, r=min(k,n-k). For α>=1, the kernel K(U,V)=α^dim(U∩V)-1 is positive semidefinite on this single equal-rank layer exactly when
```
α ∈ {1,q,q²,...,q^(r-2)} ∪ [q^(r-1),∞), r>=2.
```
For r<=1 it is PSD for every α>=1. In particular restricting to a fixed-rank leaf does NOT repair arbitrary entropy exponents. Raw linear intersection dimension is PSD iff r<=1.

Proof. First suppose k<=n/2. The Gaussian binomial expansion
```
α^d-1 = sum_{j=1}^d [d choose j]_q A_j,
A_j=prod_{i=0}^{j-1}(α-q^i)
```
follows inductively from [d+1 choose j]_q=q^j[d choose j]_q+[d choose j-1]_q and A_(j+1)+q^j A_j=α A_j. On Gr(k,n), the kernel [dim intersection choose j]_q is the Gram of the incidence to j-subspaces, thus PSD. All A_j>=0 through k for precisely the displayed α set; this proves sufficiency.

For necessity, let α lie in (q^i,q^(i+1)) with 0<=i<k-1. Put s=i+2, so A_s<0. Restrict to k-subspaces containing a fixed (k-s)-space inside a (k+s)-space; the quotient is Gr(s,2s), existing since n>=k+s. Let Z_j be its incidence matrix into j-subspaces. The number of s-spaces strictly exceeds that of (s-1)-spaces, by the Gaussian ratio (q^(s+1)-1)/(q^s-1)>1. Hence there is a nonzero real vector v in ker Z_(s-1)^T. All lower Z_j^T v vanish too: summing incidences via (s-1)-spaces counts each containing s-space the same positive number of times, so zero at (s-1) implies zero at j. The j=0 case says sum v=0. The restricted kernel is α^(k-s)(α^dim(U'∩V')-1) plus a constant. Every lower Gram and the constant vanish on v, while the top incidence Z_s is identity. The quadratic form is therefore α^(k-s) A_s ||v||²<0. This is a concrete finite equal-rank witness.

If k>n/2, orthogonal complement gives dim(U∩V)=2k-n+dim(U^perp∩V^perp). The kernel on complements is α^(2k-n) times the lower-rank kernel plus a nonnegative constant kernel. This preserves sufficiency; the zero-sum witnesses preserve necessity. The r<=1 case follows directly since the reduced rank-one kernel is a nonnegative diagonal and a nonnegative constant (rank zero only a constant).

For f(d)=d, on the reduced Gr(2,4) witness the expansion is [d choose1]_q−(q−1)[d choose2]_q, so v as above has negative form −(q−1)||v||². Pad a common (k−2)-space and use complements as needed. When r<=1 the linear kernel is constant plus a nonnegative diagonal. This proves the raw entropy assertion.

**Exact smallest nontrivial layer inertia.** On Gr(2,n), n>=4, let L=[n choose1]_q, P=[n choose2]_q and D=[n−1 choose1]_q. The linear kernel is Z_1 Z_1^T−(q−1)I. The 1-space incidence Gram Z_1^T Z_1=(D−1)I+J (two distinct lines span a unique plane), hence eigenvalues are D+L−q once, D−q repeated L−1, and 1−q repeated P−L. At q=2,n=4 there are 15 positive and 20 negative directions on the 35-dimensional plane bank. Thus the 15/35 geometry has an exact inertia, not simply a failure of one determinant.

Archive: affine weighted mandatory centers (support restriction), Gaussian rank trace inversion (nonlinear read can retain ranks), binary Grassmann precision reversals (same fixed layer can change sign with the retained register). Gauss's full-lattice criterion extends to the fixed-rank leaf with the sharp finite threshold; it requires no comparison across dimensions at all. This is a local Gram theorem, not an absolute-shtuka construction.
