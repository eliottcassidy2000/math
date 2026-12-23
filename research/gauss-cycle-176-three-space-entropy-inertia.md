# Exact same-rank entropy signs for 3-dimensional charts
Cycle 191/223; manifest 000176 (Lovasz–Schrijver length; title only). Independent finite geometry.

Let A be 3-spaces-by-lines incidence and B 3-spaces-by-planes. Let C be planes-by-lines incidence. Set N_j=[n choose j]_q and D=[n−2 choose1]_q. For n≥5:
B^TB=CC^T+(D−q−1)I, because two planes in one 3-space meet in a line; C^TC=([n−1 choose1]_q−1)I+J; and BC=(q+1)A. Hence B and C have full column rank and range A⊂range B. The entropy matrix H(U,W)=dim(U∩W) equals
AA^T−(q−1)BB^T+(q−1)(q²−1)I,
checked at intersection dimensions 0,1,2,3 by the Gaussian binomial counts. Decompose into constants, range A orthogonal to constants, range B orthogonal to range A, and ker B^T.

On the third sector the eigenvalue is (q−1)(q²+q−D), negative since D≥q²+q+1. Its multiplicity is N_2−N_1. On the fourth sector eigenvalue (q−1)(q²−1)>0 with multiplicity N_3−N_2. For the second sector A^TA has eigenvalue a=[n−1 choose2]_q−D=qD(D−1)/(q+1), whereas B^TB has b=(q+1)(D−1) on range C orthogonal to constants (using [n−1 choose1]_q=1+qD). Thus H has eigenvalue
(D−1)(qD/(q+1)−(q²−1))+(q−1)(q²−1)>0.
The constant eigenvalue is positive by positive diagonal and nonnegative entries. Consequently inertia is exactly (N_3−N_2+N_1, N_2−N_1,0), listed positive,negative,zero. For n=4 any distinct 3-spaces meet in dimension2, so H=I+2J is positive; n=3 trivial. First failure at n=5, precisely one ambient rank later than for 2-spaces. At q=2,n=5 N_3=N_2=155,N_1=31, so inertia (31,124,0). At n=6 N_3=1395,N_2=651,N_1=63, giving (807,588,0).

Archive: rank-three Ferrers tariff 1640486fff180daad42f068ba241b80dce7c08a7; Pollock rank-two/rank-three autocorrelation f9979e96cfe15ed7b382a4950b3b15583e83b9f3; tame Gaussian binomial seams d4211785cf2b40e1250a2f242e9d486b3781acb2. The peer's exact spectral decimation distinguishes old modes and fresh modes; the incidence filtration does likewise, with sign reversal in the intermediate sector alone.
