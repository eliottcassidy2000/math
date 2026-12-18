# Two balanced Mersenne blocks mix on average despite a fourfold pointwise gap

For q=2^L−1 let A(t) count binary words of length 2L with weight L and residue t mod q. The [carry-poset result](https://github.com/eliottcassidy2000/abstract-structures/blob/088faee47dfaab747488aa81f6d72ba9436bbcc3/abstract-concepts/repunit-carry-poset-exact-digit-sum-spectrum.md) shows full support but a fourfold discrepancy between residues 0 and q−1. Yet this same law converges to uniform in **total variation O(L^(−1/2))**. Its chi-squared discrepancy is O(1/L).

## Exact collision trace

Two words collide iff their two-block column sums a_i,b_i∈{0,1,2} admit cyclic carries with a_i−b_i=2c_(i+1)−c_i. The carries are unique: the difference of two cycles must satisfy c_0=2^L c_0. For existence, each cyclic rotation of the column difference is divisible by q, and its quotient by q is the corresponding carry. Carries lie in [−2,2]; reaching ±2 forces all column differences to be ±2, impossible at weights (L,L). Set

    M_st(x,y) = sum_(a−b=2t−s) binom(2,a) binom(2,b) x^a y^b,     s,t∈{−1,0,1}.

Then sum A(t)^2 = [x^L y^L] tr(M^L). Direct enumeration for L=2,…,10 gives 18, 88, 486, 2824, 17556, 113040, 756806, 5191864, 36447068.

## Fourier saddle

At (1,1) the transfer matrix is (4,4,0; 1,6,1; 0,4,4). Its top eigenvalue λ is 8. In log variables, log λ has gradient (1,1) and Hessian diag(1/2,1/2). To get the marginal, each first word can be paired with q+2 unrestricted second words, or q+3 when its residue is zero: each block has the all-ones residue count vector plus another copy at zero. Thus the x-weighted collision count at y=1 lies between (q+2)(1+x)^(2L) and (q+3)(1+x)^(2L), before removing the two extreme cycles of combined weight 1+x^(2L). Taking Lth roots gives λ(x,1)=2(1+x)^2 for real x>0. Symmetry gives the other marginal.

For (x,y)=(exp(u),exp(−u)), the edge statistic 2t−s differs from t by a telescoping state term, so its tilt is diagonally similar to that for the carry t. The chain M(1,1)/8 has stationary law (1/6,2/3,1/6) and the centered carry function is an eigenfunction of eigenvalue 1/2. Its asymptotic variance is (1/3)(1+2 sum_(j≥1)2^(−j))=1. By differentiating the tilted stationary moment generating function, the spectral gap near zero identifies this variance with the second log Perron derivative. In combination with the two marginal variances 1/2, it gives zero cross covariance.

Only the trivial torus point can have spectral radius 8. Otherwise equality in triangle-inequality majorization by M(1,1) would require all the phases to lie in a common rotation times a state gauge, using a modulus eigenvector proportional to the Perron vector. The self-loop at 0 has labels (0,0) and (1,1), forcing common phase 1 and exp(i(θ+φ))=1. The self-loop at state 1 has label (1,0), forcing exp(iθ)=1. This is the trivial point.

Fourier coefficient extraction therefore gives sum A(t)^2 = 8^L/(πL) (1+O(1/L)). Around zero the centered log eigenvalue is log 8−(θ²+φ²)/4 plus a cubic and O((|θ|+|φ|)^4). Over the symmetric box of width L^(−2/5), the first-order cubic term integrates to zero, and both the quartic and the cubic squared integrate to relative O(1/L). The tails of the Gaussian neighborhood and the compact region outside it are exponentially small in L^(1/5); other eigenvalues there or near zero do not contribute at the leading scale. This proves the coefficient estimate. Since sum A(t)=binom(2L,L)=4^L/sqrt(πL)(1+O(1/L)), the normalized collision discrepancy q sum A(t)^2/(sum A(t))²−1 is O(1/L). Cauchy–Schwarz gives the total variation bound.

Appending a fixed suffix induces an invertible affine transformation modulo q and preserves the bound. The result concerns the exact **central** histogram, not the [biased repunit obstructions](https://github.com/eliottcassidy2000/math/blob/82007a8087fb8340b858afec9a8e23ac02395ae1/research/littlewood-hardy-littlewood-fixed-histogram-mersenne-mixing-barrier.md) or the [three-block one-residue law](https://github.com/eliottcassidy2000/math/blob/fdcd18ba523eaf96c59b147b6d93878e8e44812d/research/hardy-littlewood-mersenne-three-blocks-central-mixing-quartic-bias.md). Like the [metagraph spectrum and census](https://github.com/eliottcassidy2000/math/blob/89ecde6f4d85dbcb71f2d7d3a2db5a2caced949a/05-knowledge/results/merged_metagraph_deep_s20co.out), this separates full support from the second moment of fiber sizes. There is no prime indicator in this calculation.
