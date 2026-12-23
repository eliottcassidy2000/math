# Cycle 091 — exact Fourier inertia of finite-field overlap kernels and parity crossover

Manifest 000091 title only; pure finite harmonic analysis. Roots: [residue-degree Fourier inertia](https://github.com/eliottcassidy2000/math/commit/aa0a6a94a5b482cab816c4707b1101b6547adf81), [arithmetic CRT Gram gates](https://github.com/eliottcassidy2000/math/commit/94ae5b53f1f18b635279eae3974c58ca48bcfdec), [Gaussian-binomial orbit replay](https://github.com/eliottcassidy2000/math/commit/33792c5c47bfca2ea58bad9ce011a29cafde379d). Extends 089 beyond PSD/not-PSD to exact inertia in the field case, including binary/ternary sign inversion.

Take a<=b, q finite field size, K_s(X)=q^{-s rank X}, z=q^s>0, real s. For dual W rank k the normalized Fourier coefficient has sign IDENTICAL to P_k(z)=prod_{i=0}^{k-1}(z-q^i), with zero only when this product zero. Indeed the subspace expansion 089 gives
 hatK_s(W)=z^-a q^-bk P_k(z) *
   sum_{l=0}^{a-k} [a-k l]_q q^{-(b-k)l} prod_{i=0}^{l-1}(z/q^k-q^i).
The bracket is a polynomial with ALL coefficients strictly positive. To see this put n=a-k,t=q^{-(b-k)},x=z/q^k. Expanding prod(x-q^i) by the finite q-binomial theorem gives coefficient of x^r:
    [n r]_q t^r prod_{i=0}^{n-r-1}(1-t q^i).
Proof: use elementary symmetric coefficients (-1)^u q^{u(u-1)/2}[l u]_q, identity [n l][l r]=[n r][n-r l-r], and sum the resulting q-binomial product. Since n<=b-k, t q^i<1 at every factor, all are positive. Thus for noninteger s between j and j+1 (j>=0), exactly dual ranks k>j+1 with k-j-1 odd have negative eigenvalues. Multiplicity at rank k is prod_{i<k} (q^a-q^i)(q^b-q^i)/(q^k-q^i), by choosing image, onto map and independent rows. This is a full signed spectrum law, not just a determinant witness. CRT product of fields gives tensor-product eigenvalues, so sign parities combine exactly across places.

Large rectangular limit: take a=n,b=n+c fixed c>=0, d=n-k corank. Uniform dual rank distribution converges to
 P_d(q,c)= q^{-d(d+c)} Q_infty/(Q_d Q_(d+c)), Q_j=prod_{i=1}^j(1-q^-i).
This follows from finite rank counts after factoring powers of q; tails are dominated by constant times q^{-d(d+c)}, since Q_j bounded below by Q_infty>0. Therefore between fixed integer s thresholds, the negative eigenspace fraction tends along parity subsequences of n to one of (1+/-B(q,c))/2, where B=sum_d (-1)^d P_d. The signs of B are exact:
 B<0 ONLY for q=2,c=0; B>0 otherwise.
Indeed P_(d+1)/P_d= q^(-(2d+c+1))/[(1-q^-(d+1))(1-q^-(d+c+1))] decreases with d. Its first ratio q/[(q-1)(q^(c+1)-1)]<1 except binary square, so usual alternating-series bound gives B>0. Binary square has first ratio2 and second2/9, hence B<=P0-P1+P2=-(5/9)P0<0. This is an actual parity inversion in the Gram defect count, distinct from the earlier proper-divisor sign statistic. One extra column already crosses the wall.

Numerical illustration (truncated rapidly convergent product/sum, signs proved): even-corank fractions q2,c0 .41718493, c1 .61425070,c2 .77988085; q3,c0 .57981805,c1 .84246126,c2 .94546837; q5,c0 .76239533. At s between0 and1, negative ranks are even >=2, so the parity of n selects even or odd corank. The exact sign inversion is geometrically due to first rank-defect stratum dominating only in the binary square. Prime-power-height Fourier signs remain to analyze separately; PSD exponent set already proved at every height. No global RH/GRH claim.
