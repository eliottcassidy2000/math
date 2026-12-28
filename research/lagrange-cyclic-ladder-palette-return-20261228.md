# Cyclic ladders distinguish the palette return dimension

Fix r>=1 and let the nonzero edge increments be the 2r signed coordinate vectors S={±e_1,...,±e_r}. On the named cyclic ladder C_n × K_2, choose each of the 3n marked edge increments independently uniformly from S, with reversal negating it. Let g_r be the probability that the increments are differences of a vertex potential in Z^r. This is the signed-coordinate compatibility factor from the [palette neutral-mark law](https://github.com/eliottcassidy2000/each-problem/commit/5dbe1429813fb030091021e8f257c013b31cbd44), conditional on all marked labels being nonzero. For odd n this probability is zero. For even n tending to infinity with r fixed,

    g_r(C_n × K_2) ~ 2 (3r/(4 pi n))^(r/2) ((6r-3)/(2r)^3)^n.

Thus changing from one signed direction to two changes both the base (3/8 to 9/64) and the return penalty (n^-1/2 to n^-1).

## Exact transfer

Name the oriented rung increments v_i in S and the top steps a_i in S. Once these are known the bottom step is a_i+v_(i+1)-v_i. The square faces close exactly when those bottom steps belong to S. The full potential exists exactly when the top steps also sum to zero, which then forces the bottom sum to zero. This counts every assignment once; no division by the number of cyclic rotations is needed on a named ladder.

Use commuting Laurent variables x and the 2r-square matrix M with

    M_vv = sum_{a in S} x^a,
    M_v,-v = x^v,
    M_vw = x^v + x^(-w) otherwise.

Indeed when v=w every top step is legal; when w=-v only a=v is legal; otherwise a=v or a=-w are the two choices. The compatible assignment count is the constant term of tr(M(x)^n). For r=1 the eigenvalues are x+x^(-1)+1 and x+x^(-1)-1, so the count at even n reduces to twice the central trinomial coefficient. Direct integer convolution gives counts 38 and 1444 on C4 × K2 for r=1,2; at n=6 the counts are 282 and 79524.

## Return asymptotic

Let J be all ones and Q the antipodal permutation on S. At x=1, M=2J+(2r-2)I-Q has constant row sum lambda=6r-3. It is strictly positive. For a real log variable t in coordinate j write s_v=v_j. The corresponding first derivative D of M is skew-symmetric: away from the diagonal it has entries s_v-s_w, except on the opposite pairs, where the value is s_v. Thus D1=(2r-1)s, and M(1)s=(2r-1)s. The first derivative of lambda is zero. By symmetry the row-averaged second derivative is lambda/r (the total squared step length is one). The eigenvector derivative term is

    -2(2r-1)^2 [ (s dot s)/(2r) ] / (lambda-(2r-1))
      = -(2r-1)/r.

Consequently the Hessian of log lambda at zero is [2/(3r)] I, using sign and coordinate symmetry for the mixed derivatives.

On the Fourier torus, spectral radius is bounded by lambda using entrywise absolute values. Equality forces all diagonal monomials to align: the Perron bound applied to an eigenvector achieves equality on every row, and its absolute vector must be constant. In particular all phases e^(±i theta_j) must be equal; the only two points are zero and the all-pi point. At the latter the entire matrix is the negative of M(1). Fourier inversion and the two Gaussian saddles therefore give a factor two at even n and the stated return penalty. The complement has exponentially smaller spectral radius by compactness, and locally all non-Perron modes are smaller as well. Odd n gives zero directly from the parity of the top rim. Dividing by (2r)^(3n) gives the probability. This concerns the compatibility factor, not the outer sample-size exponent of the tournament neutral-mark law.
