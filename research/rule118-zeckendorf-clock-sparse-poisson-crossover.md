# The Rule 118 seam clock crosses to equidistribution at the square-root scale

The [interior fixed-density theorem](https://github.com/eliottcassidy2000/math/blob/36fdd159ac73d857f0a304358d64e75412a68045/research/hadamard-rule118-fixed-density-clock-equidistribution.md) finds a robust Fourier gap at positive densities. The [explicit local code](https://github.com/eliottcassidy2000/math/blob/580cb840571ad1bb95945fab0938b592ee073508/research/hadamard-rule118-golden-seam-explicit-zeckendorf-factor.md) identifies the sparse transition and fixes a one-unit convention in the run count: a run B^j followed by A contributes 1+floor(j/2) advances, not 1+ceil(j/2), because an odd final B is already paired with that A as BA. The corrected tilted series is (1+z)/(1-w z²). The same strict triangle inequality still proves the interior theorem.

Let a=N-2k>0 be the number of A tiles, k the number of B tiles. Marking an A and forgetting the mark afterward gives uniform weak compositions (j_1,...,j_a) of k for statistics invariant under rotation. Write W for advances, S=W-a. Then
```
S = sum_i floor(j_i/2),
P(S=s) = binom(a,k-2s) binom(a+s-1,s) / binom(a+k-1,k).
```
Indeed k-2s of the j_i are odd, and the floor-halves sum to s; choose the parity vector and an independent weak composition of s. Invalid binomial coefficients are zero.

## Sparse endpoint, including the crossover

When a grows and k/sqrt(a) tends to a finite c>=0, S converges in total variation to Poisson(c²). For k²/a -> 0, no part contains two B with probability tending to one, either directly from the formula for P(S=0) or by a union bound on j_i>=2. For c>0, the probability at zero is
```
binom(a,k)/binom(a+k-1,k)
 = product_(i=0)^(k-1) (a-i)/(a+i) -> exp(-c²).
```
The probability ratio at fixed s to that at zero tends to c^(2s)/s!: the ratio of the first binomials is asymptotic to (k/a)^(2s), and the second is asymptotic to a^s/s!. Pointwise convergence to a probability mass function gives total variation convergence. Thus the three closure frequencies in that window are the Poisson residues shifted by a, not a priori flat.

When k=o(a) but k²/a tends to infinity, the three residues are asymptotically uniform, with error O(exp(-c_0 k²/a)) for one absolute c_0>0 once k/a is small enough. For a nontrivial cube root w take r=k/(a+k) in the Cauchy coefficient integral of F_w=(1+z)/(1-w z²). The nonnegative series weights 1,z,z² have phases 1,exp(i theta),w exp(2i theta). Comparing squared modulus with the squared sum of all moduli shows a loss at least a constant times r sin²(theta/2)+r² for small r: for theta near zero the second-order phase is separated by w, and away from zero the first-order term suffices. Hence the power a gives damping exp(-c_1 a r²) exp(-c_1 a r sin²(theta/2)). Integrating the second factor costs O(1/sqrt(k)), which cancels the same factor in the Stirling estimate of the ordinary binomial coefficient at the saddle r. Fourier inversion proves the claim without a spurious sqrt(k) loss. The scale sqrt(a) is therefore the actual onset of clock mixing in the dilute regime.

## The other endpoint with a fixed positive number of A tiles

For fixed a>=1 and k tending to infinity along a fixed parity, the parity vector of the j_i tends to the uniform vector conditioned on its number of ones having parity k. For any admissible fixed vector, its number of floor-half compositions is asymptotic to (k/2)^(a-1)/(a-1)! independently of the vector. Thus the limiting winding is a+(k-O)/2 modulo 3, with O distributed as Binomial(a,1/2) conditional on O=k mod 2, and the expression interpreted along fixed k mod 6. For a=0 use the separate two-parser condition of the local code; no fictitious monomer mark is available. These are equilibrium seam statements, not the Rule 30 center or the basin of Rule 118.
