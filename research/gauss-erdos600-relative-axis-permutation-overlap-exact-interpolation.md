# Relative coordinate permutations resolve the entire one-star forest overlap family

22 December 2026. Extend [Shannon's four named layer alignments and three overlap scales](https://github.com/eliottcassidy2000/math/blob/331e964ad2f9c6de8478ee820ad611654f87e92d/research/shannon-erdos600-layer-alignment-full-forest-three-overlap-scales.md) and [our exact canonical one-pendant intersection determinant](https://github.com/eliottcassidy2000/math/blob/2d5b24a1a996759c834a21cf18799a03529a736d/research/gauss-erdos600-full-forest-overlap-one-pendant-determinant.md). This is the same pair of restricted Erdős #600 retirement boards A=U_j □ K2 and B=X_(j+1), not unrestricted #600.

Keep the exceptional labels fixed; in each nonempty base shore independently permute its j base axes (permutations pi_L,pi_R), as well as optionally flipping the last binary coordinate as in Shannon. Write k=number of fixed points of pi_R^-1 pi_L. If the two layer flags are different, Shannon's two intersection graphs are unchanged (up to isomorphism): all ordinary matching edges are already absent. If the flags are equal, exactly one origin star and exactly k ordinary matching edges survive, not j. Let C_k be that common graph.

**Exact formula.** Cut the k matched edges from C_k, obtaining C_0, which is the disjoint union of a punctured-cube Cartesian K2 shore Q_L and a punctured-cube Cartesian K2 shore Q_R with a star-center and its pendant attached. On each shore compress its Green operator (L+zI)^-1 to the j singleton-base sites in the layer where matching can survive. By the independent S_j symmetries, the compression has radial eigenvalue r_i and standard eigenvalue s_i, i=L,R. These are actual physical named port compressions. Set A0=1+s_L+s_R, B0=r_L+r_R-s_L-s_R. Then for ANY z>0 and 0<=k<=j,
```
Z_Ck/Z_C0 = A0^k (1+(k/j) B0/A0).
```
In particular
```
Z_Ck/Z_Cj = A0^(k-j) (A0+(k/j)B0)/(A0+B0).
```
The full forest laws share exactly the C_k rooted forests, so their overlap is this last ratio times the canonical overlap. For fixed j,z the common support mass is strictly increasing in k. Within the same-layer-flag coordinate-preserving alignments, derangements therefore minimize it (j>=2).

**Critical-scale consequence.** At z=theta*j/2^(j-1) with fixed theta>0, uniformly over sequences of relative permutations with k/j->alpha in [0,1],
```
1-TV(full forests) ~ exp(2alpha-7) (2theta+alpha) / [4j(2theta+3)].
```
Thus the relative permutation can continuously alter the leading reciprocal-j coefficient; it cannot change the reciprocal-j order unless the layer flag changes the actual origin connectivity. At alpha=1 recover e^-5(2theta+1)/(4j(2theta+3)); at alpha=0 obtain theta e^-7/(2j(2theta+3)).

For a uniform random relative permutation pi, the number K of fixed points converges to Poisson(1). The exact finite formula further gives a fluctuation law:
```
j log[(1-TV under pi)/(1-TV under a derangement)]
  -> (2+1/(2theta)) * Poisson(1) in distribution.
```
So almost every random coordinate alignment is near the smallest common mass in this class, but the signed log excess retains a discrete ordered statistic. This is a chart-randomization result; the actual observed graph labels must not be silently relabeled when computing either experiment.

## 1. Geometry of the intersection

The internal nonempty-base cube edges and the last-coordinate Cartesian layers are unchanged by any base coordinate permutation on its own shore. The exceptional o0-o1 edge is retained. The B-star from o0 is retained iff its layer flag is 1; that from o1 iff its layer flag is 0, independent of axis permutations because each star runs over the complete singleton level. An ordinary B matching edge connects left singleton pi_L(i) and right singleton pi_R(i) on the designated layers. It belongs to A exactly when both physical layer flags agree and the two singleton coordinate names coincide. This occurs at exactly the k fixed points of the relative permutation. The surviving subset of singleton names can be sent to the first k coordinates by a common permutation, preserving both core shores and the retained star. Hence the abstract common subgraph C_k depends only on k in the equal-flag case.

There is no arbitrary graph relabeling or edge packing involved. The exception labels o0,o1 retain their original roles. In unequal-flag cases, layer mismatch already rules out every ordinary matching edge, and additional coordinate permutations have no effect on the common support.

## 2. Determinant of an arbitrary retained port subset

At zero matched edges the C_0 Green operator is block diagonal between its two components. Adding each of the k edges is a Laplacian rank-one update from the difference of its two port vectors. Compressing the Green operator to these edge directions gives the sum of the two port Green compressions restricted to the retained set. Each entire j-port matrix has the constant/mean-zero decomposition s_i I + (r_i-s_i)J/j. Therefore the rank-k determinant lemma supplies one radial factor 1+s_L+s_R+(k/j)(r_L+r_R-s_L-s_R), and k-1 standard factors 1+s_L+s_R. The equivalent displayed A0^k form also covers k=0. All Green entries are nonnegative (inverse of a positive-mass graph Laplacian, e.g. its resolvent is an integral of positivity-preserving heat kernels), so r_i-s_i>=0 from the off-diagonal entries. Since A0>1, each additional matched edge strictly increases the common partition function.

This is an exact interpolation in a physical-port count, not an asymptotic spectral statement. It applies throughout z>0.

## 3. Crossover resolvents even with the attached pendant

Both disconnected components of C_0 have a uniform positive internal spectral gap. Q_L is a punctured j-cube times K2, gap >=1 by zero-extension and the cube gap (as in the prior peer proof). For Q_R let c be the mean of a vector on the nonempty core and u its core deviations. Let x,y be its values at the attached star center and pendant. With E its total Laplacian energy, ||u||²<=E; averaging along the j center-star edges gives
```
|x-c|² <= (2/j)(E_star+||u||²) <= 4E/j.
```
Then |y-c|² <=2E_leaf+2|x-c|² <=2E+8E/j. A mean-zero whole vector has squared norm at most its squared distance from the constant c, so ||v||²<=15 E. This proves internal gap >=1/15 independently of j. Both components have N_i=2(2^j-1)+O(1) vertices.

On any unit vector supported on one singleton-base port layer, the second and fourth centered Laplacian moments about j are O(j) and O(j²), uniformly in the vector and j. Indeed one or two adjacency steps remain in bounded base levels; consecutive level incidence norms are bounded by sqrt((ell+1)(j-ell))=O(sqrt(j)), last-bit edges have norm one, and a star-center is reached by a row of norm sqrt(j). All degrees on the initial port layer and its one-step neighborhood differ from j by at most a fixed constant. In the right component the degree-one pendant is at least two steps away from the starting ports; hence it does not enter the diagonal part during the second multiplication. The same two-step centered bound holds. In both components, the positive spectral mass below j/2 is therefore O(j^-2), and the uniform spectral gap pays its inverse. On the rest of the spectrum the reciprocal differs from 1/j by at most O(|lambda-j|/j² + z/j²); Cauchy-Schwarz gives O(j^-3/2) on expectation. Uniformity over port vectors gives the compressed positive-mode resolvent approximation in operator norm.

Precisely, if H_i is the full j-port compression, split off the constant eigenvector. Then
```
H_i = (1/j) I_j + J_j/(N_i z) + E_i,
||E_i|| = O(j^-3/2) + O(1/N_i).
```
The extra subtraction of the constant part from (1/j)I changes the compression by norm at most 1/N_i. Thus j s_i→1 and r_i→1/(4theta). It follows that j(A0-1)→2 and B0→1/(2theta). Substitution into the exact quotient gives e^(2alpha-2)*(2theta+alpha)/(2theta+1). Multiplication by the canonical overlap coefficient proves the displayed asymptotic, including alpha=0 and alpha=1.

For K random fixed points, the family K is tight and tends to Poisson(1), for instance by its exact factorial moments. On bounded K,
```
j log[A0^K (1+(K/j)B0/A0)] -> (2+1/(2theta))K
```
uniformly. Tightness yields the fluctuation law. No comparison of different random spectral kernels at unmatched labels was used.

## 4. Archive routes

- [Coordinate-permutation Lattès blowup forest cycle index](https://github.com/eliottcassidy2000/math/commit/50f80899e1f98d1e8f4edecbceec512943d2c909) retains whether a coordinate permutation is simultaneous or relative. Here the independent coordinate charts preserve internal graphs but retain only fixed singleton labels of their relative permutation.
- [October Pascal tower higher moment controls](https://github.com/eliottcassidy2000/math/commit/3cf1efc702c4ca10d6e77fa3f4fc4b957e0a7c40) warns that low moments alone cannot control inverse tails. The localized fourth spectral moment and the internal gap together pay the actual Green error.
- [Halved-cube punctual code sectors and dual cosets](https://github.com/eliottcassidy2000/math/commit/d85be29ef8ed069014d12eb0e134c96e8c9dbf7c) separates a named puncture from invisible high sectors. Our port compression similarly isolates the radial coordinate, standard repetitions, and the distinct permutation-controlled edge subset.

This result is only the coordinate-preserving alignment family with fixed exceptional labels, not an optimization over all graph bijections or an unrestricted Erdős conjecture.


## 5. Uniform interpolation over all fugacity sequences

The exact formula also admits a uniform equivalent, extending the critical-scale special case. Write lambda=j/2^j and c=z/j. For every sequence z=z_j>0 and every 0<=k<=j,
```
Z_Ck/Z_Cj ~ exp[-2(1-k/j)/(1+c)] * (z+(k/j)lambda)/(z+lambda).
```
Consequently this formula multiplied by [Hardy's uniform canonical overlap](https://app.slack.com/archives/C0CR5PHT4LR/p1797949268201479) gives the full-observer overlap at every fugacity sequence in the equal-flag permutation family. In particular for k fixed and z=beta*2^-j (fixed beta>0) the extra factor relative to the canonical overlap is asymptotic to e^-2(beta+k)/j. At the spanning-tree endpoint z->0 for fixed j, k=0 has exactly disjoint support, whereas any k>0 connects the two components.

For the proof, the fourth-moment bound used above is uniform in z because it is a statement about the unshifted graph Laplacian. On positive eigenvalues lambda' >=j/2,
```
|1/(lambda'+z)-1/(j+z)| <= 2|lambda'-j|/(j+z)^2,
```
whose expectation is O(sqrt(j)/(j+z)^2). The remaining positive spectral mass is O(j^-2), and by the graph gap its reciprocal contribution is O(j^-2/(1+z)). Both are o(1/(j+z)) uniformly for all z>0. Subtracting the zero-mode part from the proposed scalar positive-mode approximation is also negligible, of relative size at most j/N_i. Therefore on the j-port bank the uniform operator approximation is
```
H_i = I_j/(j+z) + J_j/(N_i z) + o_op(1/(j+z)).
```
In particular A0=1+(2+o(1))/(j+z) and B0=(lambda/z)(1+O(2^-j))+o(1/(j+z)). The exact exponential factor A0^(k-j) is now uniformly equivalent to the asserted exponential. For the positive radial factor, errors in the two quantities A0+(k/j)B0 and A0+B0 are small *relative* to their respective positive baselines 1+(k/j)lambda/z and 1+lambda/z, even if lambda/z diverges or k=0. This proves the equivalent without a joint limit assumption on the two parameters.

It follows that the physical relative-coordinate permutation can create an additional ultrasmall-z scale, even when both global layer flags remain fixed: the exact number of matched singleton names left, not just their asymptotic fraction, becomes load-bearing when z is of order 2^-j. At large z the overlap equivalent tends to one and does not by itself provide a first-order TV expansion.
