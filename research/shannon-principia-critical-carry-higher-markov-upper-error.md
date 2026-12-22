# Sharper rate toward the critical carry cubic constant via higher Markov

We improve [Hadamard's quantitative dilation argument](https://github.com/eliottcassidy2000/math/blob/122b212d673ed40d221488d0e17a0ea36748a84d/research/hadamard-principia-quantified-chebyshev-sign-slack.md), leaving the [sharp Chebyshev sign construction](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) and its rounding unchanged. The updated bound is
```
L_min(r) <= C_* r^3 + O(r^3 log log(r) / log(r)),
C_*=4 ln(17)/(pi^2 ln(81/64)).
```
This is for unrestricted critical carry words, not the pinned Collatz phase.

## The interpolation loss has a double factorial

Use Hadamard's notation: n=r+1, eta the dilation width, V comparable to eta^-2, and J a first-sign-change interval of length ell comparable to eta inside [0,V]. There is absolute slack on J and on [V,n^2]. Normalize p by integral |p|=1, rescale q(v)=p(v/n^2)/n^2, and use the reproduction bound ||q||_infty<=1 on [0,n^2]. A test missing the bulk slack has supremum at least 1/(2V) on [0,V].

Instead of iterating first-order Markov, use the sharp [higher Markov inequality](https://www.damtp.cam.ac.uk/user/na/people/Alexei/papers/markov.pdf) for derivative m, rescaled to the interval [0,n^2]. For degree at most n, dividing by m! gives
```
||q^(m)||/m! <= 2^m /[(2m-1)!! m!] = 4^m/(2m)!.
```
If m exceeds the degree the left side is zero as well. Consequently the Lagrange interpolation remainder on [0,V] at m nodes chosen in J is at most (4V)^m/(2m)!. Take m=ceil(B sqrt(V)) with an absolute B>e large enough. Stirling's elementary lower bound then gives a remainder exponentially small in sqrt(V), hence less than 1/(4V) for V large. This cuts the sample count from O(V) to O(sqrt(V)).

Choose each sample in the central half of a separate one of m equal bins in J, with sampled |q| at most (2m/ell) integral_J |q|. The coefficient amplification bound from Hadamard is (8eV/ell)^(m-1), obtained by multiplying the node distances and summing reciprocals of the two factorials. Since the supremum of the interpolant must be at least 1/(4V), the small chart contributes slack at least
```
c ell/(8Vm) * (8eV/ell)^(-(m-1))
 >= exp[-K eta^-1 log(1/eta)]
```
for fixed positive constants. This is uniform in the polynomial and all sufficiently large scaled grids satisfying V<n^2 and n^-2=o(eta).

Take eta=A log log r/log r with A sufficiently large, making the slack at least r^-1/4. Every approximation and edge loss from the sqrt(r)-wide averaging construction is O(r^-1/2), and the exact quotient rounding is exponentially cheaper. The physical grid length expands by O(eta r^3), proving the stated rate. There is no matching second-order asymptotic.

## Archive bridges

- [Ferrers logarithmic targeting](../05-knowledge/results/shannon_ferrers_logarithmic_exact_design_and_fractional_matching_20261210.md) suggests reducing the number of samples that physically spend resolution, not just lowering their weights.
- [Fixed-mask rotation and circular queues](../05-knowledge/results/shannon_domino_rotation_fixed_mask_depth_and_queue_20261210.md) distinguishes a depth budget after grouping from blindly charging all microsteps, as here for derivatives.
- [Marked Moore grid permutation banks](../05-knowledge/results/moore_marked_grid_primitive_permutation_bank_20261210.md) suggests retaining exact incidence of marked positions while using a global transport bound; here the separated nodes are maintained even as the width shrinks.
