# Same difference interval, different information dimensions

The [zero fibres from the three block orders](https://github.com/eliottcassidy2000/math/commit/b197038cb52f2c210e62c67cda80469054ff5b56) have signed digit sets {±1,±3,±7}, {±3,±7} and {±7} in base eight. [Their difference supports](https://github.com/eliottcassidy2000/math/commit/4c8dd671a6ac5d91aa3e0a0a7f22c86db16bfb1e) can agree as intervals. The natural uniform digit measures still differ sharply: the **difference measures** of the first two are singular, with strictly separated dimensions.

Shift and divide the individual signed digits to obtain A={0,2,3,4,5,7} and B={0,2,5,7}. Let X and X' have independent uniform digits in the same set, and let ν be the law of X−X'. Bounds for their Hausdorff measure dimensions (infimum of the Hausdorff dimension of a full-measure set) are
```
A: 0.99433 < dim ν < 0.99852
B: 0.88521 < dim ν < 0.98482 .
```
These strict intervals follow from eight-entry entropy computations below. The corresponding supports have the same full interval by the cited result. The measures can thus distinguish the orders when the limiting difference supports cannot.

## Exact entropy brackets with a one-bit carry

Let D_i be the difference of the corresponding iid input digits and put W_n=Σ_(i=1)^n 8^(n−i)D_i. Write p_n for the law of W_n modulo 8^n. The only carry from the infinite tail is −1 or 0 with equal probabilities by symmetry and nonatomicity; it is independent of the block. Put q_n(j)=(p_n(j)+p_n(j+1))/2, indices cyclic. If h is the output entropy rate of the base-eight digits of the difference modulo one, then for every n
```
H(p_n)/n ≤ h ≤ H(q_n)/n,    H(q_n)−H(p_n) ≤ log 2.
```
Indeed the first n output digits have distribution q_n; conditioned on all future raw digit differences, their entropy is H(p_n), since that conditioning fixes the carry. The future *output* is determined by those future raw differences, so conditioning only on future output cannot lower entropy below H(p_n). Applying the entropy chain rule from back to front in n-blocks proves the lower bound, and subadditivity gives the upper. The entropy gain from forgetting a binary carry is at most log 2. Integer convolution modulo 8^n computes p_n, so these give certified arbitrarily sharp brackets.

The output process is a stationary ergodic factor of the Bernoulli digit shift. By the [Shannon–McMillan–Breiman theorem](https://doi.org/10.1214/aoms/1177706898), almost all output n-cylinders have log mass asymptotic to −nh. This implies Hausdorff measure dimension h/log 8: use the typical cylinders for the upper bound; for the lower restrict to sets where the upper mass bound holds uniformly at fine enough scales and replace any interval by at most two comparable octadic cylinders. Passing from the real difference to modulo one splits it into two translated pieces, so the dimension is unchanged.

For n=1 the unnormalized p counts for A are (6,4,4,5,4,5,4,4), divided by 36; for B they are (4,1,2,3,0,3,2,1), divided by 16. Neighbor averaging as above supplies the upper bounds. For {0,7} the real difference digits −7,0,7 have probabilities 1/4,1/2,1/4 and separated cylinders; the dimension there is exactly 1/2. These are measures on supplied-driver fractals, not a prime-gap claim.
