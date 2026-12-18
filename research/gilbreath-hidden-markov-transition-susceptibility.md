# All marked transition posteriors and susceptibility in the same scan

The [hidden-state forward/backward scan](https://github.com/eliottcassidy2000/math/blob/44b1a9c423d93215d3820a6c418f57645950a8ec/research/gilbreath-hidden-markov-backward-queue-posterior-and-exact-sampling.md) recovers individual mark posteriors. The [forward affine queue](https://github.com/eliottcassidy2000/math/blob/bcce542a479aaa704d5b249cfa67d55b964d5e96/research/gilbreath-hidden-markov-last-mark-affine-queue.md) alone gives all time-labelled hidden transition posteriors and a simultaneous directional derivative for each, with the same O(N k³) arithmetic scale.

Fix the parity windows and unroll the forward queue. Its control flow depends only on the windows and positions, never on transition weights. Use the division-free affine implementation even when a factor is zero. The safe mass Z is a polynomial evaluated by an O(N k³) addition/multiplication circuit, with Z=sum of products of the initial weight and one labelled transition weight per site. Reverse the arithmetic operations (at a multiplication c=ab propagate the adjoint at c multiplied by b and a respectively; at addition copy it to the parents). This takes the same arithmetic bound and O(N k³) storage with a scalar tape; sharing is allowed, so sum adjoints from all uses.

Index entries by e=(i,x,y,b), where b distinguishes inner from extreme. Let w_e be that entry. Then for Z>0 the exact conditional probability that the path uses e is
```
p_e = w_e · (∂Z/∂w_e) / Z.
```
This reads the incoming and outgoing hidden states together, with the actual time and mark intact. Each entry appears at most once in a history. In particular at w_e=0 the posterior is zero but ∂Z/∂w_e need not be: it measures the safe mass gained per unit weight if that missing transition is restored. There is no divide-by-zero at a missing edge.

For any attached real costs c_e, evaluate the very same forward and reverse circuits over dual numbers, at w_e(1+ε c_e) with ε²=0. Put C(path)=Σ_e c_e 1_e(path). The epsilon coefficient of Z divided by Z is the conditional mean of C. The epsilon coefficient of the posterior vector p is exactly Cov(1_e,C | safe) for every marked transition simultaneously, because the first-order product for a path is 1+ε C(path), and quotient differentiation subtracts the product of the means. Thus one scan gives a covariance-matrix-times-vector product, not a claim to materialize the full quadratic-size matrix. For example c_e can flag all inner marks, or only marks in a specified shell; the output identifies which transitions gain or lose posterior mass under that tilt. The contracted scalar Σ_e c_e Cov(1_e,C) is Var(C), again without pairwise scans.

The synthetic model and fixed-parity assumption are unchanged. This is a sensitivity calculation, not a conditional law for real prime gaps.
