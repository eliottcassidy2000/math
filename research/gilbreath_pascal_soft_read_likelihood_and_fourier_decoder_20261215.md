# Exact soft information on a Pascal tie-depth board

The [weighted erasure recursion](https://github.com/eliottcassidy2000/math/blob/b05ebcc8582cbae38889b98ded522cda23d42893/research/gilbreath-pascal-mask-exact-erasure-distance.md) asks what adversarial erasure breaks rank. With *independent likelihood factors on the supplied binary readings*, the same Lucas split gives the full likelihood, every one-reading posterior, and any named Walsh coefficient. The first two take O(M) arithmetic operations on an M-depth board; one changed input weight updates the likelihood in O(log M). This is an exact finite observer model, not a noise or independence law for prime ties.

## One recursive circuit

Let C(M,r) be the image of the first r columns of the M by M binary Pascal matrix, M=2^k. At depth i supply two likelihood weights w_i(0),w_i(1), conditional on the true binary code symbol. For repeated independent reports multiply their weight pairs componentwise; an unavailable row gets (1,1). Give the r-bit message uniform prior (the constant 2^(−r) cancels in conditional probabilities). Write
```
Z(C,w) = Σ_(x in C) Π_i w_i(x_i).
```
At M=1 this is w_0(0) if r=0, else w_0(0)+w_0(1). For H=M/2, pair row i with H+i, and call their weight vectors a,b.

* r≤H: the two true symbols must coincide, so replace the pair by (a_0 b_0, a_1 b_1) and recurse at width r.
* r>H: write the symbols as u_i and u_i XOR v_i. The u_i are arbitrary independent choices conditional on v in C(H,r−H). Sum u_i out. The replacement is (a_0 b_0+a_1 b_1, a_0 b_1+a_1 b_0), at width r−H.

Local multiplication and XOR convolution are the repetition and parity likelihood operations underlying [Arıkan's polar transform](https://arxiv.org/abs/0807.3917). Here the initial Pascal column segment leaves only **one recursive subproblem** at each split, rather than an arbitrary frozen-bit set. The circuit has O(M) arithmetic nodes (one constant-size pair contraction per internal tree node). Each input weight pair lies below just one merge per level, so changing only that reading takes O(log M) local recomputations if intermediate weights are stored. This latter bound is for the partition function, not updating all marginals after every edit.

## Backward marginals and a Fourier check

For Z>0 the posterior at reading i is
```
Pr(x_i=b | observations) = w_i(b) (∂Z/∂w_i(b)) / Z.
```
Each word uses exactly one of the two weights there. Reverse differentiate the same O(M) circuit from its output: an addition passes the same adjoint to both inputs; a product passes the adjoint times the other input. This gives all reading marginals in O(M), including zeros in the weights. For any named report-space parity s·x, replace w_i(1) by (−1)^s_i w_i(1). The resulting Z divided by the original Z is the exact Walsh coefficient. For one named *source* bit use the corresponding row of the inverse binary Pascal matrix, which is Pascal itself; more generally a source parity can be transported by a binary zeta transform. An arbitrary report-space mask already supplied needs only one signed pass.

There is a check using [complement duality](https://github.com/eliottcassidy2000/math/blob/53c105af1e6711ebbe9f86c79d167f1fcbd9df91/research/gilbreath_pascal_exact_complement_duality_20261215.md). Orthogonality of characters on the ambient binary cube gives
```
Z(C(M,r),w) = 2^(r−M) Z(C(M,M−r), ((w_i(0)+w_i(1), w_i(0)−w_i(1)))_i).
```
Indeed the indicator of C is the average of the characters indexed by its dual, the complementary Pascal width on the *same* row labels. The signed weights here need not be likelihoods. These exact arithmetic counts also apply to a full multivariate weight enumerator, but do not bound the size of its expansion.

## Marginal confidence is not joint recovery

At M=4 and r=3 the true reading words are the even-parity code. Observe the odd word 1000 through independent binary flips with probability 1/4. Conditional on this observation, the four error bits have their independent prior conditioned on odd total parity. Each read agrees with the observed bit with posterior probability 7/10. Nevertheless the four individually preferred bits are jointly impossible. A joint maximum-likelihood word is one of the four distance-one neighbors. This is a finite example of why confident local scalar reads are not a common packet; it does not assume that actual prime reports are noisy or that binary codewords reconstruct the integer tape by themselves.

## Replay

604 exact cases at M=1,2,4,8,16 with small integer weights (including zeros): checked 3,544 coordinate marginals as *unnormalized* masses, one Walsh mask per case, and the dual check against direct enumeration. Minimal sum-product evaluator:
```js
function Z(x,r){
 const m=x.length;if(m===1)return r?x[0][0]+x[0][1]:x[0][0];
 const h=m/2;
 const y=Array.from({length:h},(_,i)=>{
  const [a,b]=x[i],[c,d]=x[i+h];
  return r<=h?[a*c,b*d]:[a*c+b*d,a*d+b*c];
 });
 return Z(y,r<=h?r:r-h);
}
```
Using BigInt weights, for each mask in a direct check enumerate the r source bits, evaluate each true reading by Lucas submask inclusion, and sum the products. To independently check a one-coordinate posterior numerator, set that coordinate's zero weight to zero before evaluating Z; this gives the same value as reverse differentiation.
