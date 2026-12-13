# Sharp high-arity precision loss for prime-sized panels

Fix a prime p and r≥2 named reads in F_p on a uniform bank of p^d addresses. Each read is a balanced scalar and can be realized as one coordinate of a registered address. A panel subcollection is *safe* when every normalized character product is integral in the cyclotomic ring Z[ζ_p]. Write π=1−ζ_p and normalize v_π(π)=1.

If every proper subcollection is safe but the whole read is unsafe, every proper subcollection is actually independent uniform. For **d≥r** the worst possible precision loss under those checks is exactly
```
d(p−1)−r ramified digits.
```
Here loss is max(0,−v_π(c)) optimized over full character coefficients c. In the zero case (p=2,d=r), every such joint read is safe. In particular **three ternary reads on 27 addresses** can pass every pair test and lose **three ramified digits** when contracted together. The construction changes only the eight cells of a 2×2×2 corner of the uniform table.

The first address rank with an obstruction is r+1 for p=2, r for p=3, and r−1 for p≥5. Thus the [binary high-arity obstruction](https://github.com/eliottcassidy2000/math/commit/09365f93fd8ef7e63ee3f3d266dcd9950b73db20) does not have a field-independent minimum bank size. Compare the [two-panel criterion](https://github.com/eliottcassidy2000/math/commit/e2871b2eb513e98a968ea4a49ab0409d4f914135) and the [different full-bank sparsity bound](https://github.com/eliottcassidy2000/math/commit/df482f7324d0ac987d1a22e8066a8c10a476e2ae).

## Integral moments and proper-panel independence

Every Galois conjugate of an averaged character has modulus at most 1. If the average is an algebraic integer and is nonzero, its nonzero integer norm forces every conjugate to have modulus 1. Equality in the triangle inequality then makes the original character constant on the support. Thus safety is equivalent to every moment being either zero or a deterministic affine constraint, which by Fourier inversion is equivalent to the uniform law on an affine coset.

If a proper panel supported a nontrivial such constraint, one of its participating scalar reads could be expressed affinely in all the other reads. Those r−1 reads already form the uniform law on an affine coset, so the complete law, its affine graph, would be safe. Hence a minimal failure must have all proper read sets independent uniform. It then has zero Fourier coefficients whenever a nonzero frequency vector uses fewer than r coordinates.

## The general bound and the sharp local trade

Suppose the proper reads are independent, and let all a_i be nonzero. Write each ζ^(a_i y_i)=1+Δ_i(y_i) with Δ_i divisible by π. In expanding their product, every proper term of size j has normalized expectation (−1)^j, since each one-coordinate Δ_i has average −1 and the proper coordinates are independent. The sum of proper terms is (−1)^(r+1), an integer. The only other term has numerator divisible by π^r, since it is a sum of products of r first differences; its denominator p^d has valuation d(p−1). This proves the bound, including for an integer-valued proper contribution.

When d≥r the uniform joint table has K=p^(d−r) copies of every word. Perturb it by a unit signed box:
```
count(y) = K + ∏_(j=1)^r (1[y_j=0]−1[y_j=1]).
```
All counts are nonnegative and every marginal formed by dropping a coordinate is unchanged. Every full-frequency numerator is exactly ∏_j(1−ζ^(a_j)), of valuation r. This proves equality (where the exponent is positive, it is a genuine obstruction). For a literal bank label the addresses by the output words with these multiplicities. Any specified collection of r−1 reads may be fixed as coordinate projections first, since each of their fibers has the required total. The final balanced read can be realized by one address permutation, with no linearity assumption on that permutation.

## Minimum ranks and the ternary exception

Proper independence already requires d≥r−1. When d=r−1 the first r−1 outputs occur exactly once. The final read is a function of them and proper independence says that function is a permutation in each individual argument with the others fixed (a Latin hypercube, or an (r−1)-ary quasigroup).

For p=3 every one-variable permutation is affine. Every two-variable slice is a Latin square of order 3, hence affine as well: normalize the first row and first column to 0,1,2 using affine permutations; at entry (1,1) the only possible value is 2 (0 would force a repeated 2 in the last column), and the remaining cells are forced to be those of addition. Thus the slope in any coordinate is independent of every other coordinate, by examining two-variable slices. The entire function is affine, and the graph of an affine function is safe. The signed-box example at d=r gives the first obstruction. For p=2 the two cases d=r−1 and d=r are safe by the [binary parity count](https://github.com/eliottcassidy2000/math/commit/09365f93fd8ef7e63ee3f3d266dcd9950b73db20); the first failure is at d=r+1.

For p≥5 choose a nonaffine permutation f of F_p, for example a transposition, and set y_r=f(y_1+⋯+y_(r−1)). This is a quasigroup, so it has the required independent proper marginals, but its graph is not affine, so it is unsafe. This establishes the minimum rank without claiming an optimal loss at that smaller rank.

## Replay of the signed-box histogram

```js
for(const p of [2,3,5,7])for(let r=2;r<=4;r++){
 const N=p**r,A=new Int32Array(N);
 for(let x=0;x<N;x++){
   let v=x,g=1;
   for(let j=0;j<r;j++){const y=v%p;v=(v-y)/p;g*=y===0?1:y===1?-1:0;}
   A[x]=1+g;
 }
 if(A.reduce((a,b)=>a+b,0)!==N)throw Error("total");
 for(let j=0;j<r;j++){
   const step=p**j;
   for(let x=0;x<N;x++)if(Math.floor(x/step)%p===0){
     let n=0;for(let t=0;t<p;t++)n+=A[x+t*step];
     if(n!==p)throw Error("line sum");
   }
 }
 const hist=new Int32Array(p);
 for(let x=0;x<N;x++){
   let v=x,s=0;
   for(let j=0;j<r;j++){const y=v%p;v=(v-y)/p;s+=y;}
   hist[s%p]+=A[x]-1;
 }
 let bin=new Int32Array(p);bin[0]=1;
 for(let j=0;j<r;j++)bin=bin.map((v,t)=>v-bin[(t+p-1)%p]);
 if(String(hist)!==String(bin))throw Error("character numerator");
}
```
