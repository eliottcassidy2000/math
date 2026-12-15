# Exact mean read cost for several bilinear digits with a shared shore

In [the shared-shore model](https://github.com/eliottcassidy2000/math/blob/10bac524f86a855515f2f2280ade641c147e1902/research/nemenyi_joint_bilinear_apex_shared_shore_noisy_leaf_capacity.md), x and y_1,…,y_m are r-bit vectors and the output is (x·y_1,…,x·y_m). Queries may be arbitrary adaptive XORs; no lies are allowed in this note. The known worst-case cost is r+m. For independent uniform inputs and m≥2, the **exact mean** is
```
r + m(1 − 2^(−r)).
```
Read x, stop if it is zero, otherwise request the m coordinates. No strategy that interleaves the shores does better on average. This concerns the supplied model, not the distribution of prime-window apices.

## A leaf-by-leaf lower bound

A nonempty constant-output leaf is a coset a+U. Let its projection onto x be x_0+D, where dim D=d. Every direction of U with zero x component has each y component orthogonal to D by the simultaneous polar-form equations. It must also be orthogonal to x_0, since varying it at the base point must preserve the output. Thus:
- If x_0+D excludes zero, the leaf direction has dimension at most d+m(r−d−1). The leaf costs at least r+m+(m−1)d reads, at least the direct strategy's r+m on every point in the leaf.
- If the projection contains zero, the output must be zero and the direction has dimension at most d+m(r−d). The leaf costs at least r+(m−1)d. Exactly a fraction 2^(−d) of its uniform points have x=0, since the affine projection fibers have equal size. The direct strategy averaged on this leaf costs r+m(1−2^(−d)), at most the leaf bound: for d=1 this uses m≥2, for d≥2 use (m−1)d≥m.

Summing over leaves proves the optimum. For uniform x and m≥3 the inequalities are strict whenever d>0, so every mean-optimal tree also identifies x at each leaf and has the same stopping profile: r reads on x=0 and r+m on every other input. For m=2 the lower bound permits equality at d=1; the proof does not assume a classification of all optimal trees.

More generally take x with a full-support prior P and take Y uniform independent conditional on x. On a leaf the law of x is P restricted to the projected affine space. The same proof works if max_(v≠0) P(v)≤(m−1)P(0). Only the projection {0,v} can need this condition; d≥2 still satisfies the bound without it. The exact mean under this sufficient condition is r+m(1−P(0)).

## Sharp scalar bias threshold

For r=1 write p=P(x=1), 0<p<1, and let a=2^(−m). The exact mean for any p is
```
min { 1+mp, (1−p)(3−3a)+p(m+1−a) }.
```
The second policy reads Y until the first 1; if none occurs it stops with zero, otherwise reads x and finishes reading Y only when x=1. Its mean is strictly smaller than x-first exactly when the odds p/(1−p) exceed 2^(m+1)−3.

For optimality, if no leaf mixes x=0 and x=1, every x=0 input costs at least one query, and every x=1 input costs at least m+1 because its full board (x,Y) is then determined. If a mixed leaf exists it must contain (1,0), so there is only one. At x=0 the projected restrictions along this leaf are m independent Y constraints: an informative query with dependent restriction on x=0 either repeats an equation or separates the two x values on that branch, impossible if both must reach the leaf. The mixed leaf consists of exactly two points, with one on each shore. Conditional on x=0, the probability of first deviating at query i is 2^(−i). On the deviating branch there are still x=1 inputs, all with nonzero output, hence each x=0 point costs at least i+1. Following all m restrictions costs m. Conditional on x=1, all points except the zero Y cost at least m+1, and the remaining point costs m. Summing gives exactly the second lower bound. The policy above attains both conditional bounds simultaneously.

The exact weighted replay permits arbitrary XORs at each state and verifies both sides of the scalar thresholds, along with several vector-shore cases. The expectation qualification is analogous to, but separate from, the [tournament seam precision means](https://github.com/eliottcassidy2000/math/blob/c7c22fd55d1c3e1f6426ae5a9d02ded349d09fcf/research/tournament_five_label_uniform_average_precision_placement.md).

```js
function p(x){let b=0;for(;x;x&=x-1)b^=1;return b}
function run(r,m,X){
 const n=(m+1)*r,S=(1<<r)-1,N=1<<n, F=[], W=[], Q=[];
 for(let a=0;a<N;a++){let v=0;for(let j=0;j<m;j++)v|=p((a&S)&(a>>((j+1)*r)&S))<<j;F.push(v);W.push(X[a&S]);}
 for(let a=1;a<N;a++){let w=0n;for(let b=0;b<N;b++)if(p(a&b))w|=1n<<BigInt(b);Q.push(w);}
 const A=(1n<<BigInt(N))-1n,M=new Map();
 function val(K){
  if(M.has(K))return M.get(K);let same=true,f=-1,w=0;
  for(let i=0;i<N;i++)if(K>>BigInt(i)&1n){w+=W[i];if(f===-1)f=F[i];else if(f!==F[i])same=false;}
  if(same)return 0;let b=Infinity;
  for(let q of Q){let T=K&q;if(T&&T!==K)b=Math.min(b,w+val(T)+val(K^T));}
  M.set(K,b);return b;
 }
 const measure=X.reduce((a,b)=>a+b,0),scale=2**(m*r);
 const best=val(A),direct=scale*(r*measure+m*(measure-X[0]));
 const scalarMixed=r===1?X[0]*(3*scale-3)+X[1]*((m+1)*scale-1):Infinity;
 const target=Math.min(direct,scalarMixed);
 if(best!==target)throw Error([r,m,X,best,target]);
 return {r,m,X,best,den:scale*measure,states:M.size};
}
console.log([run(1,2,[1,1]),run(1,3,[1,1]),run(2,2,[1,1,1,1]),run(1,3,[1,2]),run(2,2,[3,1,2,3]),run(1,2,[1,5]),run(1,2,[1,6]),run(1,3,[1,13]),run(1,3,[1,14])]);
```
