# Exactly which diagonal banks cancel the top angular denominator?

The [marked switch test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/34618ed00516d6cf9ad1f8c54a58f60a50167b22/notes/scalar-angular-marked-switch-depth-and-integral-cost.md) shows one or two named changes cannot lower their denominator on a balanced rank-two chart. Here is the complete first cancellation test. Let B=(Z/p^b)^2, p odd, X have row weights and tame weight j, Y reciprocal with k=p−1−j. For an arbitrary integral diagonal bank w, its conjugate is p^(1−2b) X diag(w) Y. Its denominator costs at most b digits. It costs **at most b−1 digits** exactly when the following independent conditions hold modulo p.

* At order p, the weights are constant on all p+1 projective marks.
* At every depth d≥2, in every fiber of P_d→P_(d−1), the child weights have zero moments of all degrees 0,…,k in an affine child coordinate. The condition is independent of affine coordinate choice.

In particular the least number of nonzero weights mod p that can cancel the leading denominator is p+1 at depth one and k+2=p+1−j at any specified higher depth. There is no cancellation between different depths. The test concerns the first denominator digit, not a classification of completely integral banks.

## Proof

Every term at port depth d needs a left read of depth a≥b−d+1. Its row weights contribute p^(a+d−2); after removing the common p^(b−1), only a=b−d+1 remains modulo p. Thus each fixed left read depth isolates exactly one port depth. Its angular factor at that depth depends only on the root projective direction modulo p.

At d≥2, take a right read of full depth b. Its angular pairing with a port at depth d is visible only in the parent fiber that is perpendicular to the right read modulo p^(d−1). This selects a unique parent. As the right branch runs over its children, the right angular values in that fiber are (t−x)^k, up to a common nonzero factor, with t the port digit and x the perpendicular branch digit. Pick a left read that is nonzero on the root direction; it is the same nonzero scalar throughout that fiber. Hence the row and column test is equivalent to vanishing of Σ_t w_t(t−x)^k for every x. This is exactly vanishing of all moments through k, since k<p. Any right read of smaller depth is constant across each fiber, including zero where it misses, so adds nothing once the zeroth moment vanishes. Vandermonde gives distance k+2, attained on any k+2 distinct children by its one-dimensional kernel.

At d=1 only right depth b is relevant. The two angular tests are powers j and k of arbitrary linear forms in the same port direction; their products span all homogeneous forms of degree j+k=p−1 by polarization. Evaluation on P¹ has rank p, by univariate interpolation on the p finite points. Constant weights are in the kernel: after using the section (1,t) and (0,1), the sum of every homogeneous monomial is zero (the term t^(p−1) contributes −1 on the finite chart and +1 at infinity). Switching a section multiplies the product by u^(p−1)=1. There is therefore just the constant relation, of support p+1 when nonzero. This completes the test in named coordinates.

This is an exact scalar denominator calculation, not a construction of the projective Lean lift.

## Exact replay

The direct normalized matrix has constraint ranks 11, 35, 29, 17, 47, 23 in the six cases below, in agreement with the independent fiber count.

```js
const pow=(x,k,p)=>{let r=1;while(k--)r=r*x%p;return r;};
const rank=(M,p)=>{let k=0;for(let j=0;j<M[0].length;j++){let i=M.findIndex((r,i)=>i>=k&&r[j]!==0);if(i<0)continue;[M[i],M[k]]=[M[k],M[i]];const f=pow(M[k][j],p-2,p);for(let z=k+1;z<M.length;z++)if(M[z][j]){const q=M[z][j]*f%p;for(let t=j;t<M[z].length;t++)M[z][t]=(M[z][t]-q*M[k][t]+p*p)%p;}k++;}return k;};
for(const [p,b,j] of [[3,2,1],[3,3,1],[5,2,1],[5,2,3],[7,2,2],[7,2,5]]){
const P=p**b,V=[];
for(let d=1;d<=b;d++){const q=p**d;for(let x=0;x<q;x++)V.push([d,P/q,P/q*x]);for(let x=0;x<q;x+=p)V.push([d,P/q*x,P/q]);}
const eta=(x,y,k)=>{const d=((x[1]*y[2]-x[2]*y[1])%P+P)%P;return d%(P/p)===0?pow(d/(P/p),k,p):0;};
const k=p-1-j;
const M=V.flatMap(x=>V.map(y=>V.map(z=>x[0]+z[0]===b+1?eta(x,z,j)*eta(z,y,k)%p:0)));
const obs=rank(M,p),exp=p+(k+1)*(V.length-(p+1))/p;
if(obs!==exp)throw Error("wrong");
console.log([p,b,j,V.length,obs]);}
```
