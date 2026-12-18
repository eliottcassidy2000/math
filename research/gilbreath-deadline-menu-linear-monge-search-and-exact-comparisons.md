# Linear work per deadline count, with exact comparisons for rational masses

The [concave log-kernel proof](https://github.com/eliottcassidy2000/math/blob/2de7973c8ac235795bf67e2890980112c3d75b4b/research/gilbreath-deadline-menu-sharp-compression-and-monge-search.md) gives a monotone but triangular predecessor table and O(km log m) search. Completing the forbidden part without breaking concavity gives **O(km)** comparisons and weight evaluations. For rational masses, all comparisons, including ties, can be performed exactly with algebraic numbers, without evaluating logarithms. These bounds count arithmetic/weight calls rather than the bit costs of exact algebraic arithmetic.

## Concave completion

Write x_i=log q_i in strictly increasing order, with q_1 the forced first mass for any menu of at least two deadlines. For a layer let V_a be the previous value for feasible predecessor a. Every feasible V_a is in [1,m], since the first edge weighs 1 and positive gap weights g are in (0,1). Omit destinations that cannot be reached in this layer and predecessors that were not reachable in the previous layer. With Δ=min_i(x_(i+1)−x_i)>0, replace g below Δ by the affine function
```
g*(u) = g(Δ)+M(u−Δ),    M=(2m+2+g(Δ))/Δ.
```
Keep g on [Δ,∞). Since g(0)=0 and g is increasing and concave, M≥g′(Δ), so this extension is concave on the whole line. All valid forward entries are preserved. All entries with a≥b have u=x_b−x_a≤0 and V_a+g*(u)<0. Every reachable destination has a valid score ≥1. Thus completing the table cannot introduce a false maximum.

The completed rectangular table, rows b and columns a in increasing order, is anti-Monge for maximization by the concave-gap inequality. It is totally monotone with rightmost ties. The [Aggarwal–Klawe–Moran–Shor–Wilber row-maxima algorithm](https://research.ibm.com/publications/geometric-applications-of-a-matrix-searching-algorithm) therefore finds each whole layer in O(m) oracle calls on an implicitly evaluated matrix. It is important that the completion is concave; simply inserting an arbitrary penalty and assuming total monotonicity is unnecessary. Store predecessors for reconstruction if needed.

## No logarithms needed for rational comparisons

Within a fixed destination row, invalid candidates always lose to valid ones. Among invalid candidates the smaller index always wins: the extension loses at least MΔ>m across successive indices, which exceeds any difference of previous scores. Thus the completion need not be evaluated. Comparisons use only feasibility, index order, and actual edge scores.

Scale rational masses to positive integers A_i by a common denominator. Scaling all masses by the same positive factor leaves every weight unchanged. A valid edge score is the positive real algebraic number
```
(B−A) · (A^A/B^B)^(1/(B−A)),  A<B.
```
The first score is exactly 1. Sum and compare these real algebraic numbers in the DP; ordinary polynomial/root isolation handles strict comparisons and equality. This is not a bound on the representation size; fast oracle complexity and low bit complexity are separate claims.

## Numerical replay of the row-maxima schedule

```js
function smawk(rows,cols,better,out){
 if(!rows.length)return;
 const S=[];
 for(const c of cols){
  while(S.length&&better(rows[S.length-1],c,S.at(-1)))S.pop();
  if(S.length<rows.length)S.push(c);
 }
 smawk(rows.filter((_,i)=>i%2),S,better,out);
 const ix=new Map(S.map((c,i)=>[c,i]));
 for(let j=0;j<rows.length;j+=2){
  const r=rows[j],a=j?ix.get(out.get(rows[j-1])):0,b=j+1<rows.length?ix.get(out.get(rows[j+1])):S.length-1;
  let best=S[a];for(let i=a+1;i<=b;i++)if(better(r,S[i],best))best=S[i];
  out.set(r,best);
 }
}
function g(x){let t=x/2;return 2*Math.sinh(t)*Math.exp(-t/Math.tanh(t));}
function step(x,V,k){
 const R=Array.from({length:x.length-k},(_,i)=>i+k),C=Array.from({length:x.length-k},(_,i)=>i+k-1),out=new Map();
 const val=(b,a)=>V[a]+g(x[b]-x[a]);
 function better(b,a,a0){
   if(a<b&&a0>=b)return true;if(a>=b&&a0<b)return false;
   if(a>=b)return a<a0;
   return val(b,a)>val(b,a0)||val(b,a)===val(b,a0)&&a>a0;
 }
 smawk(R,C,better,out);
 let W=Array(x.length).fill(-Infinity);
 for(const b of R){
   const a=out.get(b);if(a>=b)throw Error("infeasible");
   W[b]=val(b,a);
   for(let j=k-1;j<b;j++)if(val(b,j)>W[b]+1e-13)throw Error([x,k,b,a,j]);
 }
 return W;
}
let seed=431;
for(let h=0;h<400;h++){
 let x=[0];for(let i=0;i<2+h%41;i++){seed=(seed*48271)%2147483647;x.push(x.at(-1)+seed/2147483647+1e-5);}
 let V=Array(x.length).fill(-Infinity);V[0]=1;
 for(let j=1;j<x.length;j++)V=step(x,V,j);
}
```

The calculation chooses a finite menu for the synthetic nested channel, not a law for actual consecutive primes.
