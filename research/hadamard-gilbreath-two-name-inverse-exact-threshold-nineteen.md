# The two-star inverse optimum starts at exactly 19 names, uniformly in p

The [global two-name inverse norm](https://github.com/eliottcassidy2000/math/blob/fc9ef6c57b65caf73b23bff9be874c5ff9dfb025/research/hadamard-gilbreath-two-name-panels-exact-global-even-depth-stars.md) is
```
H/p²,    H=n²−(1+2p)n+2p+p²,
```
for **every n≥19 and every 0<p<1**. Nineteen is the sharp uniform starting point: at n=18 and p<8−√62 the displayed value can be beaten. The attaining two-star construction is unchanged. What improves is the exact lower-bound argument.

Assume all scaled inverse rows cost strictly less than H. For a bridge whose tree side contains the missing singleton r, orient the bridge incidence row α to have +1 at its endpoint on the tree side. Let a,b count entries of the same and opposite signs as α_r, and let c count its zeros. In particular c≥3 because the cycle is on the other side. Substituting the exact row formula gives, when r is not the tree-side endpoint,
```
2n² − (2+4p)n + 2b(n−a−3) − 2c + 4p+2p² + J,
```
where J=−4 if α_r=−1 and J=2 if α_r=+1. If r is the endpoint, α_r=+1 and one adds −2(b+c)+2p−2 to that expression. These formulas follow by using the empty coefficient's sign α_r, the singleton coefficient (n−2−p)(α_i−α_r)+e_r−e_i and the pair sum a²+b²+c(a+b)−a−b−1. The endpoint expression is at least 2n²−10n: if b>0 then n−a=b+c≥4, and if b=0 its corresponding term vanishes. The other expression is at least 2n²−8n−4. Both exceed H for n≥19. Thus r is on the cycle.

A positive nonincident cycle edge costs H+(b−1)(b−2+c). On any odd cycle of length ≥5 one such edge exists and b≥2, contradiction. So the root cycle is a triangle. On its sole negative edge, strict inequality forces b≤3 and c≤5. If r has no attached tree, each other vertex of the root component disagrees with the root on exactly one of the two positive incident edges, since the other two triangle vertices have opposite relative signs on those two edges. Each can have at most five disagreements. Thus n≤1+10+c≤16 and this case is impossible.

There is at least one child at r. The negative edge already counts two opposite-sign cycle vertices, so b=3 and there is exactly one odd-depth vertex in the tree of r. This is its single child; all other vertices of that tree are leaves at depth two. The other two triangle vertices may themselves have leaves but no further descendants, since a second-generation vertex there would be a fourth disagreement on the negative edge. Write u,v for those two leaf counts and t for the depth-two leaf count at r. Then c≤1. From the positive incident formulas, u,v≤3, and if c=1 both are at most two. Therefore t≥n−10. The root-to-child bridge exceeds H by at least
```
n²−21n+52+16p−p² > 0  (n≥19),
```
using its exact cost 4n−8−2p+t(2n−6−2p). This contradiction establishes the lower bound.

**Sharpness of the threshold.** At n=18 take the root triangle, one root child with eight leaves and three leaves on each nonroot triangle vertex; there are no other components. The two incident edge costs minus H are 2p−2, the opposite cost minus H is −4, and the root-to-child bridge gap is −2+16p−p². The other bridges and measured edges cost less. Thus every cost is below H for 0<p<8−√62. This does not assert the exact optimum at n=18, only that the uniform formula above cannot start sooner.

Replay (Node):

~~~js
function graphNorm(n,C,root=0,p=.5){
 const E=C.flatMap((a,i)=>a.map(j=>[i,j]).filter(([i,j])=>i<j));
 let M=[];
 for(const [u,v] of E){
  let alpha=Array(n).fill(0),seen=Array(n).fill(false);
  function go(i,a){if(seen[i])return;seen[i]=true;alpha[i]=a;for(const j of C[i]){if(i===u&&j===v||i===v&&j===u)continue;go(j,-a);}}
  go(u,1);
  if(seen[v])alpha=alpha.map(x=>x/2);else{
   // For a bridge, push the support to the side not containing a cycle.
   const cyc=(S)=>S.reduce((s,x,i)=>s+(x?C[i].filter(j=>S[j]).length-2:0),0)===0;
   if(cyc(seen)){alpha.fill(0);seen.fill(false);go(v,1);}
  }
  const T=alpha.reduce((a,b)=>a+b,0),q=alpha[root];
  const g=(n-2)*q+T-Number(root===u||root===v);let abs=Math.abs(1-(n-1-p)*T+(2*p*p-n*p)*q+(n-2*p)*g);
  for(let i=0;i<n;i++)if(i!==root)abs+=Math.abs((n-2-p)*alpha[i]+T+p*q-Number(i===u||i===v)-g);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)abs+=Math.abs(alpha[i]+alpha[j]);
  if(E.some(([i,j])=>alpha[i]+alpha[j]!==Number(i===u&&j===v)))throw Error("bad row");
  M.push({e:[u,v],alpha,T,q,norm:(abs-1)/(p*p)});
 }
 return {max:Math.max(4/(p*p),...M.map(x=>x.norm)),M};
}
function make(parts){
 let n=parts.reduce((s,a)=>s+a[0],0),C=Array.from({length:n},()=>[]),i=0;
 const add=(i,j)=>{C[i].push(j);C[j].push(i)};
 for(const [N,l,links] of parts){for(let j=0;j<l;j++)add(i+j,i+(j+1)%l);for(let j=l;j<N;j++)add(i+j,i+links[j-l]);i+=N;}
 return C;
}
for(const n of [6,9,12,15,18,30,60]){
 const C=make(Array.from({length:n/3},()=>[3,3,[]]));
 const x=graphNorm(n,C).max;
 if(x!==4*n*n-4*n-31)throw Error(n);
}



for(const p of [1/16,1/8,1/4,1/2,3/4]){
 const C=make([[18,3,[0,...Array(8).fill(3),1,1,1,2,2,2]]]);
 const x=graphNorm(18,C,0,p).max*p*p,H=18*18-(1+2*p)*18+2*p+p*p;
 const d=Math.max(-4,2*p-2,-2+16*p-p*p);
 if(Math.abs(x-H-d)>1e-9)throw Error(JSON.stringify({p,x,H,d}));
}
console.log("n=18 threshold checked");
~~~
