# Six leaves beat the rooted triangle at the same panel depth and budget

The [odd-cycle construction](https://github.com/eliottcassidy2000/abstract-structures/blob/6e33f1c3aab3def802728f3a39d2fca32d2273ff/abstract-concepts/gilbreath-two-name-panel-optimal-quadratic-conditioning.md) gets the sharp leading n²/p² term in the two-name inverse using disjoint unread triangles. At fixed deletion probability 0<p<1, there is a strict finite improvement: take the unread triangle containing the missing singleton r and attach **three unread leaves to each of its two nonroot vertices**. Put all other names in triangles, with at most one bounded component of size four or five. For n≥12 this gives the exact inverse norm
```
(n² − 2pn + 4p + p² − 15)/p².
```
At half-deletion this is **4n²−4n−51**, improving the all-triangle 4n²−4n−31 where both are available. There is no claim that this is globally optimal among all unread graphs; it is optimal eventually within the fixed leaf-decoration family described below.

## Why a leaf can help

Use the earlier row formula with α the signed inverse-incidence row, q=α_r, and e_r the incidence of r with the queried unread edge. For an edge on the root triangle let a count α entries equal to q and b count entries equal to −q. All other entries vanish. Substituting and summing absolute coefficients (signs fixed for n≥12 on the six-leaf construction) gives these scaled costs:
```
opposite the root (q=−1/2):
 n² + (b−2−2p)n + 2p+p²−4 + a−2b−ab

incident to the root (q=+1/2):
 n² + (b−4−2p)n + 4p+p²−2 + 3a−2b−ab
```
On the opposite edge the six leaves all have the same sign as r, so (a,b)=(7,2); its scaled cost is n²−2pn+2p+p²−15. On either incident edge they split, giving (a,b)=(5,4) and cost larger by 2p, which gives the stated maximum.

All other unread edges have q=0 and |α|₁≤5/2 (a bounded cycle component, or a single leaf bridge). The empty coefficient then has absolute value at most 7/2, the singleton absolute sum at most (n−2−p)|α|₁+2, and the read-pair sum at most (n−1)|α|₁. Their total is at most 5n+6, below the specified maximum for n≥12. A read pair has scaled cost four if it omits r, and 2n−2p−2 otherwise, using the singleton elimination identity.

**Best fixed decoration of this shape.** Put u and v leaves at the two nonroot vertices and none at r, with u,v fixed as n grows. The opposite edge has b=2 and gains u+v in its constant term. The incident edges have b=1+u and 1+v. If either count exceeds three, that incident edge worsens the coefficient of n. If both are at most two, the opposite edge eventually dominates and the best gain is four. When one count is three, the incident edge ties the opposite edge in its linear term but exceeds it by 2p. Consequently the best gain is 6−2p (strictly greater than four for p<1), and it occurs at u=v=3. The mechanism is an exact balance between reducing the opposite-edge constant and holding both incident edges below its linear threshold.

Replay (Node; includes the earlier all-triangle checks and five deletion probabilities at each n from 12 through 120):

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

for(let n=12;n<=120;n++){
 let m=n-9,A=[[9,3,[1,1,1,2,2,2]]];
 if(m%3){const a=3+(m%3);A.push([a,3,Array(a-3).fill(0)]);m-=a;}
 while(m){A.push([3,3,[]]);m-=3;}
 for(const p of [0.125,0.25,0.5,0.75,0.875]){
  const actual=graphNorm(n,make(A),0,p).max, target=(n*n-2*p*n+4*p+p*p-15)/(p*p);
  if(Math.abs(actual-target)>1e-8)throw Error(JSON.stringify({n,p,actual,target}));
 }
}
console.log("545 cases checked");
~~~
