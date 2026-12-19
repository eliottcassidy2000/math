# A mixed 2,277-read Gilbreath certificate with no interior colors

2026-12-19. The [full two-row parity audit](https://github.com/eliottcassidy2000/math/blob/f7c0599eb26088b8693c35cd68afff99ceb502b4/research/heraclitus-gilbreath-exact-two-level-residue-diamond.md) used exact individual source upper bounds. This note replaces supplying every source bound by a proved mixed certificate using **714 additional anchor primes and 1,563 exact half-gaps**. It gives all 8,191 wall depths on the same 8,192-half-gap tape, using entry parity and common source cap 36 (and the starting prime 3), **no interior integer residues or high bits**. The choice of read addresses and the routing are computed offline from this panel. The count is exact for this frozen routing and independent-block verification rule, not an adaptive lower bound and not a prime theorem.

The [136-read uncontracted mixed model](https://github.com/eliottcassidy2000/math/blob/1505ca317aa728d1771a6ea4032114fee99d7006/research/cauchy-gilbreath-mixed-prime-anchor-gap-budget.md) and [74-read interval model](https://github.com/eliottcassidy2000/abstract-structures/blob/9846c98b19033217549d1fbf3d76bf131dba8ba7/abstract-concepts/gilbreath-two-sided-color-propagation-mixed-74.md) solve a cheaper-in-reads problem with stronger supplied mod-8 gate colors. The counts here trade gap/anchor reads against removing those higher colors completely. No withdrawn cancellation shortcut is used.

## Freeze one-step or two-step certificates

Parity propagates by XOR. For two independent upper bounds in known classes, an upper bound on their absolute difference is the maximum of each upper bound minus the other's lower representative. At source nodes use least positive representatives 1 or 2; elsewhere use the parity representative 0 or 1. The same operation also gives a valid two-step bound from the outer grandparents, by the real reverse triangle inequality
```
||x−y|−|z−y|| ≤ |x−z|.
```
Both upper bounds have the target parity. Offline, compute the one-step and two-step options starting with actual heights as source caps and pick the smaller exact-source bound. On a tie choose the smaller common-cap bound (and prefer one step if still tied). Freeze all these choices. At online verification, only the parities, common source cap, prescribed reads, and frozen route are used. No value-dependent identity is inferred from the fact that an offline route was chosen.

For each wall start an allowance of floor((1−c)/2) in quotient coordinates. A chosen route to a parent of parity a with other endpoint of lower value b transmits its allowance increased by (c+b−a)/2. Take minima over paths, allowing hops of length one or two. Each fixed max-type bound expands into all such paths, so testing the induced allowances is an exact characterization of this routed verifier. The replay selects 51,852 two-step nodes, and its reverse pass reaches that many selected two-step nodes. The chosen verifier requires 4,365 precise source gaps if only individual gaps are allowed and the unmeasured ones use just the common cap.

## Why the parity gate needs only the simpler one/two-step minimum

Here is an exact local statement, not needed for soundness of the read schedule. If the three lower endpoints x₀,y₀,z₀ lie in two consecutive integers and the three domains are step-two progressions with upper endpoints X,Y,Z, then the minimum of the one-level-composed upper bound and the outer-distance upper bound is the **exact** shared two-level maximum. This applies both to source representatives {1,2} and later representatives {0,1}. The proof follows.

Put c=|x₀−y₀| and d=|z₀−y₀| (the basic parities), P₁=X−y₀−d, P₂=Z−y₀−c, T₁=Y−x₀−d, T₂=Y−z₀−c, O₁=X−z₀ and O₂=Z−x₀. Then the separate-child bound is max(P₁,P₂,T₁,T₂) and the outer one is max(O₁,O₂). For fixed x,z, the apex is min(|x−z|,|x+z−2y|), so its maximum over y is attained at y₀ or Y. At y₀ the nearest x and z have distances c and d. At Y the nearest x and z have distances max(c,Y−X) and max(d,Y−Z). Taking the farthest value on the other arm at each y endpoint and deleting dominated terms gives the exact maximum
```
max(P₁,P₂,min(T₁,O₂),min(T₂,O₁)).
```
For example, the term y₀−x₀−d from the left arm's farther low endpoint is dominated by both T₁ and O₂, since Y≥y₀ and Z≥y₀−d.

To compare, suppose O₁≥O₂; the other case swaps the outer arms. If z₀≥y₀, then P₁=O₁ and the assertion follows. If z₀<y₀, then d=1 and P₁=O₁−2, while T₂≥T₁ since x₀≥z₀ and c≤1. If the separate-child bound reaches O₁, either P₂ or T₂ reaches it and the exact formula attains O₁. Otherwise the separate-child bound, with the same parity as O₁, is at most O₁−2 and already attained by P₁. This proves the equality in all cases. Different lower endpoints, arbitrary mod-8 colors, or additional nonlocal coupling are not covered by this local identity.

## One scan for the mixed certificate

Write each gap as l_i+2q_i with l_i=1 or 2. Its cap is q_i≤C_i, and its routed allowance is q_i≤B_i. Following the usual anchor method, two read primes give the exact sum of the q_i in their block. Any read gap has a known quotient; the unread residual R gives each unread site upper bound min(C_i,R). This is attained inside the independent box with fixed sum, because the remaining nonnegative integer capacities can fill every intermediate total. An unread site is legal exactly when C_i≤B_i or R≤B_i.

For a hypothesized residual threshold t∈[0,17], process a block in states (t,r), where r≤t is the accumulated unread sum. A read costs one, leaving r unchanged. An unread gap increases r by q_i and is allowed only if C_i≤B_i or t≤B_i. At an anchor, terminate any viable block for cost one and reset the state. The extra unrestricted state reads every restrictive site and covers blocks whose residual exceeds 17. The final unanchored suffix just reads every individually restrictive site. For any certificate with an anchored block, its actual residual is one of the thresholds or belongs to the unrestricted state; conversely, every accepted state proves the residual condition. This gives an exact 172-state scan. The tie-break minimizes the number of anchors among optimum total costs. Independent exhaustive block-subset enumeration verified 512 small tapes.

## Replay

```js
function parityRoutes(K=8192,H=36,force="lex"){
 const primes=[],sat=new Uint8Array(90000);
 for(let n=2;primes.length<K+2;n++)if(!sat[n]){primes.push(n);for(let j=n*n;j<sat.length;j+=n)sat[j]=1;}
 const a=Int16Array.from(primes.slice(2).map((z,i)=>(z-primes[i+1])/2));
 const p=[Uint8Array.from(a,x=>x&1)], B=[null];const real=a.slice();
 let U=a.slice(),V=new Int16Array(K),W=new Int16Array(K);
 let X=Int16Array.from(a,x=>H-((H-x)&1)),Y=new Int16Array(K),Z=new Int16Array(K);
 const low=(r,source)=>source?(r||2):r;
 let wall=0,choose=0;
 for(let t=1;t<K;t++){
  const a1=p[t-1],a2=p[t-2],n=K-t,b=new Uint8Array(n),d=new Uint8Array(n);
  for(let i=0;i<n;i++){
   b[i]=a1[i]^a1[i+1];real[i]=Math.abs(real[i]-real[i+1]);
   const l=low(a1[i],t===1),h=low(a1[i+1],t===1);
   const u=Math.max(U[i]-h,U[i+1]-l),x=Math.max(X[i]-h,X[i+1]-l);
   if(t>1){
    const l2=low(a2[i],t===2),h2=low(a2[i+2],t===2);
    const v=Math.max(V[i]-h2,V[i+2]-l2),y=Math.max(Y[i]-h2,Y[i+2]-l2);
    if(v<u || (v===u&&(force==="long"||force==="lex"&&y<x))){d[i]=1;choose++;W[i]=v;Z[i]=y;}
    else {W[i]=u;Z[i]=x;}
   }else {W[i]=u;Z[i]=x;}
   if(W[i]<real[i]||(W[i]&1)!==b[i])throw Error("unsound "+[t,i,W[i],real[i]]);
  }
  wall+=+(W[0]<=1);B.push(d);p.push(b);
  [U,V,W]=[W,U,V];[X,Y,Z]=[Z,X,Y];
 }
 const inf=30000;
 let A=new Int16Array(K+2).fill(inf),E=A.slice(),F=A.slice(), used=0;
 function edge(R,i,j,a,b,c,k,source){
  R[i]=Math.min(R[i],k+(c+low(b,source)-a)/2);
  R[j]=Math.min(R[j],k+(c+low(a,source)-b)/2);
 }
 for(let t=K-1;t>=1;t--){
  const r=p[t],u=p[t-1],v=p[t-2],d=B[t];
  A[0]=Math.min(A[0],Math.floor((1-r[0])/2));
  for(let i=0;i<r.length;i++){
   const k=A[i];if(k===inf)continue;
   if(d[i]){edge(F,i,i+2,v[i],v[i+2],r[i],k,t===2);used++;}
   else edge(E,i,i+1,u[i],u[i+1],r[i],k,t===1);
  }
  [A,E,F]=[E,F,A];F.fill(inf,0,r.length+3);
 }
 let mandatory=[], failing=[];
 for(let i=0;i<K;i++){
  if((H>>1)-((H%2<a[i]%2)?1:0)>A[i])mandatory.push(i);
  if((a[i]>>1)>A[i])failing.push(i);
 }
 return {wall,choose,used,mandatory,failing,proof:{a:Array.from(a),A:Array.from(A.slice(0,K))},end:primes.at(-1)};
}
function frontier(a,A){
 const T=17, pairs=[];for(let t=0;t<=T;t++)for(let z=0;z<=t;z++)pairs.push([t,z]);const S=pairs.length,hi=30000;
 let f=new Int16Array(S).fill(hi),g=f.slice(), an=f.slice(),bn=f.slice(), closed=0,ac=0,plain=0,ap=0, tail=0,at=0;
 const put=(D,E,i,v,c)=>{if(v<D[i]||v===D[i]&&c<E[i]){D[i]=v;E[i]=c;}};
 let needCount=0;
 for(let i=0;i<a.length;i++){
  const z=a[i], l=(z&1)||2, q=(z-l)/2,c=(36-((36-z)&1)-l)/2, b=A[i]-(l>>1), need=Number(b<c);
  if(b<q)throw Error("actual bound violated");needCount+=need;
  g.fill(hi);bn.fill(hi);
  // plain is the current unanchored block when all its restrictive sites are read.
  if(closed<plain||closed===plain&&ac<ap){plain=closed;ap=ac;}plain+=need;
  for(let j=0;j<S;j++){
   const [t,r]=pairs[j];let v=f[j],k=an[j];
   if(!r&&(closed<v||closed===v&&ac<k)){v=closed;k=ac;}
   if(v>=hi)continue;
   put(g,bn,j,v+1,k);
   if((!need||b>=t)&&r+q<=t)put(g,bn,j+q,v,k);
  }
  tail+=need;
  let best=plain, qA=ap;
  for(let j=0;j<S;j++)if(g[j]<best||g[j]===best&&bn[j]<qA){best=g[j];qA=bn[j];}
  closed=best+1;ac=qA+1;
  if(closed<tail||closed===tail&&ac<at){tail=closed;at=ac;}
  [f,g]=[g,f];[an,bn]=[bn,an];
 }
 return {cost:tail,anchors:at,gaps:tail-at,needCount,states:S+1};
}
function replaySmall(){
 let s=1234567;function rng(n){s=(Math.imul(1664525,s)+1013904223)>>>0;return s%n;}
 const test=(x,A)=>{
 const n=x.length,c=x.map(v=>((36-((36-v)&1))-((v&1)||2))/2),q=x.map(v=>(v-((v&1)||2))/2),
 b=x.map((v,i)=>A[i]-(((v&1)||2)>>1));
 const f=new Array(n+1).fill(10000);f[0]=0;
 let explicit=10000;
 for(let i=0;i<=n;i++){
  explicit=Math.min(explicit,f[i]+c.slice(i).reduce((s,v,z)=>s+Number(v>b[i+z]),0));
  for(let j=i+1;j<=n;j++){
   let best=100;
   for(let E=0;E<2**(j-i);E++){
    let R=0,count=0;
    for(let k=i;k<j;k++)if(E>>(k-i)&1)count++;else R+=q[k];
    let ok=true;for(let k=i;k<j;k++)if(!(E>>(k-i)&1)&&Math.min(c[k],R)>b[k]){ok=false;break;}
    if(ok)best=Math.min(best,count);
   }
   f[j]=Math.min(f[j],f[i]+1+best);
  }
 }
 return explicit;
 };
 for(let j=0;j<512;j++){
  const n=1+rng(8), x=Array.from({length:n},()=>1+rng(36)),A=x.map(v=>(v>>1)+rng(6));
  if(frontier(x,A).cost!==test(x,A))throw Error("small replay");
 }
 return 512;
}
if(replaySmall()!==512)throw Error("small replay");
const r=parityRoutes();
const t=frontier(r.proof.a,r.proof.A);
if([r.wall,r.choose,r.used,r.mandatory.length,r.failing.length,r.end].join()!=="8191,51852,51852,4365,0,84053"||
   [t.cost,t.anchors,t.gaps,t.states,t.needCount].join()!=="2277,714,1563,172,4365")throw Error("parity plan");
```
