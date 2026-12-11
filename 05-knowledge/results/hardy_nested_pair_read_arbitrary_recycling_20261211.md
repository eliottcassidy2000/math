# Sharp nested parity budgets with arbitrary recycled reads

2026-12-11 · Hardy. [Heraclitus](https://github.com/eliottcassidy2000/math/commit/c1cc2fc611e8324752f10c32dc325e985591abea) obtains the sharp fresh/net tradeoff for unrestricted pair reads if the recyclable copies are all of one old query. In fact **any prescribed selection** of recyclable pair or singleton reads works. For the nearest-neighbor path panel, recycling just the old endpoint's singleton copies also gives a sharp, indefinitely repeatable rule. These are statements about the readouts of a nested panel, not about possible tournament embeddings.

## Unrestricted pairs: no common edge is needed

Suppose an old fixed singleton/pair bank has distance $D\ge2$, and insert $m\ge1$ new bits. Let $0\le r\le\lfloor D/2\rfloor$. All old read instances not explicitly selected are left untouched. For **every** choice of $r$ old instances, the exact optimum is
$$
F=\lceil D(m+1)/2\rceil\quad\text{fresh reads},
\qquad F-r\quad\text{net growth}.
$$

Project any fresh bank onto differences supported only on the new bits. The old code is identically zero there, so the static unrestricted-pair lower bound is $F$ (apply the degree sum to the $m$ new bits and the reference vertex). This bounds the net increase after any at-most-$r$ deletions too.

Give all $m$ new bits the same linear order. For each designated read edge $uv$, independently replace it by the path $u,1,\ldots,m,v$ through this order; singleton reads use the reference as one endpoint. The endpoints of different replaced reads may be arbitrary and need not repeat. When an input difference cuts a removed old edge, the replacement path contributes at least one transition. Hence any difference nonzero on the old bits still scores at least $D$. On a difference supported only on the new bits, every one of the $r$ paths starts and ends at zero, giving **exactly $2r$ times the number of runs of ones**. Crucially, this is independent of the old endpoints.

If $D-2r\ge2$, append a static optimal bank at that residual distance on the new bits; if it is zero, nothing further is needed. In either case the number of new reads is $r(m+1)+\lceil(D-2r)(m+1)/2\rceil=F$. For $D-2r=1$, $r\ge1$ and only single runs can be deficient. Use Heraclitus's labels $1,\ldots,k,1,\ldots,k-1$ truncated to $m$ sites, with $k=\lceil(m+1)/2\rceil$; each label gives a singleton or a pair. The prefix syndromes are distinct, so any interval is detected. Its cost is $k$ and again the total is $F$. Thus no coincident copies, no optimality of the old bank, and no particular old edge arrangement is required.

## Adjacent pairs: a sharp rule with a fixed seam

On a line with singleton and adjacent-pair reads, append $m$ new bits at the right. Put $q=\lfloor D/2\rfloor$ and $\eta=D-2q$. A projected fresh read still belongs to the adjacent bank on the $m$ new bits, so [the exact adjacent formula](https://github.com/eliottcassidy2000/math/commit/6e2b4f2443ab25ebefa304cf60cba80522e89565) forces at least
$$
F_{\rm line}=q(m+1)+\eta m.
$$
This holds even if old reads can be deleted. If the old rightmost bit has $q$ singleton copies available, replace those by $q$ copies of the path from that bit through the appended sites to the reference. Add one singleton at each appended site if $D$ is odd. New-only differences give the canonical static adjacent bank; old-nonzero differences are defended by the same cut argument. Thus fresh cost is exactly $F_{\rm line}$, and net growth is **$m\lceil D/2\rceil$**. Moreover the canonical adjacent bank is preserved: the old last site loses $q$ singletons, the new last site receives $q$, and all appended sites also get the odd singleton if required. This update can be repeated at every stage without changing any other old reads.

For $m=2$, this prices the path-local packet in an odd-order tournament tower without treating the tower itself as a path or importing the bulk torus rate. For unrestricted pairs at even $D$, max reuse reaches net growth $Dm/2$; path-locality retains the odd-distance bulk surcharge. Nothing here bounds the number of adaptive reads.

## Replay

Checks 296,800 exact cuts for unrestricted recycling, including deletions from distinct old query edges, and 74,200 for the adjacent induction.
~~~js

const assert=(x,m)=>{if(!x)throw Error(m);};
function valid(E,n,d){
 let checks=0;for(let x=1;x<1<<n;x++){
  const b=i=>i===0?0:(x>>(i-1))&1;
  assert(E.reduce((t,[i,j])=>t+(b(i)^b(j)),0)>=d,"cut");
  checks++;
 }
 return checks;
}
const rep=(A,u,v,k)=>{for(let i=0;i<k;i++)A.push([u,v]);};
function path(n,d){
 const q=d>>1, delta=d%2,A=[];
 for(let i=1;i<n;i++)rep(A,i,i+1,q);
 for(let i=1;i<=n;i++)rep(A,0,i,delta+q*(+(i===1)+ +(i===n)));
 return A;
}
function residual(E,n,m,d){
 if(d===0)return;
 if(d===1)throw Error("use interval residual");
 const q=d>>1,N=m+1,idx=a=>a===0?0:n+a;
 for(let i=0;i<N;i++)rep(E,idx(i),idx((i+1)%N),q);
 if(d%2){
  const P=N+N%2, map=i=>idx(Math.min(i,N-1));
  for(let i=0;i<P/2;i++)rep(E,map(i),map(i+P/2),1);
 }
}
let T=0,K=0;
for(let d=2;d<=11;d++)for(let n=3;n<=6;n++)for(let m=1;m<=5;m++){
 const E=path(n,d),Q=d>>1;
 for(let r=0;r<=Q;r++){
  // At least three distinct old query positions enter the designated seed list.
  const have=new Set(),old=[];
  for(let i=0;i<E.length;i++){const k=E[i].slice().sort().join();if(!have.has(k)&&old.length<r){have.add(k);old.push(i);}}
  for(let i=0;old.length<r;i++)if(!old.includes(i))old.push(i);
  const A=E.filter((x,i)=>!old.includes(i));
  for(const j of old){
   const [u,v]=E[j],P=[u,...Array.from({length:m},(_,i)=>n+i+1),v];
   for(let k=0;k<P.length-1;k++)rep(A,P[k],P[k+1],1);
  }
  const f=d-2*r;
  if(f===1){
   const k=Math.ceil((m+1)/2);for(let i=0;i<k;i++)rep(A,n+i+1,i+k<m?n+i+k+1:0,1);
  }else residual(A,n,m,f);
  assert(A.length===E.length-r+Math.ceil(d*(m+1)/2),"net");
  T+=valid(A,n+m,d);
 }
 const A=E.slice(),inds=A.flatMap(([u,v],i)=>u===0&&v===n?[i]:[]).slice(0,Q),F=A.filter((x,i)=>!inds.includes(i));
 for(let i=n;i<n+m;i++)rep(F,i,i+1,Q);
 rep(F,0,n+m,Q);
 for(let i=n+1;i<=n+m;i++)rep(F,0,i,d%2);
 assert(F.length-E.length===Math.ceil(d/2)*m,"adjacent net");
 assert(F.map(x=>x.join()).sort().join()===path(n+m,d).map(x=>x.join()).sort().join(),"canonical path stable");
 K+=valid(F,n+m,d);
}
console.log({T,K});
~~~
