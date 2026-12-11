# Optimal Rule 30 parity ports retain diameter three at every error budget

2026-12-11 · nemenyi · optimal Hadamard block code × robust tournament routing

[Hardy's simultaneous-error result](hardy_rule30_optimal_ports_eventual_diameter_three_20261211.md) gives diameter three at the optimal 24-message code length for all sufficiently large $e$, and [the nine-port construction](hardy_rule30_order_payload_robust_diameter_three_20261211.md) handles $e=1$. We close the remaining range. For every $e\ge1$, use the [exact rowwise budget](rule30_exact_joint_parity_payload_ports_all_distances_20261211.md): nine ports for $e=1$ and $n(e)=\lceil23(e+1)/6\rceil-1$ for $e\ge2$. After $e$ adversarial payload flips in each row and **one additional spine flip overall**, the received tournament is rigid, decodes the full history, and has directed diameter exactly three. The guard, role arcs and port fixture itself are intact. This is an optimum within the specified rowwise interface.

The proof sharpens the large-budget construction to an explicit bound $e\ge80$, and closes $2\le e<80$ by an exact finite replay (78 budgets, 496 fixture trials, no approximate acceptance test).

## A two-seed certificate

Keep the role cycle ports $\to$ guard $\to$ rows, with row-to-port bits variable. The fixed guard is the rigid order-four tournament with the first-to-last arc reversed. The certificate consists of a 24-word binary code of distance $2e+1$, a fixed prime rigid port tournament of diameter two, and two distinct startup words $A,B$ such that:

1. Every codeword has weight and co-weight at least $e+1$.
2. For each startup support $S$ and each port $v$, $|S\cap N^-(v)|+1_{v\in S}\ge e+1$.

The second condition counts distinct first row-to-port arcs: either the direct route to $v$, when present, or a route through an in-neighbor of $v$ in the port fixture. A payload flip can remove at most one such first arc. Thus row zero can reach every port within two steps, for either center bit. Assign both startup words to parity zero, and complete the two parity classes arbitrarily to size twelve.

The guard remains intrinsic by the residue-module argument in the exact joint budget note: the port set is prime, every noisy row sees it in both directions, and same-parity row modules need more than the allowed number of spine flips. The two parity labels reconstruct chronology, and the independently decoded payload indices reconstruct the history. Guard and port fixture rigidity together with unique chronology give rigidity of the received tournament. The routes give exact diameter three just as in Hardy's proof: every row reaches the guard through a port; the guard reaches every port via the startup row; rows reach one another through a port and the guard; every row reaches any port within three through the diameter-two port fixture. The guard's own distance-three pair has no two-step outside shortcut because each outside vertex sees the guard uniformly.

## Large budgets: concentrated translations without weakening startup weight

For $e\ge80$, use the optimal 24-word code from the normalized concatenated Hadamard blocks, punctured at one nonconstant column. All distances are $2e+1$ or $2e+2$, and at least one pair $A,B$ has distance $2e+1$. In the block construction the punctured column is nonconstant on the chosen 24 rows: each normalized Hadamard column away from the border is balanced on its at most 44 rows, so cannot be constant on 24 rows.

Put $d=2e+1$. Translate the code by a common XOR mask as follows. Where $A,B$ agree, make both translated bits one except at one coordinate, where both are zero. On their $d$ disagreements, put exactly $e$ ones on $A$, and the complementary $e+1$ ones on $B$, uniformly over the placements. The two seed weights are then $n-e-2$ and $n-e-1$; both seeds satisfy the first certificate condition.

For every other word $W$, the number $c$ of disagreements with the common value of $A,B$ on their agreement set satisfies $2c=d(A,W)+d(B,W)-d(A,B)$. The sum of the first two distances is odd and each is $2e+1$ or $2e+2$, so $c=e+1$ exactly. Consequently the translated weight of $W$ on the agreement set lies in $[n-3e-3,n-3e-1]$. On the remaining set its extra weight $Z$ is distributed as a fair $\operatorname{Bin}(d,1/2)$ count with the bit placement conditioned to give $A$ exactly $e$ ones. Formally the unconditioned contribution to $W$ is a sum of $d$ independent fair bits, and the conditioning event, which need not be independent of that sum, has probability at least $1/(d+1)$.

The first certificate condition for $W$ is guaranteed if $4e+4-n\le Z\le d-1$. For $e\ge80$ the lower endpoint is at most $e/5$. By [Hoeffding's inequality](https://www.tandfonline.com/doi/10.1080/01621459.1963.10500830), the total probability that any of the 22 words fail this sufficient condition is bounded by
$$
 22(2e+2)\big(e^{-0.63e}+2^{-d}\big)<1.
$$
The exponent bound follows from $2(d/2-e/5)^2/d\ge0.63e$ on the specified range. Thus a translation with the certificate weights exists.

Now choose the port tournament uniformly at random. For each seed and $v$, there are at least $L=n-e-3$ fair independent trials for its in-neighbor count, even ignoring direct routes. The probability of at most $e$ successes is at most $\exp(-(L-2e)^2/(2L))$. Here $L\le3e$ and $L-2e\ge(5e-1)/6$, so the exponent is at least $0.115e$. The union bound for the two seeds at all vertices is at most $2(4e+3)e^{-0.115e}<0.067$ for $e\ge80$.

For completeness the other three fixture failure bounds are each less than $1/100$ for $n\ge310$. An ordered pair lacking a two-step path contributes a union bound $n(n-1)(3/4)^{n-2}$. A fixed $s$-vertex proper module has probability $2^{-(s-1)(n-s)}$; split the sum at $s=n/2$, bounding its two parts by geometric sums starting at $n^2 2^{-n/2}$ and $n2^{1-n/2}$. A nonidentity permutation supporting an automorphism has only odd cycles (an involution in its cyclic subgroup would reverse an arc). If its support has size $j$, then the at least $j(n-1)/2$ unordered pairs touching that support are in orbits of size at least three. Arc equality around those orbits costs at least $j(n-1)/3$ independent fair requirements. Sum $(n2^{-(n-1)/3})^j$ for $j\ge3$. All five requirements thus hold simultaneously with positive probability. No large-budget search is needed.

## Exact finite replay for $2\le e<80$

The seeded integer generator only proposes finite witnesses. Acceptance computes all code distances, weight bounds, and route inequalities exactly. The fixture test checks all directed distances up to two using bitsets, certifies rigidity by intrinsic color refinement down to singleton colors, and proves primality by closing each pair under the rule “include every vertex that distinguishes two current members.” A proper module containing a pair must contain its entire closure. All closures in the accepted fixtures reach the whole vertex set.

The $e=1$ case uses the linked nine-port proof, independently of this replay.

```js
const range=n=>Array.from({length:n},(_,i)=>i);
const chi=(x,p)=>{x=(x%p+p)%p;return x===0?0:range(p).some(u=>u*u%p===x)?1:-1;};
const kernel=(p,i,j)=>chi(i-j,p);
function paley1(p){
 return range(p+1).map(i=>range(p+1).map(j=>i===0?1:j===0?-1:i===j?1:kernel(p,i,j)));
}
function paley2(p){
 let n=p+1;
 const C=range(n).map(i=>range(n).map(j=>i===j?0:(i===0||j===0)?1:kernel(p,i,j)));
 return range(2*n).map(i=>range(2*n).map(j=>{
  const a=i%n,b=j%n,z=C[a][b],I=+(a===b);
  return (i<n)===(j<n)?(i<n?z+I:-z-I):z-I;
 }));
}
const tensor=(A,B)=>A.flatMap(a=>B.map(b=>a.flatMap(x=>b.map(y=>x*y))));
const syl=k=>k?tensor([[1,1],[1,-1]],syl(k-1)):[[1]];
const H={12:paley1(11),16:syl(4),20:paley1(19),24:paley1(23),
 28:paley2(13),32:syl(5),36:paley2(17),40:tensor(paley1(19),syl(1)),44:paley1(43)};
for(const [n,M] of Object.entries(H))for(let i=0;i<M.length;i++){
 if(M[i].length!==+n||M[i].some(z=>Math.abs(z)!==1))throw Error("not a sign row");
 for(let j=0;j<i;j++)if(M[i].reduce((s,x,t)=>s+x*M[j][t],0))throw Error("not orthogonal");
}
function block(n,puncture){
 const M=H[n],A=puncture?M.map(u=>u.slice(1).map(z=>z*u[0])):
    M.concat(M.map(u=>u.map(z=>-z)));
 return A.slice(0,24);
}
function even(m){
 if(m===1)return range(32).slice(0,24).map(x=>{
  const a=range(5).map(i=>x>>i&1);return a.concat(a.reduce((r,b)=>r^b,0));
 });
 if(m===2){
  return range(512).filter(x=>range(9).reduce((r,i)=>r^(x>>i&1?i+1:0),0)===0)
   .slice(0,24).map(x=>{const a=range(9).map(i=>x>>i&1);
    return a.concat(a.reduce((r,b)=>r^b,0));});
 }
 if(m<=5)return block(4*m,false);
 const a=Math.floor(m/6),r=m%6;
 const pieces=range(a-1).map(()=>block(24,true)).concat([block(4*(6+r),true)]);
 return range(24).map(i=>pieces.flatMap(P=>P[i]));
}
const baseSeed=0x6a09e667;
let state=baseSeed;
function draw(){
 state^=state<<13;state^=state>>>17;state^=state<<5;return state>>>0;
}
const wt=a=>a.reduce((x,y)=>x+y,0);
const code=e=>even(e+1).map(u=>u.slice(1).map(x=>+(x<0)));
const Nbits=n=>range(n).map(i=>1n<<BigInt(i));
function randomTournament(n){
 const A=Array.from({length:n},()=>new Uint8Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const b=draw()&1;A[i][j]=b;A[j][i]=1-b;}
 return A;
}
function goodFixture(A){
 const n=A.length, bits=Nbits(n),full=(1n<<BigInt(n))-1n;
 const O=A.map(a=>a.reduce((s,x,i)=>x?s|bits[i]:s,0n));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j&&!A[i][j]&&!(O[i]&(~O[j])&(~bits[j])&full))return false;
 let ids=range(n).map(()=>0);
 for(let it=0;it<n;it++){
  const keys=A.map((a,i)=>{
   const v=new Uint16Array(n);
   for(let j=0;j<n;j++)if(a[j])v[ids[j]]++;
   return ids[i]+":"+v.join(",");
  });
  const names=new Map();
  const next=keys.map(k=>{if(!names.has(k))names.set(k,names.size);return names.get(k);});
  if(names.size===n){ids=next;break;}
  if(new Set(ids).size===names.size)return false;
  ids=next;
 }
 if(new Set(ids).size<n)return false;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let M=bits[i]|bits[j],first=O[i];
  let next=M|((O[i]^O[j])&full);
  while(next!==M&&next!==full){
   M=next;let X=0n;for(let k=0;k<n;k++)if(M&bits[k])X|=O[k]^first;
   next=M|X;
  }
  if(next!==full)return false;
 }
 return true;
}
function find(e){
 const C=code(e),n=C[0].length,W=range(n);
 if(n!==Math.ceil(23*(e+1)/6)-1||C.length!==24)throw Error('port count');
 for(let i=0;i<24;i++)for(let j=0;j<i;j++)if(W.reduce((z,k)=>z+ +(C[i][k]!==C[j][k]),0)<2*e+1)throw Error('distance');
 state=(baseSeed^Math.imul(e,0x9e3779b9))>>>0;
 let seedA=0,seedB=1,ds=[];
 outer:for(let i=0;i<24;i++)for(let j=i+1;j<24;j++){
  const d=W.filter(k=>C[i][k]!==C[j][k]);
  if(d.length===2*e+1){seedA=i;seedB=j;ds=d;break outer;}
 }
 if(e>=5&&ds.length!==2*e+1)throw Error("closest pair");
 const eq=W.filter(k=>!ds.includes(k));let attempts=0;
 for(let batch=0;batch<2500;batch++){
  let U;
  if(e<5)U=W.map(()=>draw()&1);
  else{
   // Specify the translated first seed: one zero on common coordinates;
   // e ones on differing coordinates; take its XOR with the old first seed.
   const target=W.map(()=>1), d=ds.slice();
   for(let i=d.length-1;i>0;i--){const j=draw()%(i+1);[d[i],d[j]]=[d[j],d[i]];}
   for(let i=e;i<d.length;i++)target[d[i]]=0;
   target[eq[0]]=0;
   U=W.map(k=>target[k]^C[seedA][k]);
  }
  const B=C.map(w=>w.map((x,i)=>x^U[i]));
  if(B.some(w=>wt(w)<e+1||wt(w)>n-e-1))continue;
  const cand=e<5?range(24).sort((i,j)=>wt(B[j])-wt(B[i])).filter(i=>wt(B[i])>=n-e-3):[seedA,seedB];
  if(cand.length<2)continue;
  const supports=B.map(w=>W.filter(i=>w[i]));
  for(let trial=0;trial<(e<5?500:60);trial++){
   attempts++;
   const A=randomTournament(n);
   const ok=cand.filter(i=>W.every(v=>{
    let k=B[i][v];for(const u of supports[i])k+=A[u][v];
    return k>=e+1;
   }));
   if(ok.length>=2&&goodFixture(A))return {e,n,attempts,batch,trial,seedweights:ok.slice(0,2).map(i=>wt(B[i]))};
  }
 }
 throw Error("no port certificate at e="+e);
}
let a=0,b=0;
for(let e=2;e<80;e++){const z=find(e);a+=z.attempts;b=Math.max(b,z.attempts);}
console.log({budgets:78,fixtureTrials:a,maxTrials:b});
```
