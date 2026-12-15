# Four-miss ramp windows certify 791 tolerated misses at width 100,000

Let the sharp-tent parameter be q, the scale s be coprime to 15, and all marked labels exceed 29. **At q=100,000, even 791 composite marked labels still force six of {7,11,13,17,19,23,29} into s.** This strengthens the [633-miss joint certificate](https://github.com/eliottcassidy2000/each-problem/blob/702e58558e9233d357f936fad5cf7ea4bfa5bffc/gilbreath/sharp-tent-joint-ramp-633-defect-certificate.md). It is a wheel result, not an exact defect minimum or actual-prime occurrence.

For general q the pair-specific formula below applies, even for composite q. A simple common forced-defect floor, if any pair of the seven primes is absent from s, is
```
max(60 floor(q/10005), ceil(80q/10005)−80).
```
It is not necessary that every tested pair have the same period or occupancy.

## Four misses without a tied entrance

For wheel P=15ab with a,b absent from s, divide by s modulo P. Keep exact frontiers F_0,…,F_3 on the current normalized gap v and label t, charging every physical label that is a nonunit. At a bare time h start with all heights, and put unit labels in F_0 and nonunits in F_1. The two possible signed moves at the next time choose new gap v from its two feasible predecessors, then add 2v to the label. Filter by unit/nonunit and either keep or increase the exact cost. If all four layers empty at L moves, the inclusive interval [h,h+L] contains at least four nonunits. No tie is used, so this works inside either ramp.

For each such interval also use its reflection [P−h−L−2,P−h−2]. Indeed the reverse state at time r uses the forward gap at P−r−1 but reads label −t_(P−r−2), on the opposite side of that gap; the increment magnitude is r modulo P and the new label advances by twice its new gap. The −2 preserves the actual shared sites. Reduce all windows to one period, and discard those crossing its boundary. Optimize weight over disjoint inclusive intervals, rather than adding overlapping counts. In particular two overlapping windows are allowed as alternative certificates, not as eight distinct misses.

The [eight-phase one-miss bank](https://github.com/eliottcassidy2000/math/blob/2c5e5b85a459232af807afda1871a307d729a8ba/research/gilbreath-seven-prime-wheel-eight-interior-phase-defect-bound.md) and [lower-weight additions](https://github.com/eliottcassidy2000/math/blob/81b2c2d56e4070be36aace288108d1f823c1e638/research/gilbreath-seven-prime-wheel-weighted-ramp-539-defects.md) stay in the candidate bank. The new four-miss certificates are at phase 0 on all 21 wheels and at selected interior phases. For (23,29), phase and length are (0,717),(1000,804),(2001,740),(3001,659),(4002,716). The five windows and their five reflections are disjoint. They give 40 misses per ramp per period and 36 per ramp in the final q=100,000 remainder. The two-end method takes times 0 through q−1 on each ramp, physically disjoint, so it counts 2(9·40+36)=792.

## Aggregate formula and exact replay

Let v be the optimal weight on the supplied candidate intervals for one complete period, and let u(r) be the optimum retaining only windows ending before time r. The forced count for that pair is 2(v floor(q/P)+u(q mod P)); take the **minimum** over pairs, never the sum. The next two closest counts at q=100,000 are 906 for (17,19) and 916 for (11,29). The replay verifies that every pair satisfies 2v floor(10005/P)≥60, 2v/P≥80/10005 and v≤40. These give the displayed common bounds by floor inequalities. The bound is only as sharp as the finite supplied bank.

The [wheel-period defect atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/b4730c1e9f2f5cb702cb00c26bb0b9891ced136b) motivates deterministic interior defect costs; the [central Pascal seam](https://github.com/eliottcassidy2000/abstract-structures/commit/e3dc8f0cd7bcb658b8d9898747f2333b6f0f113f) supplies the insistence on physical sites; the [common-phase CRT inversion](https://github.com/eliottcassidy2000/abstract-structures/commit/b346a4b044138b658ae2f051805e86920e0370f6) motivates retaining one shared gap/label state. The replay rechecks the new frontiers and uses the pinned earlier banks for the one-, two-, and three-miss intervals.

```js

function defects(ps,K,B,phase=0){
 const P=ps.reduce((a,b)=>a*b,1),M=(1n<<BigInt(P))-1n;
 let U=0n;for(let t=P-1;t>=0;t--)U=(U<<1n)|BigInt(+ps.every(p=>t%p));
 const V=M^U, rn=Array.from({length:P},(_,v)=>(P-v)%P);
 const sh=rn.map((_,v)=>BigInt(2*v%P)),lh=sh.map(d=>BigInt(P)-d);
 const R=(x,v)=>((x<<sh[v])|(x>>lh[v]))&M;
 const S=rn.map((_,v)=>{const u=R(U,v),w=M^u;return [U&u,U^u,V&w];});
 let F=Array.from({length:K+1},()=>Array(P).fill(0n)),G=F.map(r=>r.slice()),last=Array(K+1).fill(0),results=[],gone=0;
 F[0].fill(U);if(K)F[1].fill(V);
 for(let h0=1;h0<=B;h0++){
  const h=(h0+phase)%P;let any=false;
  for(let v=0;v<P;v++){
   let u=v+h,w=v-h;if(u>=P)u-=P;if(w<0)w+=P;let z=0n;
   for(let k=0;k<=K;k++){const t=R(F[k][u]|F[k][w],v),g=(t&U)|(z&V);G[k][v]=g;if(g)any=true;z=t;}
  }
if(!any){gone=h0;break;}[F,G]=[G,F];
 } return gone; }const pack=(rows,extra,q)=>{
return rows.map(([a,b,...L])=>{
 const P=15*a*b,W=[];
 function add(h,l,k){W.push([h,h+l,k],[P-h-l-2,P-h-2,k]);}
 for(let i=0;i<8;i++)add(Math.floor(i*P/8),L[i],1);
 for(const [x,y,h,...v] of extra)if(x===a&&y===b)for(let j=1;j<v.length;j++)if(v[j])add(h,v[j],j+1);
 const A=W.filter(([l,r])=>0<=l&&r<P).sort((x,y)=>x[1]-y[1]);
 const d=[[0,[]]];
 for(let i=0;i<A.length;i++){const w=A[i];let k=i;while(k&&A[k-1][1]>=w[0])k--;const t=d[k][0]+w[2];d.push(t>d[i][0]?[t,[...d[k][1],w]]:d[i]);}
 const [v,Wfull]=d.at(-1),rn=A.filter(w=>w[1]<q%P).length;
 return {a,b,P,v,rem:d[rn][0],force:2*(v*Math.floor(q/P)+d[rn][0]),Wfull};
}).sort((x,y)=>x.force-y.force)
};
const base=[[7,11,37,48,46,38,35,48,50,37],[7,13,37,37,61,48,35,38,61,48],[7,17,37,38,61,48,35,37,61,48],[7,19,37,48,61,38,35,48,61,37],[7,23,37,48,61,37,35,48,61,38],[7,29,37,37,61,48,35,38,61,48],[11,13,82,62,70,60,82,70,54,70],[11,17,86,77,90,72,83,62,54,60],[11,19,97,72,54,77,83,60,90,62],[11,23,97,60,54,62,83,72,90,77],[11,29,97,62,90,60,83,77,54,72],[13,17,90,151,112,117,102,78,112,88],[13,19,127,126,112,151,102,88,138,78],[13,23,144,88,112,78,102,126,138,162],[13,29,144,78,138,88,102,162,112,126],[17,19,184,173,179,144,226,204,144,163],[17,23,178,191,212,217,237,242,226,153],[17,29,202,303,282,279,300,213,224,304],[19,23,232,259,247,264,229,249,265,242],[19,29,288,280,338,306,317,295,318,280],[23,29,349,338,420,365,377,402,333,468]];
const extra=[[23,29,0,349,428,612],[23,29,1250,338,440,557],[23,29,2501,420,527,649],[23,29,3751,365,471,663],[19,29,0,288,417,516],[19,29,1033,280,332,474],[17,29,0,202,345,427],[19,23,0,232,288,384]];

const added=[[7,11,0,0,0,0,98],[7,13,0,0,0,0,102],[7,17,0,0,0,0,112],[7,19,0,0,0,0,117],[7,23,0,0,0,0,117],[7,29,0,0,0,0,117],[11,13,0,0,0,0,163],[11,17,0,0,0,0,172],[11,19,0,0,0,0,187],[11,23,0,0,0,0,204],[11,29,0,0,0,0,233],[13,17,0,0,0,0,202],[13,19,0,0,0,0,232],[13,23,0,0,0,0,251],[13,29,0,0,0,0,268],[17,19,0,0,0,0,319],[17,23,0,0,0,0,374],[17,29,0,0,0,0,447],[19,23,0,0,0,0,454],[19,29,0,0,0,0,595],[23,29,0,0,0,0,717],[23,29,1000,0,0,0,804],[23,29,2001,0,0,0,740],[23,29,3001,0,0,0,659],[23,29,4002,0,0,0,716],[19,29,826,0,0,0,539],[19,29,1653,0,0,0,564],[19,29,2479,0,0,0,647],[19,29,3306,0,0,0,575],[17,29,800,0,0,0,514],[17,29,1600,0,0,0,462],[17,29,2400,0,0,0,503],[19,23,655,0,0,0,480],[19,23,1311,0,0,0,469],[19,23,1966,0,0,0,489],[19,23,2622,0,0,0,430],[17,23,750,0,0,0,368],[17,23,1500,0,0,0,412],[13,29,700,0,0,0,266],[13,29,1400,0,0,0,304]];
for(const [a,b,h,,, ,L] of added){
 if(defects([3,5,a,b],3,L,h)!==L)throw Error("shifted four-miss certificate "+[a,b,h,L]);
}
const X=pack(base,extra.concat(added),100000);
if(JSON.stringify(X.map(x=>[x.a,x.b,x.P,x.v,x.rem,x.force,2*x.v*Math.floor(10005/x.P)]))!=="[[23,29,10005,40,36,792,80],[17,19,4845,22,13,906,88],[11,29,4785,22,18,916,88],[17,29,7395,34,17,918,68],[19,29,8265,40,4,968,80],[13,23,4485,22,8,984,88],[13,29,5655,30,18,1056,60],[17,23,5865,34,1,1158,68],[11,23,3795,22,8,1160,88],[13,19,3705,22,18,1180,88],[19,23,6555,40,9,1218,80],[13,17,3315,22,5,1330,132],[11,19,3135,22,18,1400,132],[7,29,3045,22,16,1440,132],[11,17,2805,22,14,1568,132],[7,23,2415,22,10,1824,176],[11,13,2145,22,12,2048,176],[7,19,1995,22,5,2210,220],[7,17,1785,22,1,2466,220],[7,13,1365,22,7,3226,308],[7,11,1155,22,12,3808,352]]")throw Error("packing");
if(X.some(({P,v})=>v>40||2*v*10005<80*P))throw Error("common affine slope");

```
