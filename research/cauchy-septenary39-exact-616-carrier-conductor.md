# The exact conductor on the 616-permutation Fano carrier

On the specific [616-permutation carrier](https://github.com/eliottcassidy2000/abstract-structures/blob/f8c631686415bbe2312c23f59777ff6d935ab7e3/abstract-concepts/septenary39-minimum-lift-support-cofinite-616.md), keep invariance under the [named Singer normalizer of order 21](https://github.com/eliottcassidy2000/math/blob/b1000ed3d2dea63b301f2f6070b2c3d318832b4d/research/weil-septenary39-explicit-nonnegative-lifts-from-fourteen.md). The **exact positive scales are 8, 12, and every integer from 14 on**. The conductor is exactly 14, and the first odd scale is 15. If permutation repetition is disallowed, there is **exactly one positive lift**, at scale 8, on the same carrier under the same symmetry. This does not affect the free-support normalizer threshold of 3 or the open unrestricted width-39 problem.

## Exhaustive residual sieve

There are 40 named permutation orbits. Each variable is the multiplicity of an orbit. Its upper bound is the least floor of target/column over nonzero cells; take the smaller of this and one for the distinct-row problem. Every bound at the tested scales is less than 1009. Use Gaussian elimination modulo 1009, preserving all 1,225 equations via merging identical coefficient–demand rows. In the positive problem 25 pivots leave 15 free variables. For each pivot, store the modular sumset of its allowed values plus the contributions of the remaining free variables. These tests only prune assignments that cannot satisfy a necessary row congruence. At a leaf each pivot residue determines at most one integer value in its allowed interval. Check all original equations exactly, never using modular agreement alone for acceptance.

The search excludes scales 1–7, 9–11 and 13 with respectively 1, 1, 505, 241, 585, 14,249, 18,750, 274,333, 502,358, 603,753 and 9,155,606 nodes. Known positive witnesses at 8 and 12 are verified below, and the eight consecutive scales from 14 through 21 follow by using the published seeds. Adding copies of scale 8 covers every higher scale. For zero-one coefficients the support size gives 39d≤616, hence d≤15, so the entire simple census has only 15 scales to test. At scale 8 there is only one distinct-row solution, checked on all triple cells.

The [490-row residual sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/f84455cfe846c8c7b3449195e7f559400812b179/abstract-concepts/septenary39-normalizer-positive-minimum-on-490-row-pools.md) supplies the integer filtering method. The [short-cycle fiber ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md) suggests holding the carrier fixed before comparing attainable scales; [joint-switch legality](https://github.com/eliottcassidy2000/math/blob/b45b1f749b360a9bb963d090e3b4429a8b1531c9/research/erdos600_degree_eight_order_twenty_contact_certificate_20261214.md) suggests replaying actual named capacities after passing all projected tests; [sparse exact target banks](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md) motivates keeping only the residual free variables.

## Replay
```js
const V=[1,2,3,4,5,6,7], T=[];
const dot=(x,y)=>{let z=x&y;z^=z>>2;z^=z>>1;return z&1;};
const idx=A=>A.reduce((n,x)=>n|1<<(x-1),0);
for(const a of V)for(const b of V)for(const c of V)if(a<b&&b<c)T.push([a,b,c]);
const ID=new Map(T.map((S,i)=>[idx(S),i]));
const desired=new Uint8Array(35*35).fill(1);
for(const [j,S] of T.entries()){
 if(!(S[0]^S[1]^S[2])){
  const u=V.find(x=>S.every(y=>!dot(x,y)));
  for(const [k,R] of T.entries())if(!R.includes(u)&&!(R[0]^R[1]^R[2]))desired[35*j+k]++;
 }else{
  const L=Array.from({length:4},()=>[]);
  for(const v of V)L[S.filter(i=>!dot(i,v)).length].push(v);
  desired[35*j+ID.get(idx(L[2]))]++;
  for(const a of L[1])for(const b of L[1])if(a<b)desired[35*j+ID.get(idx([L[0][0],a,b]))]++;
 }
}
const g=V.map(x=>(x&1?2:0)^(x&2?4:0)^(x&4?3:0));
const gi=V.map(x=>g.indexOf(x)+1);
const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
const apply=P=>gi.map(x=>gt[P[x-1]-1]);
const perms=[];function perm(R,A){if(!A.length){perms.push(R);return;}for(const x of A)perm([...R,x],A.filter(y=>y!==x));}perm([],V);
const cells=P=>T.map((S,j)=>35*j+ID.get(idx(S.map(x=>P[x-1]))));
const sr="2143576 6542713 1234567 5637214 1237564 5271346 1672435 5634217 1257634 5216347 1657432 7364152 1256437 5214637 1347562 5741326 1742635 7416253 1367452 5764321 1347256 5742361 1745236 5342167 1234675 5276413 1673542 5631724 3124675 7526413 7163542 3561724 1432765 5473216 1472563 5431276 1254637 1657342 5617324 3724651".split(" ");
const sc=[[8,"2211111111111100002211110000000000000000"],[12,"3311222211110000004411110000000000001111"],[14,"3112232211221110001521110000000000011011"],[15,"3313223221011101016401011100000000100120"],[17,"3114332221212211103511100100000110010002"],[18,"2012343311222221113710000000000011121011"],[19,"2213433321012201008601111100000001310111"],[21,"2220443401211110105710100011111111012102"]];
const VV=(a,b,c)=>V.map(x=>(x&1?a:0)^(x&2?b:0)^(x&4?c:0));
const gens=[VV(2,4,3),VV(1,4,6)], H=[V], hv=new Set([V.join()]);
for(const h of H)for(const g of gens){
 const q=h.map(x=>g[x-1]), k=q.join();
 if(!hv.has(k)){H.push(q);hv.add(k);}
}
if(H.length!==21)throw Error("subgroup");
const act21=(P,g)=>{
 const gi=V.map(x=>g.indexOf(x)+1);
 const gt=V.map(x=>V.find(y=>V.every(z=>dot(y,g[z-1])===dot(x,z))));
 return gi.map(x=>gt[P[x-1]-1]);
};
const so=sr.map(p=>[...new Set(H.map(g=>act21([...p].map(Number),g).join("")))]);
const sp=so.flat();
if(so.length!==40||sp.length!==616||new Set(sp).size!==616)throw Error("carrier");

const B=so.map(Z=>({key:Z[0],orbit:Z,col:new Uint8Array(1225)}));for(const b of B)for(const z of b.orbit)for(const k of cells([...z].map(Number)))b.col[k]++;
const rowRep=[];const Sseen=new Set();
for(let j=0;j<1225;j++){
 const k=desired[j]+':'+B.map(x=>x.col[j]).join();
 if(!Sseen.has(k)){rowRep.push(j);Sseen.add(k);}
}
const TT=rowRep.map(j=>desired[j]),XX=B.map(x=>[x.orbit.length,rowRep.map(j=>x.col[j])]);
function bound(U,d,binary=false){
const p=1009,n=U.length,A=TT.map((y,i)=>U.map(j=>XX[j][1][i]).concat(d*y));
const cap=U.map(j=>TT.reduce((m,y,i)=>XX[j][1][i]?Math.min(m,Math.floor(d*y/XX[j][1][i])):m,binary?1:500));
const mod=x=>(x%p+p)%p, iv=x=>{let y=1;while(x*y%p!==1)y++;return y;};
const piv=[],free=[];let r=0;
for(const j of cap.map((_,i)=>i).sort((i,j)=>cap[j]-cap[i])){
const e=A.findIndex((b,k)=>k>=r&&b[j]);if(e<0){free.push(j);continue;}
[A[r],A[e]]=[A[e],A[r]];const y=iv(A[r][j]);A[r]=A[r].map(x=>x*y%p);
for(let i=0;i<A.length;i++)if(i!==r&&A[i][j]){const t=A[i][j];A[i]=A[i].map((x,k)=>mod(x-t*A[r][k]));}
piv.push(j);r++;
}
if(A.slice(r).some(b=>b[n]))return {nodes:0,sol:null};
free.sort((a,b)=>cap[b]-cap[a]);const F=free.length;
const M=(1n<<BigInt(p))-1n, bit=Array.from({length:p},(_,x)=>1n<<BigInt(x));
const ok=Array.from({length:F+1},()=>Array(r).fill(0n));
for(let i=0;i<r;i++)ok[F][i]=(1n<<BigInt(cap[piv[i]]+1))-1n;
for(let k=F-1;k>=0;k--)for(let i=0;i<r;i++){
 const y=ok[k+1][i],a=A[i][free[k]];let s=0n;
 for(let h=0;h<=cap[free[k]];h++){const j=BigInt(a*h%p);s|=((y<<j)|(y>>BigInt(p-Number(j))))&M;}
 ok[k][i]=s;
}
const x=Array(n).fill(0), v=A.slice(0,r).map(b=>b[n]);let nodes=0; const all=[];
function f(k){
 nodes++;
 for(let i=0;i<r;i++)if(!(ok[k][i]&bit[mod(v[i])]))return null;
 if(k===F){for(let i=0;i<r;i++)x[piv[i]]=mod(v[i]);if(TT.every((a,i)=>d*a===U.reduce((s,u,k)=>s+x[k]*XX[u][1][i],0))){const found=x.map((h,k)=>[B[U[k]].key,h]).filter(q=>q[1]);all.push(found);if(!binary)return found;}return null;}
 const j=free[k],sv=v.slice();
 for(let h=0;h<=cap[j];h++){x[j]=h;const w=f(k+1);if(w)return w;for(let i=0;i<r;i++)v[i]-=A[i][j];}
 for(let i=0;i<r;i++)v[i]=sv[i];return null;
}
const sol=f(0);return {nodes,sol,r,F,all};
}

const U=B.map((_,j)=>j);
const singles=Array.from({length:15},(_,i)=>bound(U,i+1,true).all);
if(singles.map(a=>a.length).join()!=="0,0,0,0,0,0,0,1,0,0,0,0,0,0,0")throw Error("simple census");
const d8=8;
function verify(d,S){
 const cnt=new Int32Array(1225);let mass=0;
 for(const [key,m] of S){const b=B.find(y=>y.key===key);mass+=b.orbit.length*m;for(let k=0;k<1225;k++)cnt[k]+=b.col[k]*m;}
 if(mass!==39*d||cnt.some((x,k)=>x!==d*desired[k]))throw Error("expanded witness "+d);
}
verify(d8,singles[7][0]);
for(const [d,w] of sc)verify(d,B.flatMap(({key},i)=>+w[i]?[[key,+w[i]]]:[]));
const rows=[];
for(let d=1;d<=13;d++){
 const q=bound(U,d);rows.push(q.nodes);if(Boolean(q.all.length)!==[8,12].includes(d))throw Error("unexpected scale "+d);
}

```
