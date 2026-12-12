# Nine direct marks are necessary and sufficient for two wrong pentagon-bank reads

For the 25 edge sums at the four Hoffman–Singleton pentagon centers 0,1,2,3, the minimum number of extra direct vertex values needed to correct **two arbitrary wrong scalar readings uniformly at every prime or prime power** is **nine**. Use X-chart vertex indices

    5,6,7,8,9,10,11,12,13.

The binary lower bound is exact, and this bank passes all 46,376 four-erasure tests integrally. This extends [Gauss's three-erasure result](https://github.com/eliottcassidy2000/math/commit/2be03e72f4ab34bd3b5ef3911378af3971947c3f), and differs from a rational-rank-only decoder.

## Binary lower bound and finite multicover

Let L=ker_Z(A+3I), a saturated lattice of rank 21. Modulo two the matrix A+3I has rank 29, so its full binary kernel is exactly the reduction of L. Enumeration of its 2^21 vectors gives just 1,491 nonzero words of weight at most four on the 25 old reads: one of weight zero, 80 of weight two, 20 of weight three, 1,390 of weight four. (There are no of weight one.) A word of old-read weight w must receive at least 5−w marked vertices in its support. Words of old weight >=5 need no checks.

This is an exact multicover on 50 sites. In a search node select a requirement that still needs d sites. Branch over the first d selected sites inside its remaining support, excluding skipped sites before the last chosen site. This explores every possible final solution and never twice. Reject if fewer than d available sites remain or the budget is less than d. At budget eight the exact check visits 103,497 nodes and finds none. At budget nine it finds 80 binary-valid banks in 607,837 nodes, including the displayed one. Therefore no smaller bank can work at every prime.

## Integral upper bound

The 34-read bank contains [Fermat's certified integral basis](https://github.com/eliottcassidy2000/math/commit/2289198ed4716d9a0e230cb762bbd4b4201b2893) of 20 edge sums and X(1,0), index 5. Express the other 13 readings as integer combinations of that basis, giving a 13×34 parity-check matrix W with an identity on its nonbasis columns. For each four-erasure set J, the restriction W[:,J] must have rank four modulo every prime. This condition is also sufficient integrally by its maximal-minor gcd, and then gives recovery after four erasures over any prime power.

For each of the 46,376 choices of J, pick a nonzero binary minor, compute the corresponding integer determinant, and test full rank only at its prime factors. The largest chosen absolute determinant is 73. No prime test fails. This proves that the displayed nine marks suffice to correct two errors uniformly: any two candidate words that both differ from the received word in at most two positions would differ in at most four positions, which the four-erasure property forbids. The eighty-bank number above is binary only; no census of all-prime winners is claimed.

## Exact replay

Use the Hoffman–Singleton adjacency construction at the start of [Hadamard's replay](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f): H is the array of 50 adjacency lists and E is the sorted list of 175 physical edges. Run each block in its own scope with those arrays supplied. The second block uses a rational eigenbasis only to compute coefficients relative to the separately certified integral coordinate basis; it checks those coefficients are integral exactly.

### Binary minimum and census

```js

const M=H.map((r,i)=>r.reduce((s,j)=>s|1n<<BigInt(j),1n<<BigInt(i)));
let rank=0,piv=[];
for(let j=0;j<50;j++){
 const k=M.findIndex((v,i)=>i>=rank&&(v>>BigInt(j)&1n));
 if(k<0)continue;
 [M[k],M[rank]]=[M[rank],M[k]];
 for(let i=0;i<50;i++)if(i!==rank&&(M[i]>>BigInt(j)&1n))M[i]^=M[rank];
 piv.push(j);rank++;
}
const V=[];for(let j=0;j<50;j++)if(!piv.includes(j)){
 let v=1n<<BigInt(j);piv.forEach((p,i)=>{if(M[i]>>BigInt(j)&1n)v|=1n<<BigInt(p)});V.push(v);
}
if(rank!==29||V.length!==21)throw Error(rank);
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(i<j&&(i<4||j<4))E.push([i,j]);
function bit(x,i){return Number(x>>BigInt(i)&1n);}
const W=V.map(v=>E.reduce((s,[i,j],k)=>s|((bit(v,i)^bit(v,j))<<k),0));
function pc(x){x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0F0F0F0F,0x01010101)>>>24;}
const small=[],hist=Array(30).fill(0),wh=Array(26).fill(0);
const mark=[49,5,11,17];
const W4=V.map((v,i)=>mark.reduce((s,a,k)=>s|(bit(v,a)<<(25+k)),W[i]));
let b=0,r=0,x=0n;
for(let i=1;i<(1<<21);i++){
 const j=31-Math.clz32(i&-i);
 x^=V[j];b^=W[j];r^=W4[j];
 const p=pc(b);wh[p]++;hist[pc(r)]++;
 if(p<=4)small.push([x,5-p]);
}

const req=small.map(([v,k])=>[Number(v&0xffffffffn),Number(v>>32n),k]);
req.sort((a,b)=>b[2]-a[2]||pc(a[0])+pc(a[1])-pc(b[0])-pc(b[1]));
const bin=Array.from({length:51},(_,i)=>{let b=[1];for(let j=1;j<=10;j++)b.push(b[j-1]*(i+1-j)/j);return b;});
let nodes=0; const answers=[];
function solve(q,sl=0,sh=0,al=-1,ah=(1<<18)-1){
 nodes++;
 let best=Infinity,b=0,c=0,d=0;
 for(const [l,h,v] of req){
  const need=v-pc(l&sl)-pc(h&sh);
  if(need<=0)continue;
  const x=l&al,y=h&ah,a=pc(x)+pc(y);
  if(need>Math.min(a,q))return null;
  const score=bin[a][need];
  if(score<best){best=score;b=x;c=y;d=need;}
 }
 if(!d){answers.push([sl>>>0,sh]);return null;}
 function branch(L,H,r,tl,th,au,av){
  if(!r)return solve(q-d,sl|tl,sh|th,au&~tl,av&~th);
  while(L||H){
   let x=L&-L,y=0;
   if(x)L^=x;else{y=H&-H;H^=y;}
   if(pc(L)+pc(H)<r-1)return null;
   const u=branch(L,H,r-1,tl|x,th|y,au,av);
   if(u)return u;au&=~x;av&=~y;
  }
  return null;
 }
 return branch(b,c,d,0,0,al,ah);
}

solve(9);
const uniq=new Set(answers.map(a=>a.join(",")));
if(uniq.size!==answers.length)throw Error("duplicated");
const counts=Array(50).fill(0);
for(const [lo,hi] of answers)for(let i=0;i<50;i++)counts[i]+=i<32?(lo>>>i)&1:(hi>>>(i-32))&1;
console.log({count:answers.length,nodes,counts});

```

For the budget-eight exclusion, use the same search with solve(8) in place of solve(9); the answer list is empty. This alone rules out all smaller budgets.

### All-prime certificate for the winning bank

```js

function det(M){
 const A=M.map(r=>r.slice());let s=1n,p=1n,n=A.length;
 for(let k=0;k<n-1;k++){
  let i=k;while(i<n&&!A[i][k])i++;if(i===n)return 0n;
  if(i!==k){[A[k],A[i]]=[A[i],A[k]];s=-s;}
  const a=A[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(a*A[i][j]-A[i][k]*A[k][j])/p;
  p=a;
 }
 return s*A[n-1][n-1];
}
const Proj=H.map((r,i)=>H.map((_,j)=>BigInt(20*+(i===j)-10*+r.includes(j)+1)));
const R=Proj.map(r=>r.map(x=>Number((x+101n)%101n)));let rank=0,ind=[];
for(let j=0;j<50;j++){
 let k=rank;while(k<50&&!R[k][j])k++;if(k===50)continue;
 [R[rank],R[k]]=[R[k],R[rank]];let m=1;while(R[rank][j]*m%101!==1)m++;
 for(let i=rank+1;i<50;i++){const q=R[i][j]*m%101;
  for(let t=j;t<50;t++)R[i][t]=((R[i][t]-q*R[rank][t])%101+101)%101;
 }
 ind.push(j);rank++;
}
if(rank!==21)throw Error(rank);
const K=Proj.map(r=>ind.map(j=>r[j]));
const Edge=E.filter(e=>e.some(x=>x<=3));
const F=Edge.map(([u,v])=>K[u].map((x,j)=>x+K[v][j]));
for(let i=5;i<=13;i++)F.push(K[i]);
const seed=[0,2,3,4,5,8,9,10,11,12,13,15,16,17,18,20,21,22,23,24,25];
const Ref=seed.map(i=>F[i]),denom=det(Ref);
const used=new Set(seed), extra=F.flatMap((_,i)=>used.has(i)?[]:[i]);
const W=extra.map(i=>{
 const r=Array(F.length).fill(0n);r[i]=1n;
 for(let j=0;j<seed.length;j++){
  const a=-det(Ref.map((t,k)=>k===j?F[i]:t));
  if(a%denom)throw Error("nonintegral");
  r[seed[j]]=a/denom;
 }
 if(F[0].some((_,j)=>F.reduce((s,x,k)=>s+r[k]*x[j],0n)!==0n))throw Error("check row");
 return r.map(Number);
});
function pivot(js,p){
 const A=W.map(r=>js.map(i=>((r[i]%p)+p)%p)),R=A.map((_,i)=>i);
 let k=0;
 for(let j=0;j<js.length;j++){
  let i=k;while(i<A.length&&!A[i][j])i++;
  if(i===A.length)return null;
  [A[i],A[k]]=[A[k],A[i]];[R[i],R[k]]=[R[k],R[i]];
  let v=1;while(v*A[k][j]%p!==1)v++;
  for(let i=k+1;i<A.length;i++)if(A[i][j]){
   const a=A[i][j]*v%p;for(let t=j;t<js.length;t++)A[i][t]=((A[i][t]-a*A[k][t])%p+p)%p;
  }
  k++;
 }
 return R.slice(0,k);
}
const L=F.length, bad={},primes=new Set();let ct=0,proper=0,max=0;
for(let a=0;a<L;a++)for(let b=a+1;b<L;b++)for(let c=b+1;c<L;c++)for(let d=c+1;d<L;d++){
 const js=[a,b,c,d],R=pivot(js,2);
 if(!R)throw Error("binary failed");
 let D=Math.abs(Number(det(R.map(i=>js.map(j=>BigInt(W[i][j]))))));
 if(D>max)max=D;
 const S=[];
 for(let p=3;p*p<=D;p+=2)if(D%p===0){S.push(p);while(D%p===0)D/=p;}
 if(D>1)S.push(D);
 let ok=true;
 for(const p of S){primes.add(p);if(!pivot(js,p)){(bad[p]??=[]).push(js);ok=false;}}
 if(!ok)proper++;
 ct++;
}
console.log({ct,max,proper,primes:[...primes].sort((a,b)=>a-b),bad:Object.fromEntries(Object.entries(bad).map(([p,a])=>[p,[a.length,a[0]]]))});

```
