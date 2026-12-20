# Early exact rows in the large-excursion family: optimal arithmetic panels

Use the first 262,144 half-gaps after 3 with the standard same-parity bands (1 and 2 fixed), both endpoint primes, and tests at **3 and 5**. Every nonempty excursion away from the reference cumulative shift must edit at least **four** raw half-gaps. The target here is equality of the **whole integer row** at a named deadline. It is not simply a binary cap, and these smaller wheels are not claimed to handle two-edit excursions.

[Euler's one-read result](https://github.com/eliottcassidy2000/math/blob/26b99b55d666e18fe5875ef2e8f58987113ac1a8/research/euler-gilbreath-large-excursions-one-query-row85.md) reaches row 84. **No gap read is needed at row 68: one extra prime, 7, suffices.** The same panel is sharp at row 68. Two added primes reach row 67 but cannot reach 66. Three reach 56 but not 55, and four reach 46 but not 45.

| Deadline | Late local completions | Minimum extra prime tests | One minimum panel with smallest possible largest prime | Minimum named gap reads using only 3 and 5 |
|---:|---:|---:|---|---:|
| 87 | 0 | 0 | None | 0 |
| 84 | 4 | 1 | 7 | 1 |
| 83 | 39 | 1 | 7 | 2 |
| 68 | 53 | 1 | 7 | 5 |
| 67 | 72 | 2 | 7, 23 | 9 |
| 66 | 73 | 3 | 7, 11, 17 | 10 |
| 56 | 112 | 3 | 7, 11, 17 | 20 |
| 55 | 122 | 4 | 7, 11, 13, 17 | 23 |
| 46 | 363 | 4 | 7, 11, 17, 19 | 51 |
| 45 | 374 | 5 | 7, 11, 17, 19, 31 | 54 |
| 40 | 616 | 5 | 7, 19, 23, 43, 59 | 83 |
| 39 | 842 | 6 | 7, 11, 43, 59, 1367, 2549 | 96 |
| 36 | 1016 | 7 | 7, 11, 13, 19, 59, 293, 587 | 116 |

A “test at p” here is a divisibility check at each proposed prime position, not one physical gap read. These are two different observation costs. With a declared artificial price of 2 per extra prime and 1 per exact gap, the sharp cost at row 66 is **5**: add 7 and 17 and check the observed gap at raw index 152542. At row 46 it is **7**: add 7, 11 and 19 and check raw index 73694. As another example, the minimum **number** of primes at row 67 is two and their least maximum is 23; paying for a third at row 66 lowers the max to 17. The minimum maximum under a *fixed* cardinality budget is a different function.

## Exact reduction, including interacting excursions

Use the full [Gauss component replay](https://github.com/eliottcassidy2000/math/blob/03dea55f90d604a511aefd285e734b8b1b4ffbaf/research/gauss-gilbreath-row110-arbitrary-large-primitive-excursion-composition.md): enumerate every locally compatible combination inside each padded component. Their original intervals are disjoint, but their difference cones can meet; we fold the combined raw edits and record its first matching row. Different padded components are independent in the full difference array through 87. A bad local selection is itself an admissible full alternative when all other components are empty. Consequently the following hitting-set equivalence is both necessary and sufficient, not just a covering heuristic.

For each local selection that lasts beyond the deadline, factor every moved candidate prime position that is composite. The complete list of its prime factors gives all wheel tests capable of rejecting it, allowing **arbitrary** primes. In the hybrid model append all changed raw addresses, since reading the reference magnitude at any such address rules it out. Each bad selection must have at least one named rejection. Restrict candidate primes to a cap only for the smallest-maximum calculation. Drop a superset rejection list whenever a contained list remains, and drop a test when another test of at most its price rejects all the same alternatives (break exact ties deterministically). Branch on the remaining shortest list; pairwise-disjoint surviving lists yield an additive lower bound. Check the returned panel against every bad original selection.

Example: the four edits at 73694–73697 die at 67 and are rejected only by the primes {17,59,269,3229,3469,15817}. They survive 7 and 23. At row 46 the raw edit set {107563,107564,107566,107569} still survives {7,11,17,19}, proving that the corresponding panel cannot go one row earlier without a change. These are wheel-compatible alternative gaps, not alternate consecutive primes.

## Archive ledger

- [Separate Pascal budgets](https://github.com/eliottcassidy2000/math/commit/27fb699241c80187cfc156ebb2af01a8bbdba404) motivates keeping deadline, number of tests, and largest modulus separate; its binary height formula does not give the arithmetic panel.
- [AMM pointwise deadlines](https://github.com/eliottcassidy2000/math/commit/533772a095db25ca40f25b19705d7c1898b785fb) distinguishes an optimum for each deadline from a single construction attaining them all. Here the row-67 small panel need not sit inside the row-66 small panel.
- [Guarded tournament fibres](https://github.com/eliottcassidy2000/math/commit/e66b8e104e4c91bcdee18bf5caeb3d3ccc28e0c7) keeps the named guard that makes a conversion valid. Here the guards are actual factors at named reconstructed positions; the Hamiltonian counts do not give the factor sets.
- The atlas [guarded computation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-computation) suggests recording the guard and exact scope. Here the large-excursion promise is essential; the unrestricted seed results are not being shortened to row 46.

## Replay

```js
const x=new Function(`


const N=262144,D=110,F=new Uint8Array(4000001),p=[];
for(let v=2;v<F.length&&p.length<N+2;v++)if(!F[v]){p.push(v);for(let z=v*v;z<F.length;z+=v)F[z]=1;}
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){let a=R[t-1];R.push(Uint8Array.from({length:a.length-1},(_,i)=>Math.abs(a[i]-a[i+1])));}

const delta=x=>x<3?0:((Math.floor((x-3)/2)&1)?-2:2),d=Int8Array.from(R[0],delta);

const Q=[3,5];let active=[],maxActive=0,maxShift=0,maxSpan=0,closed=0;
const counts={},pieces=[];
function allowed(i,H){const v=p[i+2]+4*H;return Q.every(q=>v===q||v%q);}
for(let i=0;i<N;i++){
 const next=[],s=d[i]/2;
 for(const {H,edits} of active){
  if(allowed(i,H))next.push({H,edits});
  if(s){
   const k=H+s;
   if(k&&allowed(i,k))next.push({H:k,edits});
   if(k&&allowed(i,k))next.at(-1).edits=[...edits,i];
   if(!k){
    const n=edits.length+1;counts[n]=(counts[n]??0)+1;maxSpan=Math.max(maxSpan,i-edits[0]);closed++;
    if(n>=4)pieces.push([...edits,i]);
   }
  }
 }
 if(s&&allowed(i,s))next.push({H:s,edits:[i]});
 active=next;maxActive=Math.max(maxActive,active.length);for(const r of active)maxShift=Math.max(maxShift,Math.abs(r.H));
 if(active.length>200000)throw Error("too many");
}


const R0=R[0];for(let t=111;t<=112;t++){const A=R.at(-1);R.push(A.slice(1).map((v,i)=>Math.abs(v-A[i])))}
function replay(edits,T=112, trace=false){
 let a=edits[0],b=edits.at(-1),v=Int16Array.from(R0.subarray(a,b+1));for(const j of edits)v[j-a]+=d[j];
 let path=[],wall=0,seed=0,binary=0;
 for(let t=0;t<=T;t++){
 if(trace){let xx=[];for(let z=a;z<=b;z++)if(v[z-a]!==R[t][z])xx.push(z);path.push(xx);}
 if(!a&&v[0]>1)wall++;
 if(t===110)for(let z=a;z<=b;z++)if(v[z-a]!==R[t][z])seed++;
 if(t===112)for(let z=a;z<=b;z++)if(v[z-a]>1)binary++;
 if(t===T)break;
 let L=Math.max(0,a-1),U=Math.min(b,N-t-2),A=R[t],B=R[t+1],l=U+1,r=L-1,w=new Int16Array(U-L+1);
 for(let z=L;z<=U;z++){const x=z>=a?v[z-a]:A[z],y=z+1<=b?v[z+1-a]:A[z+1];const val=w[z-L]=Math.abs(x-y);if(val!==B[z]){l=Math.min(l,z);r=z;}}
 if(r<l)return {death:t+1,path,wall,seed,binary};
 a=l;b=r;v=w.subarray(l-L,r-L+1);
 }
 return {death:T+1,path,wall,seed,binary};
}
pieces.sort((a,b)=>a[0]-b[0]);let P=pieces.map(x=>({x,a:x[0],b:x.at(-1)}));

let clusters=[],B=[],last=-1;
for(const x of P){if(x.a>last+87&&B.length){clusters.push(B);B=[];}B.push(x);last=B.length===1?x.b:Math.max(last,x.b);}if(B.length)clusters.push(B);

let mult={},maxGlobal=0;let total=1n, hist={}, worst=0, witness=null,bad=[],height=0, maxSelected=0;
let profiles=[],mean=0,variance=0,top=1n;
for(const C of clusters){let records=[{ed:[],death:0}];let ct=[1],dead=new Int32Array(88);dead[0]=1;
 let num=1,kmax=0;
 function run(from,prev,ed,k){
 for(let j=from;j<C.length;j++){const x=C[j];if(x.a<=prev)continue;
 let z=ed.concat(x.x),v=replay(z,87);num++;ct[k]=(ct[k]??0)+1;dead[v.death]++;records.push({ed:z,death:v.death});kmax=Math.max(kmax,k);hist[k]=(hist[k]??0)+1;maxSelected=Math.max(maxSelected,k);
 if(v.death>worst){worst=v.death;witness=z;}
 if(v.wall||v.death>87)bad.push(z);
 run(j+1,x.b,z,k+1);
 }
 }
 run(0,-1,[],1);profiles.push({ct,dead:[...dead],num,records});let m=ct.reduce((s,v,i)=>s+i*v,0)/num;mean+=m;variance+=ct.reduce((s,v,i)=>s+i*i*v,0)/num-m*m;top*=BigInt(ct.at(-1));total*=BigInt(num);maxGlobal+=kmax;mult[num]=(mult[num]??0)+1;
}
if(p.at(-1)!==3681151 || R.some(a=>a[0]>1) || R[112].some(v=>v>1) ||
   pieces.length!==2279 || clusters.length!==759 || bad.length || worst!==87 ||
   maxGlobal!==1149 || Object.values(hist).join()!=="2279,2488,1286,519,170,19")
  throw Error("certificate failed");

const list=profiles.filter(o=>o.dead[87]);if(list.length!==1)throw Error("cluster");
const {records}=list[0],supp=[...new Set(records.flatMap(r=>r.ed))].sort((a,b)=>a-b);
const guards=supp.filter(j=>records.filter(r=>r.death===87).every(r=>r.ed.includes(j)));
const at86=profiles.filter(o=>o.dead[86]).map(o=>o.dead[86]);
const maxima=profiles.map(q=>Math.max(...q.records.map(r=>r.death)));
const other=Math.max(...profiles.filter(x=>x!==list[0]).flatMap(x=>x.records.map(r=>r.death)));
if(guards.join()!=="141883,141884,141885,141886"||records.length!==8||records.filter(r=>r.death===87).length!==4||other!==84)throw Error({guards,other});


function factor(x){const z=[],v=x;for(let q=2;q*q<=x;q++)if(x%q===0){z.push(q);while(x%q===0)x/=q;}if(x>1&&x<v)z.push(x);return z;}
function rejection(ed){let t=0,h=0;const u=new Set();for(let i=ed[0];i<=ed.at(-1);i++){if(ed[t]===i){h+=2*d[i];t++;}if(h)for(const q of factor(p[i+2]+h))u.add(q);}return [...u].sort((a,b)=>a-b);}
const cases=profiles.flatMap(x=>x.records.filter(q=>q.death).map(q=>({d:q.death,ed:q.ed,p:rejection(q.ed)})));
const histD={};for(const r of cases)histD[r.d]=(histD[r.d]??0)+1;
return {cases,histD};`)();
function normal(L){
 const c=[...new Map(L.map(a=>[a.join(),a])).values()].sort((a,b)=>a.length-b.length);
 let out=[];for(const r of c)if(!out.some(s=>s.every(p=>r.includes(p))))out.push(r);return out;
}
function solve(rows,cap,upper=200,optCost=()=>1){
 let L=normal(rows.map(a=>a.filter(p=>p>9e6||p<=cap)));
 if(L.some(a=>!a.length))return null;
 const universe=[...new Set(L.flat())],inc=new Map();
 for(const p of universe)inc.set(p,L.reduce((m,a,i)=>a.includes(p)?m|(1n<<BigInt(i)):m,0n));
 const allow=new Set(universe.filter(p=>!universe.some(q=>p!==q&&optCost(q)<=optCost(p)&&(inc.get(p)&inc.get(q))===inc.get(p)&&(inc.get(p)!==inc.get(q)||optCost(q)<optCost(p)||q<p))));
 L=normal(L.map(r=>r.filter(p=>allow.has(p))));
 let best=null,bestC=upper,calls=0;const memo=new Map();
 function run(L,P,c){
  calls++;
  if(!L.length){if(c<=bestC){best=P;bestC=c-1;}return;}
  if(c>=bestC+1)return;
  const key=L.map(x=>x.join(",")).join("|");
  if((memo.get(key)??Infinity)<=c)return;memo.set(key,c);
  const used=new Set();let lb=0;for(const a of L)if(!a.some(x=>used.has(x))){lb+=Math.min(...a.map(optCost));a.forEach(x=>used.add(x));}
  if(lb+c>bestC)return;
  const cnt=new Map();for(const a of L)for(const p of a)cnt.set(p,(cnt.get(p)??0)+1);
  for(const p of L[0].slice().sort((p,q)=>cnt.get(q)/optCost(q)-cnt.get(p)/optCost(p)))run(L.filter(a=>!a.includes(p)),[...P,p],c+optCost(p));
 }
 run(L,[],0);return best?{p:best.sort((a,b)=>a-b),cost:bestC+1,calls}:null;
}
function frontier(cases,depths){
 return depths.map(d=>{
   const X=cases.filter(x=>x.d>d),L=X.map(x=>x.p);
   const opts=solve(L,Infinity);
   if(!opts)throw Error(d);
   const caps=[0,...new Set(L.flat())].sort((a,b)=>a-b);let l=0,r=caps.length-1;
   while(l<r){const m=(l+r)>>1;if(solve(L,caps[m],opts.cost))r=m;else l=m+1;}
   const H=X.map(x=>[...x.p,...x.ed.map(i=>i+1e7)]);
   const M=solve(H,Infinity), M5=solve(H,5), M47=solve(H,47), Mtie=solve(H,Infinity,200,x=>x>9e6?1:2);
   const sharp=solve(L,caps[l],opts.cost);return {d,bad:X.length,rawSets:normal(L).length,mods:sharp.p,cap:caps[l],cost:opts.cost,calls:opts.calls,hybrid:M.p,readsOnly:M5.p.map(x=>x-1e7),under47:M47.p,weighted:Mtie.p};
 });
}
const rows=frontier(x.cases,[87,84,83,68,67,66,56,55,46,45,40,39,36]);
console.log(rows);
for(const r of rows){
 const late=x.cases.filter(x=>x.d>r.d);if(late.some(x=>!x.p.some(p=>r.mods.includes(p))))throw Error(r);
 if(r.cost&&solve(late.map(x=>x.p),Infinity,r.cost-1))throw Error("not minimal");
}
```
