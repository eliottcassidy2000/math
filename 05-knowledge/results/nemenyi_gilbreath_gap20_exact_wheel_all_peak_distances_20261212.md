# The 127 wheel recovers all 130 cross-component peak distances

In the one-orientation marked gap-20 residue bank, restrict the physical exchange graph to exact wheel images that retain all six bases and have at least 198 sites. A move is a single insertion, deletion, or swap. For each pair of 200-site peaks in opposite components, additionally require that every intermediate board enter the binary rows no later than the slower endpoint.

**The wheel through 127 attains all 130 unrestricted shortest-distance bounds simultaneously under these restrictions. So does the much smaller wheel built by adding only primes 103 and 127 to the wheel through 89.** If the two peaks differ by (d) sites each way, their distance is exactly (d+2). The distance histogram is four at distance 5, 36 at distance 6, and 90 at distance 7. Exactly 100, 25 and 5 pairs are in depth-budget classes 13, 15 and 16 respectively; every pair in each class hits its bound.

The lower bound holds already in the [larger residue-admissible graph](https://github.com/eliottcassidy2000/math/commit/f1f1efc0c165e81f680bd5138dbc54ee235923d3). This result shows that restricting to whole CRT survivors through 127 costs no extra moves for *any* cross-component pair, beyond the unavoidable two-site retreat. It also extends [the first-connection result through 127](https://github.com/eliottcassidy2000/math/commit/f02fb22925c2dd6caf5b9a7b18a301f623882dde) from existence of a bridge to the entire cross-component distance profile. By that result, no smaller prime-prefix wheel connects the two components while retaining all six bases at the same site floor, even without a depth budget.

## Exact replay

Begin with [the wheel ledger through 89](https://github.com/eliottcassidy2000/math/commit/f98f5fc57defe627398313f98513ded3729a693d). At each subsequent prime union one residue class into the omission mask. Drop a state as soon as a base is hit or more than ten sites are omitted. Both conditions are irreversible under union. The empty class is available at every extra prime, so old masks persist. There are exactly 57,291 all-six-base masks at the site floor through 127. The smaller two-prime extension uses just 24,540 masks and attains the identical profile. The only other two-prime addition through 127 that even connects the components is {109,127}, by the linked first-connection result, but it cannot connect them at depth 13. Thus {103,127} is the unique two-prime extension through 127 that preserves the whole profile.

For each of the three depth caps, build a fresh graph by indexing each omission mask (M) by its one-element-deleted faces. A face that is present as a graph vertex gives an insertion or deletion. Distinct masks sharing a face of the same size differ by a swap. The graph is undirected. In breadth-first search each face bucket needs expansion only once: its first expansion comes from a vertex at minimum possible distance to that bucket, and all undiscovered masks of the bucket are one further move away. Verify distances from each of the five marked peaks against the lower bound for all opposite peaks for which that cap is exactly the slower endpoint's depth.

Prime occurrences are not asserted. A route is a sequence of exact survivor supports, not a single prime progression changing one physical site at a time.

```js
const core=[0,5,12,14,23,24,33,35,44,45,54,63,72,80,87,92,99,105,110,117,120,122,129,138,143,149,158,165,168,170,177,182,183,189,198,203,204,210,219,224,227,233,234,239,248,254,255,260,269,278,285,294,302,309,318,327,333,338,347,348,354,357,362,369,375,380,387,390,392,399,408,413,423,428,437,444,450,455,462,465,467,474,483,492,500,509,518,525,533,549,554,569,578,585,593,600,605,612,618,623,630,633,639,644,653,660,662,663,668,675,683,690,695,698,704,707,714,717,725,728,737];
const left=[263,275],right=[[540,560],[540,564],[542,560]];
const ps=[];for(let q=2;q<=3000;q++)if(ps.every(p=>q%p))ps.push(q);
const sort=a=>a.sort((x,y)=>x-y);
const sites=(x,y)=>sort([...core,x,...y]);
const word=s=>s.slice(1).map((v,i)=>String.fromCharCode(48+v-s[i])).join("");
const rp=w=>[...w].reverse().join("");
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function literal(w,j=w.length-1){let a=[...w].map(c=>c.charCodeAt(0)-48);while(j--)a=diff(a);return a;}
function holes(s,q){return q-new Set(s.map(x=>x%q)).size;}
const admissible=s=>ps.every(q=>q===2||q>s.length||holes(s,q)>0);
const S=left.flatMap(x=>right.map(y=>sites(x,y))),A=S.map(word),W=A.concat(A.map(rp));

const U0=Array.from({length:738},(_,i)=>i);
const holeset=(set,p)=>{const a=new Set(set.map(x=>x%p));return Array.from({length:p},(_,j)=>j).filter(r=>!a.has(r));};
const forced=ps.filter(p=>p>2&&holeset(S[0],p).length===1);
const U=U0.filter(x=>forced.every(p=>x%p!==holeset(S[0],p)[0]));
const R=ps.filter(p=>p>2&&p<=U.length&&holeset(U,p).length===0);

const M=S.map(s=>new Set(s));
const ids=U.map((_,i)=>1n<<BigInt(i)), packed=S.map(s=>{
 const a=new Set(s);return U.reduce((x,u,i)=>a.has(u)?x|ids[i]:x,0n);
});
const pop=b=>{let n=0;for(;b;b&=b-1n)n++;return n;};
const WW=R.map(p=>Array.from({length:p},(_,j)=>U.reduce((m,i,k)=>i%p===j?m|ids[k]:m,0n)));
function omissions(k){
 const B=new Set();
 function go(i,m){
  if(pop(m)>k||packed.every(s=>(s&m)!==0n))return;
  if(i===WW.length){B.add(m);return;}
  for(const a of WW[i])if(packed.some(s=>(s&(m|a))===0n))go(i+1,m|a);
 }
 go(0,0n);
 return B;
}
function full(k){
 const D=omissions(k), E=new Set();
 const keep=m=>packed.some(s=>(s&m)===0n);
 function ext(i,m,n){
  if(n===0){E.add(m);return;}
  for(;i<U.length;i++)if(!(m&ids[i])&&keep(m|ids[i]))ext(i+1,m|ids[i],n-1);
 }
 for(const d of D)ext(0,d,k-pop(d));
 return E;
}

const p32=Array.from({length:7},(_,j)=>U.map((_,i)=>i>>5===j?1<<(i&31):0));
const a=new Int32Array(208);
function entry(m){
 let n=0,prev=-1,H=0;
 for(let j=0,q=m;j<7;j++,q>>=32n){
  const b=Number(q&4294967295n);
  for(let i=32*j;i<Math.min(U.length,32*(j+1));i++)if(!(b&p32[j][i])){
   if(prev>=0){a[n++]=U[i]-prev;H|=a[n-1];}prev=U[i];
  }
 }
 for(let d=0;;d++){
  if(H<2)return d;
  H=0;n--;
  for(let i=0;i<n;i++){const x=a[i]-a[i+1];a[i]=(x^(x>>31))-(x>>31);H|=a[i];}
 }
}

const primes=ps.filter(p=>p>2&&p<=89);
let ledger=new Map([[0n,1n]]);
const trace=[];
for(const p of primes){
 const masks=Array(p).fill(0n);for(let i=0;i<U.length;i++)masks[U[i]%p]|=ids[i];
 const from=Array.from({length:p},(_,j)=>j).filter(j=>S.some(q=>q.every(x=>x%p!==j)));
 const next=new Map();
 for(const [m,w] of ledger)for(const j of from){
   const v=m|masks[j];if(pop(v)>10||packed.every(x=>(x&v)!==0n))continue;
   next.set(v,(next.get(v)||0n)+w);
 }
 ledger=next;trace.push([p,ledger.size]);
}

function run(extraPrimes, expectedStates){

const mark=ids[U.indexOf(39)];
const key=b=>b.toString(36), dCache=new Map();
function d(m,k){if(!dCache.has(k))dCache.set(k,entry(m));return dCache.get(k);}
const peak=[...ledger.keys()].filter(m=>pop(m)===8);
const L=peak.filter(m=>m&mark),Rpeak=peak.filter(m=>!(m&mark));
const P=[];for(const a of L)for(const b of Rpeak)P.push({a,b,limit:Math.max(entry(a),entry(b)),target:pop(a&~b)+2});
const allSix=packed.reduce((m,s)=>m|s,0n);
function stats2(W,cp) {
 const optimum=[0,0,0], seen=[0,0,0], infinity=999;
 for(const [t,lim] of [13,15,16].entries()) {
  const A=[...W.entries()].filter(([k,m])=>d(m,k)<=lim);
  const row=new Map(A.map(([k],i)=>[k,i])), fac=new Map(), local=A.map(()=>[]);
  for(let i=0;i<A.length;i++)for(let b=A[i][1];b;b&=b-1n){
   const fk=key(A[i][1]^(b&-b));
   if(!fac.has(fk))fac.set(fk,[]);
   fac.get(fk).push(i);local[i].push(fk);
  }
  for(const a of L){
   const Q=P.filter(x=>x.a===a&&x.limit===lim);
   if(Q.length===0)continue;
   const start=row.get(key(a)), visited=new Map([[start,0]]), used=new Set(), queue=[start];
   for(let j=0;j<queue.length;j++){
    const i=queue[j], k=A[i][0], nd=visited.get(i)+1;
    const push=x=>{if(!visited.has(x)){visited.set(x,nd);queue.push(x);}};
    if(fac.has(k)&&!used.has(k)){for(const x of fac.get(k))push(x);used.add(k);}
    for(const f of local[i]){
     if(row.has(f))push(row.get(f));
     if(!used.has(f)){for(const x of fac.get(f))push(x);used.add(f);}
    }
   }
   for(const x of Q) {
    const n=visited.get(row.get(key(x.b)))??infinity;
    if(n<x.target)throw Error("contradicts lower bound");
    if(n!==infinity)seen[t]++;
    if(n===x.target)optimum[t]++;
    if(cp===127)x.firstDistance=n;
    if(n===x.target&&!x.p)x.p=cp;
   }
  }
 }
 return {cp,n:W.size,seen,optimum};
}
let W3=new Map([...ledger.keys()].filter(m=>!(m&allSix)).map(m=>[key(m),m]));
const trace3=[];
for(const cp of extraPrimes){
 const cl=Array(cp).fill(0n);for(let i=0;i<U.length;i++)cl[U[i]%cp]|=ids[i];
 if(!cl.includes(0n))throw Error("no empty");
 const next=new Map(W3), grow=[...W3.values()].filter(m=>pop(m)<10);
 for(const a of cl)if(a&&!(a&allSix)&&pop(a)<=10)for(const m of grow){
  const v=m|a;if(pop(v)<=10)next.set(key(v),v);
 }
 W3=next;
 if(cp>=127){const s=stats2(W3,cp);trace3.push(s);if(s.optimum.reduce((a,b)=>a+b,0)===130)break;}
}
const pairHist={}, maxHist={};for(const x of P){
 pairHist[x.p]=(pairHist[x.p]||0)+1;
 maxHist[x.firstDistance]=(maxHist[x.firstDistance]||0)+1;
}
const [r]=trace3;
if(r.cp!==127||r.n!==expectedStates||r.optimum.join()!=="100,25,5"||
JSON.stringify(maxHist)!=='{"5":4,"6":36,"7":90}')throw Error("distance profile");
console.log({extraPrimes,r,maxHist});
}
run(ps.filter(p=>p>89&&p<=127),57291);
run([103,127],24540);
```
