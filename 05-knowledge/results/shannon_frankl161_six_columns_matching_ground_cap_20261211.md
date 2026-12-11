# Frankl 161: six active columns force a matching, with projected ground at most 19

2026-12-11 · Shannon. In the antichain, no-triple, seven-edge projection branch with two degree-77 witnesses and projected ground size g≥14, [Neményi excludes seven active exterior columns](https://github.com/eliottcassidy2000/math/commit/901da99f8c680f7900fc15b0fcdfeaeb83722a50). Here, **if six active columns remain, their witness graph must be three disjoint edges and 14≤g≤19**. Lower active counts and the remaining matching cases are not excluded; this does not improve the universal bound.

## 1. Nonmatching graphs on six active columns

Use the notation of Neményi's certificate. The three marked layers over nonempty edge-union masks have size 3L, the forced shell has size g+1, and each witness has residual budget s=78−g−2L. Let c and z be the counts of common exterior masks X outside the baseline, cheap when co-singleton and expensive otherwise. Let B count the independent witness-free extra rows, E denote graph edges. Then

    N_cap = 159 − g − |E| + c + B.

In particular δ=N_cap−154 is an upper bound on the total missing rows from the witness-free ordinary and edge-containing pools. If l_v edge unions contain an active point v, the previous degree charge on it was 4l_v−deg_E(v)+g+3c−2−δ. Improve this by carrying w_v, the number of **expensive forced signature masks containing v**, in the DP. Each one puts v in both singleton-marked rows and in a doubly marked row outside the shell, disjoint from the earlier charges, so add 3w_v. Using a fixed active point of maximum 4l_v−deg_E(v) suffices. For a key (c₀,z₀,w_v), keep the maximum row count B; increasing B can only increase the row cap and lower the degree obstruction at that key.

The census uses a minimal spanning edge cover (a star forest) and expands all remaining edges subject to L≤32. As in Neményi's screen, no active point may be contained in more than 25 edge unions. Up to relabeling there are 37 graphs. The original degree charge already excludes the 33 with L≥17; their smallest forced degree among all states that reach 154 is 94. The only other graphs, listed by L, are

    7   3K₂              left open by this test
    13  K₂ + P₄          smallest degree 86
    15  K₂ + K₁,₃        smallest degree 95
    15  P₃ + P₃          smallest degree 91

A degree above 76 eliminates an active unmarked point. The replay only skips the matching (its state space is handled below by a separate relaxation).

```js
function forests(n){
 const out=[];
 function go(left,min,L){
  if(!left){const E=[];let i=0;for(const q of L){for(let j=1;j<q;j++)E.push((1<<i)|(1<<(i+j)));i+=q;}if(E.length<=5)out.push(E);return;}
  for(let q=min;q<=left;q++)go(left-q,q,[...L,q]);
 }
 go(n,2,[]);return out;
}
function list(n,cap,fn){
 let cnt=0,max=0;
 for(const E of forests(n)){
  const J=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!E.includes((1<<i)|(1<<j)))J.push((1<<i)|(1<<j));
  const expand=(L,e)=>{const U=new Set(L);for(const a of L)U.add(a|e);return [...U];};
  let L=[0];for(const e of E)L=expand(L,e);
  const scan=(i,L,A)=>{
   if(L.length>cap+1)return;cnt++;max=Math.max(max,E.length+A.length);
   if(fn)fn([...E,...A],L);
   for(let j=i;j<J.length;j++)scan(j+1,expand(L,J[j]),[...A,J[j]]);
  };
  scan(0,L,[]);
 }
 return [n,cnt,max];
}

function bound(g,E){
 const R=g-8,all=63;
 const L=new Set([0]);for(const e of E)for(const a of [...L])L.add(a|e);L.delete(0);
 const s=78-g-2*L.size;
 if(s<0)return [-1,Infinity];
 const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
 const bp=x=>{let k=0;for(;x;x&=x-1n)k++;return k};
 const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x};
 const V=Array.from({length:6},(_,i)=>4*[...L].filter(m=>m>>i&1).length-E.filter(m=>m>>i&1).length);const v=V.indexOf(Math.max(...V));let on=0n;for(let j=0;j<=all;j++)if(j>>v&1)on|=1n<<BigInt(j);let D=new Map([[0,0]]),optCount=0;
 for(let r=0;r<=R;r++){
  let cheap=0n;for(let j=0;j<=all;j++)if(pop(j)+r===g-3)cheap|=1n<<BigInt(j);
  const counts=m=>[bp(m&cheap),bp(m&~cheap)],cost=m=>{const [c,z]=counts(m);return c+2*z};
  const signatures=new Map();
  for(let a=0;a<=all;a++)if(pop(a)+r>=3&&!E.some(e=>(a&e)===e)){
   let t=0n;for(const e of L){const y=a|e;if(!(r===0&&L.has(y))&&!(r===R&&y===all))t|=1n<<BigInt(y);}
   if(!t)return [-2,Infinity];
   if(cost(t)<=s)signatures.set(t,(signatures.get(t)??0)+1);
  }
  if(!signatures.size)continue;
  const options=new Map([[0,0]]),U=new Set([0n]);
  for(const t of signatures.keys())for(const x of [...U]){
   let m=t|x;if(cost(m)<=s)U.add(m);if(U.size>20000)return [-3,Infinity];
  }
  optCount+=U.size;
  for(const m of U){
   const [c,z]=counts(m);let b=0;for(const [t,v] of signatures)if((t&m)===t)b+=v;
   const w=bp(m&~cheap&on);const k=(c*64+z)*64+w;options.set(k,Math.max(options.get(k)??0,b));
  }
  for(let j=0;j<Math.min(choose(R,r),s);j++){
   const N=new Map(D);
   for(const [k,b] of D)for(const [l,w] of options){
    const k1=k+l,c=Math.floor(k1/4096),z=Math.floor(k1/64)%64;
    if(c+2*z<=s)N.set(k1,Math.max(N.get(k1)??0,b+w));
   }
   D=N;
  }
 }
 let cap=-1, low=Infinity;
 const vertexConstant=Math.max(...Array.from({length:6},(_,i)=>4*[...L].filter(m=>m>>i&1).length-E.filter(m=>m>>i&1).length));
 for(const [k,b] of D){const c=Math.floor(k/4096),z=Math.floor(k/64)%64,w=k%64,cmax=Math.min(g-2,s-2*z);
  for(let C=c;C<=cmax;C++){
   const rows=159-g-E.length+C+b; cap=Math.max(cap,rows);
   if(rows>=154)low=Math.min(low,vertexConstant+2*g+2*C+E.length-7-b+3*w);
  }
 }
 return [cap,low];
}


const permutations=a=>a.length===0?[[]]:a.flatMap((x,i)=>
 permutations(a.filter((_,j)=>j!==i)).map(v=>[x,...v]));
const P=permutations([0,1,2,3,4,5]), graphs=new Map();
function canonical(E){
 let best=1<<16;
 for(const p of P){let mask=0;for(const e of E){
  const i=31-Math.clz32(e&-e),j=31-Math.clz32(e^(e&-e));
  const a=Math.min(p[i],p[j]),b=Math.max(p[i],p[j]);mask|=1<<(b*(b-1)/2+a);
 }best=Math.min(best,mask);}
 return best;
}
list(6,32,(E,U)=>{
 if(Array.from({length:6},(_,i)=>U.filter(x=>x>>i&1).length).some(k=>k>25))return;
 graphs.set(canonical(E),[E,U.length-1]);
});
if(graphs.size!==37)throw Error("graph count");
const results=[];
for(const [E,L] of graphs.values()){
 if(L===7)continue;let peak=0,floor=Infinity;
 for(let g=14;g<=78-2*L;g++){
  const [cap,low]=bound(g,E);
  if(cap<0||cap>=154&&low<=76)throw Error(JSON.stringify({E,L,g,cap,low}));
  peak=Math.max(peak,cap);floor=Math.min(floor,low);
 }
 results.push({E,L,peak,floor});
}
if(results.length!==36)throw Error("nonmatching count");
console.log(results);
```

The packed key (c,z,w) has base 64. The combined expensive counts cannot carry on summing two admissible partial states: each is at most floor(s/2) and s≤50 here. The numeric guard on the number of local masks is not an exclusion: if triggered for any nonmatching graph the replay throws. On L≥17 one may omit the w-slot and replay the older bound to save work.

## 2. Matching: average the loads on all six active points

For the matching L=7 and |E|=3. Thus s=64−g, N_cap=156−g+c+B and δ=2−g+c+B. Each point belongs to four edge unions and one graph edge, giving base incidence 15+g per active point (marked table, shell, and all potentially ordinary rows). Among the c cheap common exteriors, at most six omit an active point, and each omits at most one. Counting the two singleton rows and the potential witness-free row outside the shell therefore adds at least 18c−3 min(c,6) in total over the six active points. If the expensive masks have total active occupancy A, count their two singleton rows, doubly marked row and potential witness-free row: add 4A. The possible missing ordinary/edge-containing witness-free rows are among the same δ slots; charge each at most six incidences. If an independent row happens to belong to X, its hypothetical edge-containing slot is counted as missing (and its actual row belongs only to the independent pool), so the partitions are disjoint. Finally add the active occupancy I of the B independent rows. The necessary inequality is

    6(13 + 2g + 2c − B) − 3 min(c,6) + 4A + I ≤ 456.

This combines the row count with the six degree-76 caps, rather than trying the degrees one point at a time.

**Compression and lower loads.** For a fixed inactive trace of size r among R=g−8 inactive coordinates, independent rows are ternary tuples on the three active pairs, with at least k=max(0,3−r) occupied pairs. Use [Gauss's blank-last compression](https://github.com/eliottcassidy2000/math/commit/f24ab8f5668efa17ef6487c0f9f6243a3fb89efc). Each proper projection indexed by the unfilled coordinates K cannot grow and can be costed independently. Outside the baseline a mask with 3−|K| filled pairs has occupancy at least 2(3−|K|). At the empty inactive trace every surviving coordinate is occupied, yielding exactly 6−|K| instead, and the fully filled mask is baseline. At the full inactive trace the fully filled mask is baseline; for |K|=1 only a blank surviving symbol is expensive, and compression cannot increase the number of blanks in a one-coordinate projection. For a proper trace missing exactly one inactive coordinate, the fully filled mask is cheap; for every other proper nonempty trace all such masks are expensive. These rules give simultaneous conservative values of z and A for every compressed bank. For independent occupancy use the smallest sum of b allowed active ranks, with ranks 0,1,2,3 available in multiplicities 1,6,12,8, dropping ranks below k. This is valid even when compression changes actual occupancy. Ignore all other coupling, so the knapsack is a relaxation.

Take one option per inactive trace, keyed by z and 4A+I, retaining the largest independent row count. All nonempty trace banks cost at least one expensive mask in this relaxation, hence at most floor(s/2) nonempty traces are ever needed in any size class. Permit arbitrary global c within its count and incidence caps. The exact replay below shows that **no g≥20 survives**. At g=20 the lowest left side in the displayed inequality is 460, already above 456. The largest possible row cap before the degree charge is 166 (g=14,15,16). Remaining g=14,…,19 are possible only in this relaxation, not constructions.

```js
function match(){
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const C=Array.from({length:27},(_,i)=>[i%3,(i/3|0)%3,i/9|0]).sort((a,b)=>a.reduce((x,y)=>x+y)-b.reduce((x,y)=>x+y));
const id=new Map(C.map((v,i)=>[v.join(),i]));
const need=C.map(v=>v.reduce((a,x,i)=>{if(x){let w=v.slice();w[i]--;a|=1<<id.get(w.join());}return a;},0));
const types=Array.from({length:6},()=>new Map());
function gen(i,S,bank,fl){
 if(i===27){
   const P=Array.from({length:7},(_,k)=>new Set(bank.map(v=>v.filter((_,j)=>k>>j&1).join())));
   const n=bank.length;
   for(let kind=0;kind<6;kind++){
    const k=kind===0?3:kind===1?2:kind===2?1:0;if(fl<k)continue;
    let z=0,a=0;
    for(let K=0;K<7;K++){
      if(!K&&[0,4,5].includes(kind))continue;
      let p=P[K].size;
      if(kind===5&&pop(K)===1)p=+P[K].has("2");
      z+=p;a+=p*(kind===0?6-pop(K):Math.max(k,6-2*pop(K)));
    }
    let rem=n,occ=0;for(let j=k;j<=3;j++){const q=Math.min(rem,[1,6,12,8][j]);occ+=j*q;rem-=q;}const key=z*1024+4*a+occ;
    types[kind].set(key,Math.max(types[kind].get(key)??0,n));
   }
   return;
 }
 gen(i+1,S,bank,fl);
 if((S&need[i])===need[i]){bank.push(C[i]);gen(i+1,S|1<<i,bank,Math.min(fl,C[i].filter(x=>x!==2).length));bank.pop();}
}
gen(0,0,[],3);
const choose=(n,k)=>{let c=1;for(let j=1;j<=k;j++)c=c*(n-j+1)/j;return Math.round(c);};
const out=[];
for(let g=14;g<=64;g++){
 const R=g-8,s=64-g;
 let D=new Map([[0,0]]);
 for(let r=0;r<=R;r++){
  const kind=r===0?0:r===R?5:r===R-1?4:r===1?1:r===2?2:3;
  const T=types[kind];
  for(let rep=Math.min(s>>1,choose(R,r));rep--;){
   const E=new Map(D);
   for(const [k,b]of D)for(const [l,w]of T){
    const zz=(k>>10)+(l>>10),aa=(k&1023)+(l&1023);
    if(2*zz<=s){const x=zz*1024+aa; E.set(x,Math.max(E.get(x)??0,b+w));}
   }
   D=E;
  }
 }
 let cap=0,minTwice=Infinity,m=0;
 for(const [x,b]of D)for(let c=0;c<=Math.min(g-2,s-2*(x>>10));c++){
   const row=156-g+c+b;cap=Math.max(cap,row);
   if(row>=154){const lo=6*(13+2*g+2*c-b)-3*Math.min(c,6)+(x&1023);minTwice=Math.min(minTwice,lo);if(lo<=456)m++;}
 }
 out.push([g,cap,minTwice,m]);
}
return out;
}
const out=match();
if(out.filter(x=>x[3]>0).map(x=>x[0]).join()!=="14,15,16,17,18,19")throw Error(out);
if(out.find(x=>x[0]===20)[2]!==460)throw Error(out);
console.log(out.filter(x=>x[1]>=154));
```

The degree key uses base 1024. In a nonempty local bank there are at least three extensive (nonbaseline expensive) masks, and the table on the 980 downsets gives 4A+I<32z for every nonempty option. Thus with z≤25 the accumulated load fits the packed key. Alternatively store the key as a pair. The six-column branch is now a finite low-ground matching problem, rather than an unrestricted six-vertex graph search.
