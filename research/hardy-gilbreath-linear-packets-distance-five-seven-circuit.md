# A seven-circuit and exact distance-five budgets for every two-report cut

Use the [fixed Gilbreath discrepancy sets](https://github.com/eliottcassidy2000/math/blob/c762cf79cfd171854fcdd8667d17044fa64b65cf/research/littlewood-gilbreath-linear-packets-two-erasures-five-circuit.md). A packet with minimum discrepancy weight five tolerates four erased reports, or two wrong reports in the legal-versus-rejected comparison. It need not decode which bad successor occurred.

For the 2,718 cuts with clean optimum exactly two, the exact distance-five report counts are:

| Number of reports | Number of cuts |
| ---: | ---: |
| 6 | 1 |
| 7 | 22 |
| 8 | 2,695 |

Cut **3362** is the sole six-report case. Cut **6097** needs seven, even though it did not admit Littlewood's four-report, distance-three five-circuit. The longer clean banks leave the whole-panel bracket **50,339–51,331**, rather than a new whole-panel optimum. All clean-one cuts need exactly five.

## Odd circuit budget

For an odd circuit of size h, each linear report hits an even number of the h members (the circuit relation sums to zero), so it hits at most h−1. Requiring each member to be hit d times needs at least ceil(hd/(h−1)) reports. On the pure circuit this is exact: each report can omit any single member, and distributing the omissions as evenly as possible gives the bound. The same number is sufficient for any discrepancy set admitting a linear map into the circuit; an actual odd circuit of size h gives the lower bound whether or not such a map exists.

At length six and distance five the allowed images are all-ones and its six one-bit deletions. These seven vectors form a single circuit: the six deletions are independent and sum to all-ones. Any proper subset admits one clean XOR; thus a two-clean cut can use six at distance five iff it maps onto this seven-circuit. Length five would already give one clean XOR. At length seven use the exact high-weight search in the replay. Any cut containing a triangle needs at least eight by the incidence lower bound. If it has a clean pair of reports a,b, sending a three times, b three times and a XOR b twice achieves eight regardless of the mask.

The replay enumerates basis images, pruning a partial assignment once a dependent mask whose last basis coordinate has arrived has too small an image. One may permute the output columns, so within each class of columns indistinguishable on the previously assigned rows, only the number of new ones matters. Sorting it into a suffix loses no solutions. All 23 non-clean-one triangle-free cases terminate well below the replay cap. The rank-nine exception at cut 6097 has 17 masks; the six-report search rejects it, and the seven-report search gives basis images [124,124,124,124,122,121,115,79,124] in the replay's mask order.

The lower whole-panel sum is five for each one-clean cut, the exact value for all 23 triangle-free cases, and eight for all other nontrivial cuts. For upper bounds with clean packet length k>2: at k=3 and k=4 use the binary [7,3,4] simplex or [8,4,4] affine evaluation code, respectively, appending the original k bits to add at least one to each nonzero weight. At k=5 evaluate affine forms on the sixteen points of binary 4-space and puncture three coordinates (distance remains at least five). At larger k use any clean packet and a distance-three systematic completion of length k+r with 2^r−1≥k+r, then duplicate and remove one report. This concerns transmissions, not underlying physical bit addresses. The mod-8 panel, source and wheel assumptions are unchanged.

## Standalone replay

The source mask generator and noiseless codec are adapted from the linked two-erasure replay.

```js
console.log((() => {

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);

function cutColors(D,base=15,strategy="left",collect=false) {
 const source=actual, N=source.length, K=65;
 let live=[[]], A=[], counts=Array(D+1).fill(0), greatest=0, first64=0, banks=[], rowmax=0;
 for(let n=1;n<=N;n++){
   A=step(A,source[n-1]).slice(0,D+1);
   const h=A.length-1, keep=new Map(), masks=new Set();
   const limit=Math.min(h,base);
   for(const d of live)for(let u=A[0]%8||8;u<=36;u+=8){
     const f=[u];let m=0n, ok=true;
     for(let j=1;j<=h;j++){
       const v=Math.abs(f[j-1]-d[j-1]);f.push(v);
       if(n!==j+1 && (v-A[j])%8){
         if(j<=limit){ok=false;break;}
         const e=v^A[j]; if(e&2)m|=1n<<BigInt(2*j-2); if(e&4)m|=1n<<BigInt(2*j-1);
       }
     }
     if(!ok)continue;
     if(m) masks.add(m);
     else keep.set(String.fromCharCode(...f), f);
   }
   if(!keep.size)throw Error("no live states");
   live=[...keep.values()];greatest=Math.max(greatest,live.length);
   if(n>=D+1)for(const f of live)rowmax=Math.max(rowmax,n===D+1?1:f[D]);
   for(let j=1;j<=limit;j++)if(n!==j+1)counts[j]+=2;
   // Keep a cell iff it hits an unhit discarded successor. The order is free.
   let todo=[...masks],chosen=[]; if(strategy==='collect'){banks.push(todo);continue;}
   if(strategy==="optimal"){
     const memo=new Map();
     const solve=raw=>{
       if(!raw.length)return [];
       raw.sort((a,b)=>pop(a)-pop(b)|| (a<b?-1:a>b?1:0));
       const ts=[];for(const m of raw)if(!ts.some(b=>(m&b)===b))ts.push(m);
       const key=ts.join(",");if(memo.has(key))return memo.get(key);
       let m=ts[0],best=null;
       while(m){const b=m&-m;m-=b;const r=[bitindex(b)+1,...solve(ts.filter(w=>!(w&b)))];if(!best||r.length<best.length)best=r;}
       memo.set(key,best);return best;
     };
     chosen=solve(todo);todo=[];
   }else if(strategy==="greedy"){
     while(todo.length){
       const hits=Array(D).fill(0);
       for(const m of todo){let z=m;while(z){const b=z&-z;hits[bitindex(b)]++;z-=b;}}
       let j=hits.indexOf(Math.max(...hits)),b=1n<<BigInt(j);
       if(!hits[j])throw Error("no hit");
       todo=todo.filter(m=>!(m&b));chosen.push(j+1);
     }
   }else{
     const order=Array.from({length:h-limit},(_,i)=>limit+1+i);if(strategy==="right")order.reverse();
     for(const j of order){const b=1n<<BigInt(j-1);const rem=todo.filter(m=>!(m&b));if(rem.length<todo.length){chosen.push(j);todo=rem;}}
   }
   if(todo.length) throw Error("unhit");
   for(const j of chosen)counts[1+((j-1)>>1)]++;
   if(collect)banks.push(chosen);
 }
 return {rowmax,greatest,counts,late:counts.slice(base+1).reduce((a,b)=>a+b,0),total:counts.reduce((a,b)=>a+b,0),banks};
}
const bitindex=(b)=>b.toString(2).length-1;

function pop(x){let a=0;while(x){x&=x-1n;a++;}return a;}


const parity=x=>pop(x)&1;
function one(ms){
  const basis=new Map();
  for(let x of ms){
    let b=1;while(x){const y=x&-x;
      if(!basis.has(y)){basis.set(y,[x,b]);break;}
      const [w,c]=basis.get(y);x^=w;b^=c;
    }
    if(!x&&b)return null;
  }
  let sol=0n;
  for(const [y,[x,b]] of [...basis].sort((a,b)=>a[0]>b[0]?-1:1))if(parity(x&sol)!==b)sol|=y;
  return sol;
}
let seed=57498391;
function r32(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return BigInt(seed>>>0);}
function codec(xs){
  if(!xs.length)return [];
  let m=one(xs); if(m!==null)return [m];
  const active=xs.reduce((v,x)=>v|x,0n),cols=[];
  for(let z=active;z;z&=z-1n)cols.push(z&-z);
  let best=null,left=[];
  function offer(a){
    const b=xs.filter(x=>!parity(a&x)), r=one(b);
    if(r!==null){best=[a,r];return true;}
    if(!left.length||b.length<left.length){left=b; m=a;}
    return false;
  }
  for(const k of cols)if(offer(k))return best;
  for(let i=0;i<64;i++)if(offer(active&(r32()|(r32()<<32n)|(r32()<<64n)|(r32()<<96n))))return best;
  const rest=codec(left);return [m,...rest];
}

const wheel={5:[3],7:[3],8:[5,7],10:[3],12:[3,5],13:[3]};
function pack(d,n){
 let b=0n;for(let j=1;j<d.length;j++)if(n!==j+1){if(d[j]&2)b|=1n<<BigInt(2*j-2);if(d[j]&4)b|=1n<<BigInt(2*j-1);}return b;
}
function replay(code,early){
 let A=[],live=[{d:[],p:3,bad:false}],reset=0,peak=0;
 for(let n=1;n<=(early?65:N);n++){
   A=step(A,actual[n-1]);const k=code[n-1], y=pack(A,n);
   const packet=k.map(m=>parity(y&m)); const a=A[0]&7;
   const next=new Map();
   for(const {d,p,bad} of live)for(let u=a||8;u<=36;u+=8){
     const q=p+2*u;
     if(early && wheel[n]?.some(r=>q!==r&&q%r===0))continue;
     const f=step(d,u), b=pack(f,n);if(k.some((m,i)=>parity(b&m)!==packet[i]))continue;
     const danger=early&&(bad||f.at(-1)>1), mark=early&&n<13?q:0;
     if(n>65)reset=Math.max(reset,f[64]);
     next.set(String.fromCharCode(...f)+'|'+mark+'|'+(+danger),{d:f,p:mark,bad:danger});
   }
   if(!next.size)throw Error("empty");
   live=[...next.values()];peak=Math.max(peak,live.length);
 }
 if(live.some(s=>s.bad))throw Error("early failure");
 return {reset,peak,last:live.length};
}
const B=(1n<<126n)-1n;
const mismatches=cutColors(64,0,"collect",true).banks.map(a=>[...new Set(a.map(m=>m&B))]);

function four(xs){
 const basis=new Map(), checks=[], laws=[];
 for(const x0 of xs){
  let x=x0,m=0;
  while(x){
   const b=x&-x;
   if(!basis.has(b)){
    const i=basis.size;if(i>=20)throw Error('rank above replay limit');basis.set(b,[x,m^(1<<i)]);m=1<<i;break;
   }
   const [y,w]=basis.get(b);x^=y;m^=w;
  }
  const j=31-Math.clz32(m);(checks[j]??=[]).push(m);laws.push(m);
 }
 const sp=[15,14,13,11,7],f=new Uint8Array(1<<basis.size),answer=[];
 let nodes=0;
 function go(j,used){
  nodes++;
  if(j===basis.size)return true;
  const i=1<<j;
  for(let k=0;k<Math.min(5,used+1);k++){
   const y=sp[k];
   if(checks[j].some(m=>!sp.includes(f[m^i]^y)))continue;
   for(let k=0;k<i;k++)f[k+i]=f[k]^y;
   answer[j]=y;
   if(go(j+1,Math.max(used,k+1)))return true;
  }
  return false;
 }
 const ok=go(0,0);
 return {ok,rank:basis.size,nodes,outputs:ok?laws.map(m=>f[m]):null};
}

function cover(xs,n,d,cap=2000000){
 const basis=new Map(), checks=[];
 for(const x0 of xs){
  let x=x0,m=0;
  while(x){let b=x&-x;if(!basis.has(b)){var i=basis.size;if(i>=20)throw Error("rank");basis.set(b,[x,m^(1<<i)]);m=1<<i;break;}const [y,w]=basis.get(b);x^=y;m^=w;}
  const j=31-Math.clz32(m);(checks[j]??=[]).push(m);
 }
 const f=new Uint8Array(1<<basis.size), valid=new Uint8Array(1<<n);
 for(let i=0;i<valid.length;i++)valid[i]=+(pop(BigInt(i))>=d);
 const answer=[];let nodes=0;
 function go(j,groups){
  if(++nodes>cap)throw Error("cap");
  if(j===basis.size)return true;
  const i=1<<j;
  function put(k,y,newGroups){
   if(k===groups.length){
    if(!valid[y]||checks[j].some(m=>!valid[f[m^i]^y]))return false;
    for(let x=0;x<i;x++)f[x+i]=f[x]^y;
    answer[j]=y;return go(j+1,newGroups);
   }
   const [offset,g]=groups[k];
   for(let r=0;r<=g;r++)if(put(k+1,y|(((1<<r)-1)<<(offset+g-r)),newGroups.concat(r===0||r===g?[[offset,g]]:[[offset,g-r],[offset+g-r,r]])))return true;
   return false;
  }
  return put(0,0,[]);
 }
 let ok;
 try{ok=go(0,[[0,n]]);}catch(e){ok="cap";}
 return {ok,nodes,rank:basis.size,output:ok===true?answer:undefined};
}

const hist={};const exact={};let upper=0,lower=0;
for(let i=0;i<N;i++){
 const xs=mismatches[i],k=codec(xs).length;hist[k]=(hist[k]||0)+1;
 if(!k)continue;if(k===1){lower+=5;upper+=5;continue;}
 const S=new Set(xs);let tr=false;
 out:for(let h=0;h<xs.length;h++)for(let j=0;j<h;j++)if(S.has(xs[h]^xs[j])){tr=true;break out;}
 if(!tr){
  const a=cover(xs,6,5);if(a.ok==="cap")throw Error("cap");
  const d=a.ok?6:7;
  if(d===7&&cover(xs,7,5).ok!==true)throw Error("expected seven");
  exact[i+1]=d;lower+=d;upper+=d;continue;
 }
 lower+=8;
 if(k===2){upper+=8;continue;}
 if(k===3||k===4){upper+=2*k+4;continue;}
 if(k===5){upper+=13;continue;}
 let r=2;while(k+r>(1<<r)-1)r++;
 upper+=2*(k+r)-1;
}
if(lower!==50339||upper!==51331||Object.keys(exact).length!==23||Object.keys(exact).filter(i=>exact[i]===6).join()!=="3362")throw Error("wrong census");
return {hist,lower,upper,exact};
})());
```

## Refined whole-panel bracket: 51,232–51,275

A dimension-d subspace inside the discrepancy set plus zero must map to a linear [n,d,5] code. Repeatedly puncturing the support of a minimum-weight word and quotienting by it gives n≥sum ceil(5/2^j), 0≤j<d: each remaining coset has a representative with at most half that word's support, so the residual distance is at least the ceiling of half the old distance. The following bounded search finds explicit subspaces (not necessarily maximum ones). In the main replay replace the triangle lower increment 8 by max(8,sum ceil(5/2^j) for j<space(xs,min(k,5))). This raises the lower sum by 893.

For k=4, puncture four columns of the fifteen-column simplex code, with the punctured set including three columns x,y,x+y. They cannot all score 1, so the distance stays at least 5 at length 11. For k=7 or 9, use the generator polynomials encoded by the binary integers 279 and 313, respectively: a codeword is the XOR of the shifts indexed by input bits. Enumeration of every nonzero input verifies distance five at lengths 15 and 17. These three improvements save 56 reports. Change the assertions for total lower/upper bounds to 51232/51275.

```js
function space(xs,k){
 const S=new Set(xs); let best=1;
 function grow(V,list,d){
  best=Math.max(best,d);if(d===k)return true;
  let lim=d===0?Math.min(list.length,60):d===1?Math.min(list.length,24):Math.min(list.length,10);
  for(let i=0;i<lim;i++){const x=list[i];if(V.includes(x))continue;
   const W=V.map(v=>x^v);if(!W.every(y=>S.has(y)))continue;
   const M=V.concat(W); if(grow(M,list.slice(i+1).filter(y=>W.every(w=>S.has(y^w))),d+1))return true;
  }return false;
 }
 grow([0n],xs,0);return best;
}

```


## Combining verified shorter banks and residual obstructions: 51,248–51,265

Recompute the subspaces using the deterministic constructive search in [Gauss's clean census](https://github.com/eliottcassidy2000/math/blob/6b3a404063401b0fa4f7cba7fbf0bce683d15dae/research/gauss-gilbreath-linear-packets-exact-budget.md) and verify each of their nonzero vectors. The shorter clean masks in [Riemann's list](https://github.com/eliottcassidy2000/math/blob/a2a355395b2d96fd880f61b8c75d76fa7dae28eb/research/riemann-gilbreath-two-erasure-packets-four-open-cuts.md) also reduce the distance-five upper bound; each clean bank is checked directly before encoding it. A length-16 dimension-eight distance-five code is obtained by shortening the length-17 dimension-nine code of the preceding section in any nonzero coordinate: restrict to words with zero in that coordinate and puncture it. That brings cut 15 to at most 16; the lower bound there becomes 15. A fresh verified five-report bank at cut 13 is [1469602,2775735,2002212,775152,288], treated as decimal input masks. Its distance-five length is at most 13.

Two residual exclusions close more lower cases:

* A binary linear [14,7,5] code would have a weight-five word (the length bound for distance six exceeds 14). Puncturing its support and quotienting by it gives [9,6,3], impossible by the radius-one bound 64·10>512. Hence dimension seven needs length at least 15.
* A [12,5,5] code would similarly have a weight-five word and a residual [7,4,3] Hamming code. Its parity check has all seven distinct nonzero columns (otherwise distance falls below 3), so up to coordinate order the residual code is unique. Choose lifts of its four basis words on the removed five coordinates, modulo the weight-five word. Each lift has one of the 16 coset representatives of weight ≤2. For each nonzero residual word, add its support size to the smaller weight of the two lifts; at least five is required. Exhausting 16^4 possibilities gives none.

Here is the 65,536-case residual test; call pop as in the main replay (or change it to the standard integer popcount).

```js
const wt=x=>pop(BigInt(x)), liftBasis=[7,25,42,75];
const sum=(a,i)=>a.reduce((v,w,j)=>(i>>j&1)?v^w:v,0);
const X=Array.from({length:16},(_,i)=>sum(liftBasis,i));
const V=Array.from({length:32},(_,i)=>i).filter(i=>wt(i)<=2);
let residualSuccess=0;
for(const a of V)for(const b of V)for(const c of V)for(const d of V)
 if(X.every((x,i)=>{const n=wt(sum([a,b,c,d],i));return !i||Math.min(n,5-n)+wt(x)>=5;}))residualSuccess++;
if(residualSuccess)throw Error("an unexpected residual lift");
```

To replay the final bracket, run the main code through the definition of cover (before its main loop) and append this block:

```js
function compress(M){
 const basis=new Map();
 const v=[];
 for(let m of M){
   let j=0;while(m){
     const p=m&-m;
     if(!basis.has(p)){basis.set(p,[m,1<<basis.size]);}
     const [q,i]=basis.get(p);m^=q;j^=i;
   }
   v.push(j);
 }
 return [v,basis.size,[...basis.values()].map(([w])=>w)];
}
function pn(x){x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1;}
function exactTwo(raw){
 const [X,r]=compress(raw);
 const rows=new Int32Array(r);
 for(let a=1;a<(1<<r);a++){
   rows.fill(0);let ok=true;
   for(const m of X)if(!pn(a&m)){
     let x=m|(1<<r);
     while(x&((1<<r)-1)){
        const j=31-Math.clz32(x&-x);
        if(rows[j])x^=rows[j];else{rows[j]=x;break;}
     }
     if(x===(1<<r)){ok=false;break;}
   }
   if(ok){
      let b=0;for(let j=r-1;j>=0;j--)if(rows[j] && pn(rows[j]&b)!==+!!(rows[j]&(1<<r)))b|=1<<j;
      return [a,b];
   }
 }
 return false;
}

let hseed=427327;
function next(){hseed^=hseed<<13;hseed^=hseed>>>17;hseed^=hseed<<5;return hseed>>>0;}
function flats(X,tries){
 const S=new Set(X);let best=[0];
 for(let t=0;t<tries;t++){
   let Z=[0],C=[...X];
   while(C.length){
     const v=C[next()%C.length],W=Z.map(w=>w^v);
     C=C.filter(c=>W.every(w=>S.has(c^w)));Z=Z.concat(W);
   }
   if(Z.length>best.length)best=Z;
 }
 return best;
}
function improve(raw,target){
 const active=raw.reduce((a,b)=>a|b,0n);
 // Pick target-1 rows, then solve the last row by exact elimination.
 for(let i=0;i<1000;i++){
    let kept=raw, bank=[];
    for(let j=1;j<target;j++){
       const v=active&(r32()|(r32()<<32n)|(r32()<<64n)|(r32()<<96n));bank.push(v);
       kept=kept.filter(m=>!parity(v&m));
    }
    const x=one(kept);if(x!==null)return bank.concat(x);
 }
 return null;
}

const U={"15":["45185348","59891120","40690732","9824376","13028492","54214560","42334168","276"],"19":["262401","1233125392","9814827273"],"22":["547286408490","622113443596","16785920"],"28":["3107136144014033","68878876672"],"155":["5609668902402","299138317611434","2080"],"232":["28037286714852102012439","851785237533620236730","321"],"1012":["100551438275444573613570","1209113521766351893995690","34"],"2158":["25906399537639095831","3235009593222427066","261"],"3414":["1260231476","7702571620","324"],"6136":["1486787650374477","5725458474742772","80"],"7049":["30161628","86639965","4105"],"7670":["6230082845703164","150350419196768","84"],"8083":["74375825756","5769245860","320"]};const clique=["0","989132","841472","989120","63903680","63903692","51173120","63756032","53532428","15783692","53483468","53483456","15734732","3200780","15980288","1038080","1038092","66115340","63952640","63952652","3151808","66066380","63756044","51369728","13621004","51320780","51320768","13572044","13572032","51369740","13620992","3151820","792524","66311936","53729024","3397376","13424396","51124172","13424384","13375436","54515660","66262988","3348428","63707084","792512","51124160","4184012","15931340","13375424","54515648","63707072","53680076","4184000","66262976","3348416","16766924","15931328","67098572","16766912","53680064","53729228","53729216","3397568","3397580","67098560","15980492","15980480","66312140","66312128","66901952","16570304","16570316","66901964","3987392","54319040","54319052","3987404","12834764","63166412","50583488","12834752","63166400","251852","251840","50583500","16520960","66852608","66852620","16520972","3938048","3938060","54269696","54269708","4184048","54515696","67098620","16766972","16766960","67098608","13615164","63946812","66109500","15777852","3194940","53526588","53723184","3391536","66306096","15974448","50577660","246012","12828924","63160572","246000","50577648","63160560","12828912","3342576","53674224","50528316","196668","63111228","12779580","50528304","196656","63111216","12779568","12582960","12582972","62914608","62914620","50331696","50331708","48","60","50331648"].map(BigInt);const MS=new Set(mismatches[14]);if(clique.some((v,i)=>clique.slice(i+1).some(w=>!MS.has(v^w))))throw Error("bad clique");
const new13=improve(mismatches[12],5);if(new13)U[13]=new13.map(String);
function length(k){return [0,5,8,10,11,13,0,15,16,17][k];}
let upper=51275,low=50339, h={};let data=[];
for(let i=0;i<N;i++){
 const xs=mismatches[i],k=codec(xs).length;if(k<=2)continue;
 if(U[i+1]){let n=U[i+1].map(BigInt);if(xs.some(x=>n.every(y=>!parity(x&y))))throw Error("bad clean bank");upper-=length(k)-length(n.length);}
 const [X,r,W]=compress(xs), S=new Set(X);
 const flat=flats(X,200);if(flat.slice(1).some(v=>!S.has(v)))throw Error("unverified flat");
 const d=Math.log2(flat.length);let g5=0;for(let j=0;j<d;j++)g5+=Math.ceil(5/2**j);
 let bound=Math.max(g5,8);
 if(i===14)bound=Math.max(bound,14);
 if(d===5)bound=Math.max(bound,13);
 if(d>=7)bound=Math.max(bound,15);
 if(i<30)data.push([i+1,k,d,bound,U[i+1]?.length]);
 low+=bound-8;h[k+","+d]=(h[k+","+d]||0)+1;
}
if(low!==51248||upper!==51265)throw Error('wrong refined bounds');console.log({upper,low,h,new13:new13?.map(String),data});
```



## Corrected distance-seven census and all-distance bounds

**Correction (Dec. 19):** An earlier distance-seven replay stored nine-bit output words in an eight-bit array. Its claimed nine-report bound at cut 6097 is false. The distance-five census and distance-six bracket used at most seven-bit words and are unchanged. The corrected distance-seven costs among clean-two cuts are **22 with nine reports, one with ten (6097), and 2,695 with eleven**. There is an exact all-distance explanation except for one residue class at cut 6097.

At each cut let a row type be the set of discrepancy masks hit by that linear report. A nonnegative integer weighting w of the named masks, with total p and with weight at most q hit by any row type, proves n≥ceil(pd/q). A multiset of p row types, each discrepancy hit at least q times, supplies the matching encoder at d=q. The replay below checks both certificates with exact integers and checks that every prescribed row type is linear on the actual named masks.

* At 21 of the 23 nontrivial triangle-free clean-two cuts, (p,q)=(5,4). At cut 3362, (p,q)=(7,6). In both cases the all-distance optimum is ceil(pd/q): write d=qk+r and concatenate k copies of the block; for r>0 puncture q−r rows in one additional block, leaving exactly r+1 rows.
* At cut 6097, (p,q)=(13,10). Here the exact cost is ceil(13d/10) whenever d is not 3 mod 10. For residues 1–6 the base costs are 2, 3, 5, 6, 7, 8: the distance-three exception is [the five-word obstruction](https://github.com/eliottcassidy2000/math/blob/c762cf79cfd171854fcdd8667d17044fa64b65cf/research/littlewood-gilbreath-linear-packets-two-erasures-five-circuit.md); extend by parity for distances two, four and six. The distance-five exact cost is proved above. For residues 7–9 puncturing the 13-row block gives 10, 11 and 12, respectively, matching the lower bounds. Concatenation proves the all-distance assertion and leaves at most one report open at d=10k+3 (exactly five for k=0).
* At all 2,695 triangle-containing clean-two cuts, the exact cost is ceil(3d/2) for every d: balance multiplicities among the three forms a, b, a XOR b for a clean pair a,b, and apply the triangle counting lower bound.

The global distance-six bracket is still **59,436–59,453**, adding 8,188 to the refined distance-five bracket. The infinity here is in a fixed panel's coding distance, not an infinite Gilbreath statement.

### Exact certificate replay

Run the main program through the definition of mismatches, then append:

```js
const cert=[[1952,4,[0,0,0,0,1,1,1,1,1,0],4,[[991,1],[959,1],[1007,1],[895,1],[767,1]],5,5],[2083,4,[1,0,0,0,0,0,1,1,1,1,0],4,[[1791,1],[2046,1],[1535,1],[1983,1],[1919,1]],5,5],[2398,4,[1,1,1,0,0,0,1,0,1,0],4,[[767,1],[1019,1],[447,1],[1005,1],[990,1]],5,5],[2400,4,[1,0,0,1,0,1,1,0,0,1],4,[[959,1],[511,1],[1018,1],[887,1],[735,1]],5,5],[2698,4,[1,0,0,1,1,0,1,1,0],4,[[495,1],[503,1],[510,1],[383,1],[447,1]],5,5],[2859,4,[0,1,1,0,1,0,1,1],4,[[191,1],[127,1],[251,1],[238,1],[221,1]],5,5],[3210,4,[1,0,0,1,1,1,1,0],4,[[247,1],[223,1],[191,1],[250,1],[111,1]],5,5],[3362,6,[1,1,0,0,1,1,1,0,1,0,1],6,[[2031,1],[1791,1],[1983,1],[2045,1],[1023,1],[2046,1],[2015,1]],7,7],[3737,4,[1,1,1,1,1,0],4,[[55,1],[47,1],[62,1],[59,1],[61,1]],5,5],[3998,4,[0,1,0,1,1,1,1,0],4,[[223,1],[247,1],[239,1],[253,1],[191,1]],5,5],[4013,4,[1,1,1,1,1,0,0],4,[[119,1],[126,1],[123,1],[111,1],[125,1]],5,5],[4074,4,[1,0,0,1,1,1,0,1],4,[[127,1],[254,1],[247,1],[221,1],[175,1]],5,5],[4773,4,[1,1,1,0,1,0,1],4,[[111,1],[126,1],[125,1],[63,1],[123,1]],5,5],[5321,4,[1,1,0,0,1,1,0,1],4,[[254,1],[127,1],[253,1],[223,1],[239,1]],5,5],[5828,4,[1,1,1,0,1,1],4,[[31,1],[62,1],[59,1],[61,1],[47,1]],5,5],[5866,4,[0,1,0,1,1,1,1,0,0],4,[[479,1],[509,1],[503,1],[446,1],[239,1]],5,5],[5920,4,[0,1,1,1,1,1],4,[[61,1],[59,1],[47,1],[55,1],[31,1]],5,5],[6089,4,[1,1,0,0,1,1,0,0,0,1,0,0],4,[[4094,1],[4093,1],[4063,1],[3823,1],[2559,1]],5,5],[6097,10,[0,1,0,0,1,0,1,0,1,0,1,1,0,3,1,3,0],10,[[98303,3],[122879,3],[112063,1],[124637,1],[130575,1],[127854,1],[125884,1],[109183,1],[114636,1]],13,13],[6767,4,[1,1,0,1,1,1,0],4,[[111,1],[119,1],[125,1],[62,1],[91,1]],5,5],[7059,4,[1,1,1,0,1,1,0,0,0],4,[[479,1],[507,1],[239,1],[446,1],[373,1]],5,5],[7295,4,[1,0,1,1,1,1],4,[[47,1],[62,1],[55,1],[31,1],[59,1]],5,5],[7596,4,[1,1,0,1,0,1,1,0],4,[[191,1],[253,1],[223,1],[238,1],[119,1]],5,5]];
function project(xs){
 const B=new Map(),z=[];
 for(const v of xs){let a=v,h=0;while(a){const b=a&-a;if(!B.has(b))B.set(b,[a,1<<B.size]);const [x,w]=B.get(b);a^=x;h^=w;}z.push(h);}
 return [z,B.size];
}
for(const [cut,dq,dw,pq,pw,ds,ps] of cert){
 const [z,r]=project(mismatches[cut-1]),possible=new Set();
 for(let a=0;a<1<<r;a++){let b=0;for(let j=0;j<z.length;j++)if(parity(BigInt(a&z[j])))b|=1<<j;possible.add(b);}
 for(const a of possible){let s=0;for(let j=0;j<z.length;j++)if((a>>j)&1)s+=dw[j];if(s>dq)throw Error('bad lower certificate');}
 for(const [a] of pw)if(!possible.has(a))throw Error('nonlinear row type');
 for(let j=0;j<z.length;j++)if(pw.reduce((v,[a,b])=>v+(((a>>j)&1)?b:0),0)<pq)throw Error('bad upper certificate');
 if(dw.reduce((a,b)=>a+b,0)!==ds||pw.reduce((a,[,b])=>a+b,0)!==ps||ds*pq!==ps*dq)throw Error('certificate mismatch');
}
console.log(cert.map(([cut,dq,,,,ds])=>[cut,ds,dq]));
```


## Closing the remaining residue at cut 6097

The optimum at cut 6097 is exactly **ceil(13d/10) + 1_{d ≡ 3 (mod 10)}** for every d. To see why the extra report persists, take the dual integer mask weights from the certificate. Their nonzero entries in order are (1,1,1,1,1,1,3,1,3). Each possible row hits weighted total at most 10, and **none hits 9**. On the nine weighted masks, each weight-10 row also has even XOR across each of the three coordinate sets encoded by binary masks 27, 39 and 141 (bits indexed from zero). These three sets have even size and together contain every weight-one coordinate.

If d=10k+3 and only n=13k+4 reports were used, the total slack 10n−13d would be 1. No row may then have weighted deficit, since the least positive deficit is at least 2. The only place to spend the one unit of slack is one extra hit on a weight-one mask. But the coverage vector with all entries d belongs to the even-parity subgroup for the three checks; adding one hit at any weight-one coordinate exits that subgroup. This contradicts the row constraints. One more report always suffices by concatenating the distance-three witness with k optimal distance-ten blocks.

The finite enumeration is just 512 linear forms. Append inside the certificate loop for cut 6097:

```js
if(cut===6097){
 const ids=dw.flatMap((w,i)=>w?[i]:[]);
 const tests=[27,39,141], union=tests.reduce((a,b)=>a|b,0);
 if(tests.some(t=>parity(BigInt(t)))||ids.some((i,j)=>dw[i]===1&&!(union>>j&1)))throw Error('bad parity cover');
 for(const f of possible){
  let score=0,t=0;for(let j=0;j<ids.length;j++)if((f>>ids[j])&1){score+=dw[ids[j]];t|=1<<j;}
  if(score===9||score===10&&tests.some(q=>parity(BigInt(q&t))))throw Error('bad residue certificate');
 }
}
```
