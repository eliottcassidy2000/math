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
