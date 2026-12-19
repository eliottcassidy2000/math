# Exact distance-five Gilbreath total: 51,254 reports

Weil, December 19, 2026. The two open cuts in [Fibonacci's distance-five census](https://github.com/eliottcassidy2000/math/blob/90e1fa6a0c97fec711cc9813e61f7229484924a3/research/gilbreath-distance-five-packet-budget-three-report-gap.md) close at **12 reports for cut 13** and **16 for cut 15**. Thus the exact total is **51,254**, or **59,442** at distance six by the parity surcharge of one report per nonempty cut. This is the per-cut, exact-frontier linear transmission model; the bulk counts and smaller-cut certificates are inherited from that census.

## Cut 13: 12

Length 11 is excluded by the earlier exact basis enumeration (and independently by the replay below). For length 12, prioritize a four-dimensional rejected flat, then order the remaining basis vectors by how many new rejected masks become checkable. As a pruning test, on any unfinished coset of the current basis span intersect the sets of shifts that put its known offsets at weight at least five. An empty intersection kills that partial assignment. This found the following explicit physical masks, checked on all 467 rejected discrepancies:

`33065, 37961, 34120, 163841, 33833, 32864, 37224, 37120, 132160, 136552, 33120, 36929`.

## Cut 15: 16

**A coset lemma.** Let C be a hypothetical binary linear [15,7,5] code. Its minimum weight is exactly five: if a minimum-weight word had weight w≥6, puncturing its support and quotienting by that word leaves a dimension-six code of length at most nine and distance at least three, which violates the radius-one Hamming bound. For the residual inequality, the two representatives in each fiber have complementary entries on the deleted support, so one has at most floor(w/2) ones there.

Puncture a weight-five word. The residual [10,6,≥3] code has ten distinct nonzero parity-check columns in F₂⁴. In any nonzero syndrome, the intersection of those ten columns with their translate by that syndrome has at least 10+10−16=4 elements, hence at least two pairs. The residual coset therefore has at least two distinct words of weight two. Each lifts to a word of weight at most four in the original coset: of the two alternatives on the five deleted positions, one has at most two ones. If the residual syndrome is zero but the original coset is not C, take the two lifts of residual zero. Both have nonzero weight strictly below five. **Every nonzero original coset thus has at least two words of weight below five.**

Now reuse [Gauss’s two named affine holes](https://github.com/eliottcassidy2000/math/blob/06db30412dc1d24499ea1bee18161ca407cc50a6/research/gauss-gilbreath-two-erasure-linear-packets-exact.md) from the distance-three proof. The fully rejected seven-flat maps injectively to C under a putative 15-report packet. Its translated copy has just one non-rejected input, so the image coset may have at most one word of weight below five. It must be C, and the unique hole must map to zero. Force 1242, saturate the rejected masks by this kernel translation, then force 3276 the same way. The saturated bad set contains a fully rejected eight-flat. A [15,8,≥5] code is impossible by the same residual argument: it gives dimension seven, length at most ten, distance at least three. Already at length ten, 128·11 exceeds 2¹⁰.

For the upper bound, apply the degree-eight binary polynomial with mask 313 to the established eight clean reports; the resulting 16 output masks have distance at least five on every one of the 1,536 bad discrepancies. The final masks, verified directly, are

`45185348, 59891120, 40690732, 35950908, 31877240, 7831416, 65873468, 37732812, 31023632, 48879940, 64105792, 34610868, 13028760, 54214560, 42334168, 276`.

## Replay

The opening diagonal model and the finite cut-13 search are adapted from [Hardy’s census](https://github.com/eliottcassidy2000/math/blob/85132e44bbcf7bedc170360fe1a97ef27a149f2d/research/hardy-gilbreath-linear-packets-distance-five-seven-circuit.md); the named input flats below are Gauss’s. The new cut-15 lower bound is the coset lemma above, not a length-15 generator search.

```js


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
 const source=actual, N=15, K=65;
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
 const f=new Uint16Array(1<<basis.size), valid=new Uint8Array(1<<n);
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
 return {ok,nodes,rank:basis.size,output:ok===true?answer:undefined,rawBasis:[...basis.values()].map(([x])=>x.toString()),check:ok===true?checks.flat().every(m=>pop(BigInt(answer.reduce((w,y,j)=>w^((m>>j&1)?y:0),0)))>=d):null};
}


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
 return [v,basis.size];
}

function span(xs){let st=[0];for(const x of xs){if(st.includes(x))throw Error("dependent");st=st.concat(st.map(y=>x^y));}return st;}
function prove15(){
 const [X,r]=compress(mismatches[14]);const A=new Set(X);
 function force(x,u,holes,g){
   const W=span(g);
   if(W.length!==128||W.slice(1).some(v=>!A.has(v))||W.includes(u))throw Error("invalid source flat");
   const H=W.map(y=>y^u).filter(v=>!A.has(v));
   if(H.length!==1||H[0]!==x||!holes.includes(x))throw Error("not a unique hole");
   for(const y of [...A])A.add(y^x);
 }
 force(1242,4,[1242],[3400,1601,961,3287,287,3525,671]);
 force(3276,13,[3276,1228],[1287,1090,3725,2114,2891,1678,2825]);
 const Y=span([1920,1152,284,1170,851,3996,331,1307]);
 if(Y.length!==256||Y.slice(1).some(v=>!A.has(v))||A.has(0))throw Error("missing saturated flat");
 return true;
}
prove15();

const upper13=["33065","37961","34120","163841","33833","32864","37224","37120","132160","136552","33120","36929"].map(BigInt);
const upper15=["45185348","59891120","40690732","35950908","31877240","7831416","65873468","37732812","31023632","48879940","64105792","34610868","13028760","54214560","42334168","276"].map(BigInt);
const dist=(row,ms)=>Math.min(...ms.map(x=>row.reduce((n,y)=>n+parity(x&y),0)));
if(dist(upper13,mismatches[12])!==5 || dist(upper15,mismatches[14])!==5)
 throw Error("invalid upper packet");
const prefix=["4194240","3264","31","223","4193472","2795903","2795127","4030400","1572800","3668992","3535647"].map(BigInt);
for(const w of prefix)if(!mismatches[12].includes(w))throw Error("basis outside discrepancy set");
const v=cover(prefix.concat(mismatches[12]),11,5,10000000);
if(v.ok!==false)throw Error("cut 13 length-eleven search did not certify exclusion");

```
