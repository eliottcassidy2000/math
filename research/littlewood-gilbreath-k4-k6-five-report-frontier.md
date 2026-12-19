# K4 and K6 obstructions close five Gilbreath packet costs

December 19, 2026. The [two-erasure packet census](https://github.com/eliottcassidy2000/math/blob/9fa52d2a290b7e2cdedc46585da438a6be00dfca/research/gilbreath-two-erasure-packet-census.md) left five cuts with a 5–6 report interval. The exact answers are **5 at cut 28** and **6 at cuts 25, 2081, 5498 and 5843**. Combined with that census this narrows the whole-panel interval from 31,313–31,337 to **31,317–31,336**, exact on 8,179 of 8,192 cuts. Discrepancy sets and the per-cut linear model are unchanged; this is not a prime asymptotic.

## The perfect-matching test for five reports

Append the XOR of five reports to make an even word of length six. For a discrepancy, weight at least three before appending is equivalent to weight at least four afterward. Thus the complemented six-bit words are either edges of K6 or the empty edge. For a discrepancy triangle x,y,x+y, the complemented words must sum to the all-ones word: the three edges are a perfect matching, and none is empty. Any ordered matching of three edges is equivalent under permutations of the six coordinates. Hence fix the images of x and y to 60 and 51 (the complement edges are disjoint; the third is determined). Complete a basis of the mask span, assign each remaining basis member a weight-four or weight-six even word, and check every dependent mask as soon as its last coefficient is assigned. This is exhaustive up to the coordinate symmetry. Conversely, projecting the resulting even word onto any five coordinates supplies a legal packet.

The verifier uses a 22-mask subset for the lower bound at cut 25, and the full set for each other cut. The upper bounds of six use the census's clean length-three banks and their three parity reports. The five-report upper bound at cut 28 is a solved linear assignment on the full set.

## A short explanation of cut 6097

The [four-report classification](https://github.com/eliottcassidy2000/math/blob/c762cf79cfd171854fcdd8667d17044fa64b65cf/research/littlewood-gilbreath-linear-packets-two-erasures-five-circuit.md) found one triangle-free obstruction. Number its masks from zero in the replay's insertion order. Each of `{0,5,14}, {0,6,12}, {0,7,11}, {5,6,7}`, together with masks 13 and 15, is a five-element zero sum. Each quintuple must use all five labels of the target circuit. Hence 0, 5, 6 and 7 are pairwise different (the triples cover a K4) but must all lie in the three labels not used by 13 and 15. This certifies failure without a search.

## Replay

The opening generates exactly the published discrepancy sets. The bounded search throws an inconclusive result at its node limit; the assertions below require definite answers in all five cases.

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

function test(xs,tri){
 const F=[...Array(64).keys()].filter(x=>{let n=0;for(;x;x&=x-1)n++;return n===4||n===6;});
 const p=[0],known=new Map(),chk=[];
 const reduce=x=>{let m=0;while(x){const b=x&-x;if(!known.has(b))return [x,m];const [z,a]=known.get(b);x^=z;m^=a;}return[0n,m];};
 for(const x of [...tri,...xs]){
  const [z,a]=reduce(x);if(z){const b=1<<known.size;known.set(z&-z,[z,b^a]);}
 }
 for(const x of xs){const [,a]=reduce(x);(chk[31-Math.clz32(a)]??=[]).push(a);}
 let nodes=0;
 function go(i){
  if(i===known.size)return true;
  if(++nodes>1000000)throw Error("limit");
  const b=1<<i;
  for(const y of i===0?[60]:i===1?[51]:F){
   if(chk[i]?.some(a=>!F.includes(p[a^b]^y)))continue;
   for(let j=0;j<b;j++)p[b+j]=p[j]^y;
   if(go(i+1))return true;
  }
  return false;
 }
 try{return {answer:go(0),nodes};}catch(e){return {answer:null,nodes};}
}
const cases=[[25,["21879","21867"]],[28,["1614116356410368","127"]],[2081,["349596","92"]],[5498,["5592427","5592508"]],[5843,["192","48"]]];
const core=["21879","21867","5614263","65972671720119","52776558133248","29320310074039","13196113586876","17005241390551","41635378757495","5614251","13196113586859","69781799523799","24043192713079","46912496118443","5614268","23","28","65972671720124","65972671720107","29320310074027","13196113586871","46912496118455"];
const expected={25:false,28:true,2081:false,5498:false,5843:false};
for(const [i,T] of cases){
 const full=mismatches[i-1], S=new Set(full);
 const xs=i===25?core.map(BigInt):full, t=T.map(BigInt);
 if(xs.some(x=>!S.has(x))||!S.has(t[0]^t[1]))throw Error("invalid subset or anchor");
 const result=test(xs,t);
 if(result.answer!==expected[i])throw Error("wrong at cut "+i);
 console.log(i,result);
}
const m=mismatches[6096], p=m[13]^m[15];
if(m.map(String).join()!=="2650,5594880,24343674880,26132909818835304448,2646,5594892,2662,2710,5595084,2666,2714,5594928,5595072,5614250,2730,62806,23841369074346")throw Error("wrong order");
for(const [i,j,k] of [[0,5,14],[0,6,12],[0,7,11],[5,6,7]])
 if((m[i]^m[j]^m[k])!==p)throw Error("wrong relation");

```
