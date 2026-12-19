# Two erasures on the Gilbreath packets: the five-circuit, not a universal surcharge

December 19, 2026. Use [Gauss's fixed per-cut discrepancy sets](https://github.com/eliottcassidy2000/math/blob/1b19d38f0f96840ca41fbb6f6d4fbe2b562b5729/research/gauss-gilbreath-linear-packets-on-sparse-off-wall-frontiers.md). A linear packet has to give every rejected successor a discrepancy word of weight at least 3, to survive two flagged erasures or to distinguish a legal successor from a rejected one when either observation may contain one wrong report. This concerns classification, not decoding every individual successor. In contrast with [the exact one-erasure surcharge](https://github.com/eliottcassidy2000/math/blob/a1e0f63dfe516f73d0a79662b345d1949a6c91c4/research/euler-gilbreath-per-cut-exact-one-erasure-surcharge.md), the second-erasure budget does not follow from the noiseless length alone.

* If one clean report suffices, exactly 3 robust reports suffice (use three copies, or 2 erasures would erase the whole packet).
* If exactly two clean reports are necessary, the robust minimum is **4 or 5**. Four iff some linear map sends the discrepancy set into the five weight-at-least-3 vectors in binary dimension four. They form a single **five-element circuit**: four weight-three vectors form a basis and their sum is the all-ones vector. All five images must occur, since any proper subset is independent and admits a linear functional equal to 1 on it. Thus a discrepancy triangle already rules out four. More generally, four works exactly when one can assign five labels to the masks so each linear relation has either all five class parities even or all five odd. That condition ensures the map on the masks extends linearly. Five always works for a clean pair (x,y) by sending x,x,y,y,x+y.
* Triangle-free does not suffice: actual cut **6097** fails the five-label test. Conversely the five-circuit itself is an example requiring two clean and four robust reports. A discrepancy triangle requires two clean and five robust reports.

## Exact finite census and whole-panel bounds

Of the 2,718 cuts with a verified two-report optimum, **22** need four robust reports, and **2,696** need five. 2,695 have a triangle; cut 6097 is the remaining obstruction. All 423 cuts for which the published construction uses more than two reports have triangles, so at least five reports are necessary there. The resulting global bracket is **30,824–31,337** transmitted XOR reports in the per-cut model, with the ordinary source data and wheel unchanged. This is not an exact overall optimum. For the upper bound on a longer clean packet of length k, use r parity bits with k+r at most 2^r−1: in a binary parity-check matrix take all r unit columns for the new bits, and k further distinct nonzero columns for the original bits. No zero or repeated column implies distance at least 3, and adding parities uses only the original physical bit addresses. The specialized four-report cases can use different addresses.

In the replay, canonical label order is valid because the automorphism group of the five-circuit acts as all permutations of its five vectors. Independent input masks can be labeled in that canonical order; every dependent mask is checked immediately when its last basis coordinate is assigned. A solution supplies a linear packet by extending the map from the input span; the replay only prints the census.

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
const codes=mismatches.map(codec);
const winners=[];let lo=0,hi=0,tri=0,exception=null;
for(let i=0;i<N;i++){
 const xs=mismatches[i],k=codes[i].length;
 if(!k)continue;
 if(k===1){lo+=3;hi+=3;continue;}
 const S=new Set(xs);let triangle=false;
 out:for(let j=0;j<xs.length;j++)for(let h=0;h<j;h++)if(S.has(xs[j]^xs[h])){triangle=true;break out;}
 if(triangle)tri++;
 const small=!triangle&&four(xs).ok;
 if(small)winners.push(i+1);
 if(!triangle&&!small)exception=i+1;
 lo+=small?4:5;
 let r=2;while(k+r>(1<<r)-1)r++;
 hi+=small?4:k+r;
}
if(lo!==30824||hi!==31337||winners.length!==22||tri!==3118||exception!==6097)throw Error("census mismatch");
console.log({lo,hi,winners,tri,exception});

```
