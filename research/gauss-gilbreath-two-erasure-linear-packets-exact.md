# Exact two-erasure budget for the finite Gilbreath linear frontier

The exact budget is **31,322 XOR reports** when each source cut may lose two reports, or contain one unflagged incorrect report, and each cut must preserve the original reference frontier. As before this uses the 8,192-gap panel, cap 36, source residues mod 8, starting prime 3, eight exact wheel tests, and no measured wall or depth-64 bits. It is an output budget, not a physical-read budget. The odd-to-even parity extension [proved by Cauchy](https://github.com/eliottcassidy2000/math/blob/9eda370a59d63d279fd97d0d7ac00779cb75cffd/research/cauchy-gilbreath-linear-packet-one-erasure-optimal-overhead.md) gives the exact distance-four budget **39,510**.

This closes [Hadamard's packet census](https://github.com/eliottcassidy2000/math/blob/9fa52d2a290b7e2cdedc46585da438a6be00dfca/research/gilbreath-two-erasure-packet-census.md), including [Littlewood's five-report cases](https://github.com/eliottcassidy2000/math/blob/27d40db2a3fc03d0df10b879ee50434f10e0bcfe/research/littlewood-gilbreath-k4-k6-five-report-frontier.md) and [Riemann's two remaining cuts](https://github.com/eliottcassidy2000/math/blob/a2a355395b2d96fd880f61b8c75d76fa7dae28eb/research/riemann-gilbreath-two-erasure-packets-four-open-cuts.md). Every nonzero discrepancy image needs weight at least three.

## Cut 13: nine reports

Search assignments to an input basis chosen from the rejected masks. When a new basis vector is assigned, check all named discrepancies whose last basis term is that vector. Output columns with identical histories are interchangeable, so it suffices to choose the number of fresh ones in each such group. Also test each unfinished input coset: if there is no output shift making all already-known differences in that coset have weight at least three, the partial assignment cannot extend. The exact eight-column search fails after 91,621 nodes. Nine reports follow from a Hamming extension of the five clean reports.

## Cut 15: twelve reports

Suppose eleven reports work. On any fully rejected seven-dimensional flat W (all its nonzero elements rejected), its image is an [11,7,3] linear code. The eleven parity-check columns are distinct nonzero vectors in F₂⁴. Every nonzero syndrome s occurs on at least three weight-two words: the set of eleven columns intersects its translate by s in at least six points, paired by translation. Thus an output coset with at most two words of weight below three must be the code itself, where the unique such word is zero.

In the input, a translate of W with only one hole (one non-rejected point) therefore forces that hole into the kernel. The first named flat forces **1242** in the compressed mask basis. Close the rejected set under translation by 1242, since it now has zero image. A second flat then forces **3276**. Closing under that translation exposes a fully rejected **eight-dimensional** flat. Its image would be an [11,8,3] code, impossible since 256 disjoint balls of radius one would require 3,072 words in a space of size 2,048. The replay includes the three small lists of flat generators. Twelve reports follow from a Hamming extension of the eight clean reports. This uses affine holes to force zero, not an exhaustive enumeration of eleven-output maps.

## Assembly

The reduced symmetry search also builds the shorter banks for the other sparse unresolved cases. Cut 19 uses six reports by extending its three-report clean bank. The program checks the weight of every rejected successor on the resulting bank and replays startup and reset. A single wrong reply is tolerated in the decision between the target color class and all rejects because their report vectors lie at distance at least three. Nothing here asserts recovery of the physical inputs or an infinite Gilbreath bound.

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
const codes=mismatches.map(codec);

function tris(ms){
 const M=new Set(ms);
 for(let i=0;i<ms.length;i++)for(let j=0;j<i;j++)if(M.has(ms[i]^ms[j]))return true;
 return false;
}
function shortFour(ms){
 const rows=new Map(),B=[];
 for(const y of ms){
  let x=y,c=0;
  while(x){const k=bitindex(x);if(!rows.has(k)){rows.set(k,[x,c^(1<<B.length)]);B.push(y);break;}const [z,w]=rows.get(k);x^=z;c^=w;}
 }
 const C=Array.from({length:B.length},()=>[]);
 for(let x of ms){let n=0;while(x){const [z,w]=rows.get(bitindex(x));x^=z;n^=w;}
   C[31-Math.clz32(n)].push(n);
 }
 const w=new Uint8Array(B.length),ok=new Uint8Array(32);for(let i=1;i<31;i++)ok[i]=+(pop(BigInt(i))===1||pop(BigInt(i))===4);
 function go(j,used){
  if(j===B.length)return true;
  next:for(let i=0;i<=Math.min(used,4);i++){
   w[j]=1<<i;
   for(let m of C[j]){let v=0;while(m){const k=m&-m;v^=w[31-Math.clz32(k)];m^=k;}if(!ok[v])continue next;}
   if(go(j+1,Math.max(used,i+1)))return true;
  }
  return false;
 }
 if(!go(0,0))return null;
 const image=[7,11,13,14,15],out=[];
 for(let j=0;j<4;j++){
  const m=new Map();
  for(let i=0;i<B.length;i++){
   let x=B[i],b=(image[31-Math.clz32(w[i])]>>j)&1;
   while(x){const y=x&-x;if(!m.has(y)){m.set(y,[x,b]);break;}const [z,c]=m.get(y);x^=z;b^=c;}
   if(!x&&b)throw Error("inconsistent");
  }
  let sol=0n;for(const [y,[x,b]] of [...m].sort((a,b)=>a[0]>b[0]?-1:1))if(parity(x&sol)!==b)sol|=y;
  out.push(sol);
 }
 return out;
}
function hamming(packet){
 let r=1;const n=packet.length;while(2**r<n+r+1)r++;
 const col=[];for(let u=1;col.length<n;u++)if(u&(u-1))col.push(u);
 return packet.concat(Array.from({length:r},(_,j)=>packet.reduce((a,m,i)=>a^((col[i]>>j&1)?m:0n),0n)));
}
function codeN(d){if(d===0)return 0;let r=1;while(2**r<d+r+1)r++;return d+r;}
function clique(ms,cap){
 const M=new Set(ms);let max=1;
 function extend(S,start){
  const d=Math.log2(S.length);if(d>max)max=d;if(d===cap)return;
  for(let j=start;j<ms.length;j++){
   const z=ms[j];if(S.includes(z))continue;
   if(S.every(x=>M.has(x^z)||!(x^z))){extend([...S,...S.map(y=>y^z)],j+1);if(max===cap||++spent>=300)return;}
  }
 }
 let spent=0;
 for(let i=0;i<Math.min(ms.length,128)&&spent<300&&max<cap;i++)extend([0n,ms[i]],i+1);
 return max;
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
function pn(x){x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1;}

function makeBasis(M){
 const E=new Map([[0n,0]]), B=[],C=[];
 for(let j=0;E.size<=1<<18;j++){
   let best=0n, score=0;
   for(const x of M)if(!E.has(x)){
     let k=0;for(const y of M)if(E.has(x^y))k++;
     if(k>score){score=k;best=x;}
   }
   if(!score)break;
   B.push(best);
   for(const [x,y] of [...E])E.set(x^best,y|(1<<j));
   C.push(M.filter(x=>E.has(x)&&(E.get(x)>>j)).map(x=>E.get(x)^(1<<j)));
 }
 if(!M.every(x=>E.has(x)))throw Error("archive rank too large");
 return {B,C};
}
function linearWithDistance({B,C},n,lim=10000000){
 const W=new Uint8Array(1<<n);for(let i=1;i<W.length;i++)W[i]=W[i>>1]+(i&1);
 const full=C.flatMap((a,j)=>a.map(x=>x^(1<<j))), future=Array.from({length:B.length},(_,j)=>{
 const m=new Map();for(const x of full)if(x>>j){let h=x>>j;if(!m.has(h))m.set(h,[]);m.get(h).push(x&((1<<j)-1));}
 return [...m.values()].filter(a=>a.length>=4).sort((a,b)=>b.length-a.length);
 });
 const wide=Array.from({length:W.length},(_,i)=>i).filter(x=>W[x]>=3);
 const prefix=new Uint16Array(1<<B.length), image=[];let nodes=0,halt=false;
 function search(j,groups){
   if(j===B.length)return true;
   if(++nodes>lim){halt=true;return false;}
   for(const a of future[j])if(!wide.some(x=>{x^=prefix[a[0]];return a.every(y=>W[x^prefix[y]]>=3);})){return false;}
   const checks=C[j].map(x=>prefix[x]);
   const dims=groups.map(([i,k])=>k);
   function alloc(t,y,offset,z,cut){
      if(halt)return false;
      if(t<groups.length){
        const [x,k]=groups[t];
        for(let a=0;a<=k;a++){
          const mask=(1<<a)-1;
          if(a)cut.push([x|1<<j,a]);
          if(k>a)cut.push([x,k-a]);
          const f=alloc(t+1,y|(mask<<offset),offset+k,z+a,cut);
          if(a)cut.pop();if(k>a)cut.pop();
          if(f)return true;
        }
        return false;
      }
      if(z<3||checks.some(x=>W[x^y]<3))return false;
      // Keep original column ordering. Splitting an equal-prefix group
      // contiguously keeps each new group contiguous.
      image[j]=y;
      for(let x=0;x<(1<<j);x++)prefix[x+(1<<j)]=prefix[x]^y;
      return search(j+1,cut.slice());
   }
   return alloc(0,0,0,0,[]);
 }
 const ok=search(0,[[0,n]]);
 return {ok,halt,nodes,images:ok?image:null};
}

const WIN={15:["47505508","332424","20709624","18683620","23778976","32859420","32657524","16"].map(BigInt),19:["402933129","17195016","8992859537"].map(BigInt)};
const W13=makeBasis(mismatches[12]);
const eight=linearWithDistance(W13,8,100000);
if(eight.ok||eight.halt||eight.nodes!==91621)throw Error("cut 13 not excluded");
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
function build(M,z,n){
 const A=makeBasis(M),out=[];
 if(!z.ok||z.images.length!==A.B.length)throw Error("no assignment");
 for(let j=0;j<n;j++){
   const basis=new Map();
   for(let i=0;i<A.B.length;i++){
      let w=A.B[i],b=(z.images[i]>>j)&1;
      while(w){const l=w&-w;if(!basis.has(l)){basis.set(l,[w,b]);break;}const [v,c]=basis.get(l);w^=v;b^=c;}
      if(!w)throw Error("basis not independent");
   }
   let sol=0n;for(const [l,[v,c]] of [...basis].sort((a,b)=>a[0]>b[0]?-1:1))if(parity(sol&v)!==c)sol|=l;
   out.push(sol);
 }
 return out;
}
const optSmall=new Set([22,155,232,1012,2158,3414,6136,7049,7670,8083]);
let lo=0,hi=0;
const report=[];const packets=[];
for(let n=0;n<N;n++){
 const M=mismatches[n], orig=codes[n],d=orig.length,i=n+1;
 let k=0, bank=[];
 if(d===1){k=3;bank=Array(3).fill(orig[0]);}
 if(d===2){const a=!tris(M)?shortFour(M):null; k=a?4:5;bank=a??hamming(orig);}
 if(d>2){
   const f=clique(M,d);k=codeN(Math.max(2,f));bank=hamming(orig);
   if(optSmall.has(i)||i===28){
      const nn=i===28?5:6;
      const s=linearWithDistance(makeBasis(M),nn,5000);bank=build(M,s,nn);k=nn;
   }else if([25,2081,5498,5843].includes(i)){
      const z=linearWithDistance(makeBasis(M),5,5000);
      if(z.ok||z.halt)throw Error("five reports not excluded");k=6;
   }else if(i===19||i===15){
      // Load and verify explicit masks from the clean optimum certificate.
      bank=hamming(WIN[i]);k=i===19?6:12;
   }else if(i===13)k=9;
 }
 if(M.some(x=>bank.reduce((a,b)=>a+parity(x&b),0)<3)||bank.length!==k)throw Error("failing or nonexact cut "+i);
 packets.push(bank);lo+=k;hi+=bank.length;
 if([13,15,19].includes(i))report.push([i,k]);
}
if(lo!==31322||hi!==31322||replay(packets,false).reset!==1||replay(packets,true).last!==12)throw Error("wrong total");

console.log({lo,hi,report});

```
