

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

const B=(1n<<126n)-1n;const M=cutColors(64,0,"collect",true).banks.map(a=>[...new Set(a.map(m=>m&B))]);const K=M.map(codec);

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
function complement(X,r,W,budget=10000000){
 const bad=new Set(X), n=1<<r, d=Math.log2(W.length);
 // In a quotient chart each coset is given its least numerical representative.
 const all=new Int32Array(n).fill(-1), cos=(x)=>{if(all[x]<0){let low=n;for(const w of W)low=Math.min(low,x^w);for(const w of W)all[x^w]=low;}return all[x];};
 let Q=[0], groups=[], nodes=0;
 for(let v=1;Q.length*W.length<n;v++){
   const c=cos(v);if(!Q.includes(c)){
      groups.push(c);Q=Q.concat(Q.map(x=>cos(c^x)));
   }
 }
 const candidate=new Map(Q.slice(1).map(x=>[x,W.map(w=>x^w).filter(y=>!bad.has(y))]));
 // Choose quotient basis by smallest surviving coset, independent of any lift.
 groups=[];let span=[0];
 for(const x of Q.slice(1).sort((a,b)=>candidate.get(a).length-candidate.get(b).length||a-b)){
    if(!span.includes(x)){groups.push(x);span=span.concat(span.map(y=>cos(y^x)));}
 }
 function rec(cur,l){
    if(++nodes>budget)return "limit";
    if(l===groups.length)return cur;
    const exits=groups.slice(l+1); // Any extension must leave all sampled future cosets open.
    for(const v of candidate.get(groups[l])){
       const ext=cur.map(w=>w^v);
       if(ext.some(w=>bad.has(w)))continue;
       const z=cur.concat(ext);
       if(exits.some(g=>!candidate.get(g).some(x=>z.every(w=>!bad.has(x^w)))))continue;
       const a=rec(z,l+1);if(a)return a;
    }
    return null;
 }
 const out=rec([0],0);return {nodes,out,d,r,sizes:groups.map(g=>candidate.get(g).length)};
}

function lift(A,W){
 let z=0n;
 // W is in insertion order; solve its independent equations from scratch.
 const basis=new Map();
 for(let i=0;i<W.length;i++){
   let w=W[i],b=(A>>i)&1;
   while(w){
      const p=w&-w;if(!basis.has(p)){basis.set(p,[w,b]);break;}
      const [x,y]=basis.get(p);w^=x;b^=y;
   }
   if(!w)throw Error("invalid compression");
 }
 for(const [p,[w,b]] of [...basis].sort((a,b)=>a[0]>b[0]?-1:1))
   if(parity(w&z)!==b)z|=p;
 return z;
}
function complementRows(G,r){
 const T=[];for(let j=1;j<G.length;j*=2)T.push(G[j]);
 const base=new Map();
 for(let a=1;a<(1<<r);a++)if(T.every(v=>!pn(a&v))){
   let x=a;while(x){const b=x&-x;if(base.has(b))x^=base.get(b)[0];else{base.set(b,[x,a]);break;}}
 }
 return [...base.values()].map(([x,a])=>a);
}
let lo=0, hi=0;
const details=[];
for(let i=0;i<N;i++){
 const m=M[i], k=K[i].length;
 let lower=k;
 if(k>=3){
   const [X,r,W]=compress(m);
   const two=exactTwo(m);
   if(two){K[i]=two.map(a=>lift(a,W));lower=2;}
   else if(k===3)lower=3;
   else {
     const w=flats(X,400);
     if(w.slice(1).some(v=>!X.includes(v)))throw Error("not forbidden");
     lower=Math.max(3,Math.log2(w.length));
     for(let j=lower;j<k;j++){const c=improve(m,j);if(c){K[i]=c;break;}}
     if(lower<K[i].length){
       // These three cuts are the only hard cases left.
       const v=flats(X,1500),d=Math.log2(v.length);
       if(d!==lower||v.slice(1).some(x=>!X.includes(x)))throw Error("wrong flat");
       const ans=complement(X,r,v);
       if(ans.out==="limit")throw Error("incomplete");
       if(ans.out){
          K[i]=complementRows(ans.out,r).map(a=>lift(a,W));
          if(K[i].length!==lower)throw Error("wrong kernel codimension");
       }else lower++;
       details.push([i+1,ans.nodes,lower,K[i].length]);
     }
   }
 }
 if(m.some(x=>K[i].every(a=>!parity(x&a))))throw Error("bad bank");
 lo+=lower;hi+=K[i].length;
}

const mismatches=M,codes=K;
if(lo!==11814||hi!==11814)throw Error("clean optimum");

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
function shortSix(ms){
 const rows=new Map(),B=[];
 for(const y of ms){
  let x=y,c=0;
  while(x){const k=bitindex(x);if(!rows.has(k)){rows.set(k,[x,c^(1<<B.length)]);B.push(y);break;}const [z,w]=rows.get(k);x^=z;c^=w;}
 }
 const C=Array.from({length:B.length},()=>[]);
 for(let x of ms){let n=0;while(x){const [z,w]=rows.get(bitindex(x));x^=z;n^=w;}
   C[31-Math.clz32(n)].push(n);
 }
 const w=new Uint8Array(B.length),ok=new Uint8Array(128);for(let i=1;i<127;i++)ok[i]=+(pop(BigInt(i))===1||pop(BigInt(i))===6);
 function go(j,used){
  if(j===B.length)return true;
  next:for(let i=0;i<=Math.min(used,6);i++){
   w[j]=1<<i;
   for(let m of C[j]){let v=0;while(m){const k=m&-m;v^=w[31-Math.clz32(k)];m^=k;}if(!ok[v])continue next;}
   if(go(j+1,Math.max(used,i+1)))return true;
  }
  return false;
 }
 if(!go(0,0))return null;
 const image=[31,47,55,59,61,62,63],out=[];
 for(let j=0;j<6;j++){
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
 const wide=Array.from({length:W.length},(_,i)=>i).filter(x=>W[x]>=5);
 const prefix=new Uint16Array(1<<B.length), image=[];let nodes=0,halt=false;
 function search(j,groups){
   if(j===B.length)return true;
   if(++nodes>lim){halt=true;return false;}
   for(const a of future[j])if(!wide.some(x=>{x^=prefix[a[0]];return a.every(y=>W[x^prefix[y]]>=5);})){return false;}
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
      if(z<5||checks.some(x=>W[x^y]<5))return false;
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

const weight=x=>pop(BigInt(x));
const dot=(a,b)=>weight(a&b)&1;
function mul(x,y){let q=0;for(let i=0;x>>i;i++)if(x>>i&1)q^=y<<i;return q;}
const g=465,C=Array.from({length:128},(_,i)=>mul(i,g));
for(let k of [3,4,5,7,8]){
 const reps=[];
 for(let j=1;j<1<<k;j++){
  let c;
  if(k===3)c=Array.from({length:7},(_,i)=>i+1).concat([1,2,4]).reduce((p,x,i)=>p|dot(x,j)<<i,0);
  if(k===4)c=Array.from({length:15},(_,i)=>i+1).filter(x=>![1,2,3,4].includes(x)).reduce((p,x,i)=>p|dot(x,j)<<i,0);
  if(k===5||k===7)c=C[j];
  if(k===8)c=C[j&127]^((j>>7)?11|1<<15|1<<16:0);
  reps.push(c);
 }
 const n={3:10,4:11,5:13,7:15,8:17}[k];
 if(reps.some(c=>c>>n||weight(c)<5))throw Error("code "+k);
}
function weakCounts(M){
 const [X,r]=compress(M),D=new Set(X);const tri=[];
 for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++)if(D.has(X[i]^X[j]))tri.push([X[i],X[j]]);
 let max=0;
 for(let a=1;a<1<<r;a++)if(tri.every(([x,y])=>pn(a&x)||pn(a&y)))
  max=Math.max(max,X.reduce((n,x)=>n+pn(a&x),0));
 return [X.length,max];
}
function checked(i,n,ok){
 const s=linearWithDistance(makeBasis(M[i-1]),n,30000);
 if(s.halt||s.ok!==ok)throw Error("not checked "+[i,n,JSON.stringify(s)]);
 return s;
}
function liftDistance(M,n,s){
 const B0=makeBasis(M).B;
 for(let x of M){
  let v=0,cur=x;
  // solve elementary linear consistency X=Σlambda_i B_i, then verify the resulting image
  const basis=new Map();
  for(let i=0;i<B0.length;i++){let w=B0[i],t=s.images[i];while(w){
   const j=w&-w;if(!basis.has(j)){basis.set(j,[w,t]);break;}const [a,c]=basis.get(j);w^=a;t^=c;
  }}
  while(cur){const [a,c]=basis.get(cur&-cur);cur^=a;v^=c;}
  if(weight(v)<5||v>>n)throw Error("bad image");
 }
}
let dl=0,du=0,H={},short=[];
for(let i=0;i<N;i++){
 const k=K[i].length,ms=M[i],j=i+1;let lo=0,hi=0;
 if(k===1)lo=hi=5;
 if(k===2){
  if(tris(ms))lo=hi=8;
  else if(shortFour(ms)){
   const s=shortSix(ms);lo=hi=s?6:7;
   if(s){if(ms.some(x=>s.reduce((v,y)=>v+parity(x&y),0)<5))throw Error("6 bad");short.push(j);}
  }else{
   if(j!==6097)throw Error("other nontriangle");
   liftDistance(ms,7,checked(j,7,true));lo=hi=7;
  }
 }
 if(k>=3){
  const v=clique(ms,k);
  if(v===k)lo=hi={3:10,4:11,5:13,7:15}[k];
  else if([25,5498,5843,2081].includes(j)){
    if(j!==2081){const [l,m]=weakCounts(ms);if(8*m>=5*l)throw Error("8 not ruled out "+j);}
    else checked(j,8,false);
    liftDistance(ms,9,checked(j,9,true));lo=hi=9;
  }else if(j===13){checked(j,11,false);lo=12;hi=13;}
  else if(j===15){
    const [X]=compress(ms),bad=new Set(X);let W=[0];
    for(const a of [3400,1601,961,3287,287,3525,671]){if(W.includes(a))throw Error("not independent");W=W.concat(W.map(x=>x^a));}
    if(W.slice(1).some(x=>!bad.has(x)))throw Error("missing W7");
    lo=15;hi=17;
  }else throw Error("unexpected cut "+j);
 }
 if(lo===undefined||hi===undefined)throw Error("missing code");
 H[[lo,hi].join()]=(H[[lo,hi].join()]||0)+1;dl+=lo;du+=hi;
}
if(dl!==51253||du!==51256||String(short)!=="3362")throw Error(JSON.stringify({dl,du,H,short}));
console.log({dl,du,H,short});
