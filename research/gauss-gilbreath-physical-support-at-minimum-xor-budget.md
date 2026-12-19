# Minimum physical support at the minimum Gilbreath XOR budget

The [11,814-report optimum](https://github.com/eliottcassidy2000/math/blob/6b3a404063401b0fa4f7cba7fbf0bce683d15dae/research/gauss-gilbreath-linear-packets-exact-budget.md) on the finite 8,192-gap frontier can be attained touching exactly **17,297 individual off-wall bit addresses**, and no fewer. The previous 11,814-report witness touched 27,593 addresses. There are just **264** more physical reads than in the [17,033-raw-report optimum](https://github.com/eliottcassidy2000/math/blob/3bab9cbb45521880b9c6fe8af1453513dd434316/research/gauss-gilbreath-sparse-off-wall-bit-bank-eleven-wheel-tests.md), while transmitting 5,219 fewer reports. This is an exact lexicographic optimum, transmission budget first. It counts support separately at each cut. It still assumes the source residues, positive cap, starting mark and eight exact early wheel predicates; no wall colors or depth-64 bit are used.

| Required XOR reports at a cut | Cuts | Total minimum physical reads |
|---:|---:|---:|
| 0 | 4 | 0 |
| 1 | 5,047 | 8,678 |
| 2 | 2,719 | 7,017 |
| at least 3 | 422 | 1,602 |

## Proof

At a cut with exactly one report, eliminate the linear constraints that say every rejected mask returns 1. Each physical bit then contributes one column to the reduced syndrome. Breadth-first search in the syndrome graph, starting at zero and adding one available column per edge, finds the shortest path to the required syndrome. A shortest path cannot use the same column twice, since canceling the two steps would preserve the endpoint. This proves the support optimum even though the initial elimination need not return a sparse row.

At two or more reports, first merge columns giving identical values on every rejected mask. There is never a need to touch two equivalent columns, since all their contributions can be combined at one representative. Search increasing support sizes, applying a necessary condition at each step: any rejected mask not yet touched needs one of its available columns in the eventual support. When all masks are touched, project them to the chosen coordinates. A support of size s admits r reports exactly when the allowed part of F₂ˢ contains a kernel of dimension at least s−r. It suffices to search dimension s−r: any larger kernel contains one of that dimension. For two reports the replay searches for two projected rows whose union of rejected positions covers the full set. For larger report counts it builds a candidate kernel one independent direction at a time. Every point in the new coset must avoid the projected masks. Taking a basis of the annihilator yields the actual XOR rows.

A bounded search proves the lower support count at all but the last tested sizes for cuts 18, 19, and 22. At those cuts the named banks touch 10, 7, and 8 coordinates. Cut 18 also has a ten-coordinate ordinary cover lower bound. At cuts 19 and 22 the exhaustive smaller sizes prove lower bounds 7 and 8, respectively. Each named bank passes all mismatch tests, making all three counts exact. All final packets are separately replayed without consulting the other measured off-wall positions.

The result solves the physical-support question for the shortest packets in this exact-frontier model. It does not optimize verifiers allowed to admit different safe frontiers, and it is not an infinite Gilbreath theorem.

## Standalone replay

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

const v=replay(K,false),w=replay(K,true),early=K.slice(0,65).flat().length,union=K.reduce((z,b)=>z+pop(b.reduce((a,c)=>a|c,0n)),0);
if(lo!==11814||hi!==11814||v.reset!==1||w.last!==12)throw Error("not exact");

function rowsFor(M){
 const piv=new Map(), use=[],rhs=[];
 const P=M.reduce((a,b)=>a|b,0n);
 for(let w of M){let t=1;
    while(w){const j=w&-w;if(!piv.has(j)){piv.set(j,[w,t]);use.push(w);rhs.push(t);break;}const [q,b]=piv.get(j);w^=q;t^=b;}
    if(!w&&t)return null;
 }
 const r=use.length;
 if(r>26)throw Error("rank overflow");
 let target=0, cols=[];for(let i=0;i<r;i++)if(rhs[i])target|=1<<i;
 for(let p=P;p;p&=p-1n){const b=p&-p;let q=0;for(let i=0;i<r;i++)if(use[i]&b)q|=1<<i;if(q)cols.push([q,b]);}
 return {r,target,cols};
}
function minSupport1(M){
 const z=rowsFor(M);if(!z)return null;
 const {r,target,cols}=z,Q=[0], seen=new Int16Array(1<<r).fill(-1), last=new Int16Array(1<<r);
 seen[0]=0;
 for(let h=0;h<Q.length&&seen[target]<0;h++)for(let j=0;j<cols.length;j++){
    const t=Q[h]^cols[j][0];if(seen[t]>=0)continue;
    seen[t]=seen[Q[h]]+1;last[t]=j;Q.push(t);
 }
 if(seen[target]<0)throw Error("no solution");
 let v=0n;
 for(let q=target;q;){const [s,b]=cols[last[q]];v^=b;q^=s;}
 return [seen[target],v];
}

function subsetSupport(M,k,max=5000000){
 const all=(1n<<BigInt(M.length))-1n, E=new Map();
 let p=M.reduce((a,b)=>a|b,0n);
 while(p){const b=p&-p;p-=b;let v=0n;for(let i=0;i<M.length;i++)if(M[i]&b)v|=1n<<BigInt(i);if(!E.has(v))E.set(v,b);}
 const V=[...E.keys()],B=[...E.values()], D=V.map((_,i)=>1n<<BigInt(i));
 const hit=M.map((_,u)=>V.map((q,i)=>(q&(1n<<BigInt(u)))?i:-1).filter(i=>i>=0)).sort((a,b)=>a.length-b.length);
 const uniq=new Set(); let calls=0,halt=false;
 function go(seen,U,W,cover,dep){
   if(halt)return null;
   if(uniq.has(seen))return null;uniq.add(seen);
   if(++calls>max){halt=true;return null;}
   if(cover===all){
     for(let a=1;a<U.length;a++)for(let b=1;b<a;b++)if((U[a]|U[b])===all)return [W[a],W[b]];
   }
   if(dep===k)return null;
   const cand=hit.find(indices=>indices.every(i=>!(D[i]&seen)))??V.map((_,i)=>i);
   for(const j of cand)if(!(D[j]&seen)){
      const v=V[j],b=B[j],r=go(seen|D[j],U.concat(U.map(x=>x^v)),W.concat(W.map(x=>x^b)),cover|v,dep+1);
      if(r)return r;
   }
   return null;
 }
 const ans=go(0n,[0n],[0n],0n,0);return {ans,calls,halt};
}

const pc=x=>{let p=0;while(x){x&=x-1n;p++;}return p;};
function support(M,r,maxSize,limit){
 const all=(1n<<BigInt(M.length))-1n,E=new Map();
 let p=M.reduce((a,b)=>a|b,0n);
 while(p){const b=p&-p;p-=b;let v=0n;for(let i=0;i<M.length;i++)if(M[i]&b)v|=1n<<BigInt(i);if(!E.has(v))E.set(v,b);}
 const V=[...E.keys()],B=[...E.values()], D=V.map((_,i)=>1n<<BigInt(i));
 const hit=M.map((_,u)=>V.map((q,i)=>(q&(1n<<BigInt(u)))?i:-1).filter(i=>i>=0)).sort((a,b)=>a.length-b.length);
 let calls=0,halt=false;
 const chosen=[];
 function tryKernel(s){
   const d=s-r;
   if(d===0)return chosen.map(i=>B[i]);
   const forbidden=new Set(M.map(m=>chosen.reduce((a,j,t)=>a|(((m&B[j])!==0n?1:0)<<t),0)));
   function ext(Z,n,last){
     if(n===d)return Z;
     if(++calls>limit){halt=true;return null;}
     for(let x=last+1;x<(1<<s);x++)if(Z.every(v=>!forbidden.has(v^x)&&!Z.includes(v^x))){
        const res=ext(Z.concat(Z.map(y=>y^x)),n+1,x);
        if(res)return res;if(halt)return null;
     }
     return null;
   }
   const K=ext([0],0,0); if(!K)return null;
   const out=[],P=new Map(),Ks=[];for(let j=1;j<K.length;j*=2)Ks.push(K[j]);
   for(let a=1;a<(1<<s)&&out.length<r;a++)if(Ks.every(x=>!(pc(BigInt(a&x))&1))){
      let y=a;while(y){const b=y&-y;if(P.has(b))y^=P.get(b);else{P.set(b,y);out.push(chosen.reduce((u,j,z)=>u^((a>>z&1)?B[j]:0n),0n));break;}}
   }
   if(out.length!==r)throw Error("wrong kernel");
   return out;
 }
 for(let k=r;k<=maxSize;k++){
    const uniq=new Set();
    function go(seen,cover,dep){
      if(halt)return null;
      if(uniq.has(seen))return null;uniq.add(seen);
      if(++calls>limit){halt=true;return null;}
      if(dep===k)return cover===all?tryKernel(dep):null;
      const cand=hit.find(indices=>indices.every(i=>!(D[i]&seen)))??V.map((_,i)=>i);
      for(const j of cand)if(!(D[j]&seen)){
         chosen.push(j);const q=go(seen|D[j],cover|V[j],dep+1);chosen.pop();
         if(q)return q;if(halt)return null;
      }
      return null;
    }
    const ret=go(0n,0n,0);if(ret)return {ret,k,calls};if(halt)return {ret:null,k,calls};
 }
 return {ret:null,k:maxSize+1,calls};
}

function rawCover(raw){
 const X=[...new Set(raw)].sort((a,b)=>pop(a)-pop(b)), R=[];
 for(const x of X)if(!R.some(b=>(x&b)===b))R.push(x);
 const T=new Map();
 function get(ms){
   if(!ms.length)return 0;
   const k=ms.join();if(T.has(k))return T.get(k);
   let best=Infinity;
   for(let c=ms[0];c;c&=c-1n){const b=c&-c;best=Math.min(best,1+get(ms.filter(x=>!(x&b))));}
   T.set(k,best);return best;
 }
 return get(R);
}
let low=0,upper=0,gaps=[];
for(let i=0;i<N;i++){
 const k=K[i].length,m=M[i];if(!k)continue;
 let bank,min;
 if(k===1){const a=minSupport1(m);min=a[0];bank=[a[1]];}
 else if(k===2){
   for(let z=2;z<=7;z++){const c=subsetSupport(m,z,300000);if(c.halt)throw Error("cost limit");if(c.ans){min=z;bank=c.ans;break;}}
 }else{
   const a=support(m,k,k+4,300000);
   if(a.ret){min=a.k;bank=a.ret;}
   else {const [i0,count,rows]=[[18,10,["16781316","36932","1073808389","67112960"]],[19,7,["257","1073741856","142868480"]],[22,8,["343597383696","8388609","16779328"]]].find(c=>c[0]===i+1);
       min=Math.max(a.k,rawCover(m));bank=rows.map(BigInt);
   }
 }
 if(!bank||bank.length!==k||m.some(u=>bank.every(v=>!parity(u&v))))throw Error("invalid support");
 const b=pop(bank.reduce((a,b)=>a|b,0n));if(b<min)throw Error("invalid lower");
 if(min!==b)gaps.push([i+1,min,b]);low+=min;upper+=b;K[i]=bank;
}
if(low!==17297||upper!==17297||replay(K,false).reset!==1||replay(K,true).last!==12)throw Error("wrong total");

console.log({low,upper,gaps,reports:K.flat().length});
```
