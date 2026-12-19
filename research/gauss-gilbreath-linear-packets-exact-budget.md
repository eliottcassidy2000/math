# Exact linear-report budget for the finite Gilbreath frontier

The clean minimum is **11,814 XOR reports**, closing the earlier [11,329–11,828 bracket](https://github.com/eliottcassidy2000/math/blob/1b19d38f0f96840ca41fbb6f6d4fbe2b562b5729/research/gauss-gilbreath-linear-packets-on-sparse-off-wall-frontiers.md). This optimizes separate packets that preserve the exact reference successor frontier at every source cut of the 8,192-gap panel. The explicit bank uses 139 reports during the first 65 cuts and touches 27,593 physical bit coordinates overall. It uses no wall or depth-64 color bits and composes with the eight early wheel predicates. The source residues, cap and start stay fixed. This is neither a minimum physical read count nor a proof for infinite prime prefixes.

## Exact ranks

Compress the disagreement masks at each cut to their binary span V. To separate all those masks from zero with r reports is to choose a kernel of codimension at most r disjoint from those nonzero masks. One report is feasible iff the affine equations prescribing 1 on every mask are consistent. For two reports, enumerate the first linear functional; the second must read 1 on every mask the first sends to zero. This resolves every cut whose verified upper bank uses at most three reports, and discovers a two-report bank at cut 28.

For the remaining cuts, if the rejected masks contain every nonzero vector of a subspace W, any kernel avoids W and therefore has codimension at least dim W. The script constructs such subspaces and checks them directly. Explicit separation banks match those dimension bounds except at cuts **13, 15 and 19**. At the lower bound there, the kernel must be a complement of W. Choose a basis of V/W; for each basis vector, try all lifts avoiding the rejected set. A partial assignment is rejected if a linear combination is a rejected mask. A future basis coset is also checked for at least one lift compatible with the current span. This pruning is necessary, so it cannot lose a complement. Exhaustion rules out complements at 13 and 15, and finds one at 19. The exact respective costs are **5, 8, and 3**. All upper banks are checked on every rejected successor; the sparse reports alone are then replayed on the two verifier branches.

The per-cut flagged-erasure overhead proved by [Euler](https://github.com/eliottcassidy2000/math/blob/a1e0f63dfe516f73d0a79662b345d1949a6c91c4/research/euler-gilbreath-per-cut-exact-one-erasure-surcharge.md) and [Cauchy](https://github.com/eliottcassidy2000/math/blob/6bb0576e10b1eb5badb0bb24199b10c50e3bb456/research/cauchy-gilbreath-linear-packet-one-erasure-optimal-overhead.md) now gives the exact **20,002** for one flagged erasure per cut (assuming the other inputs are exact): add one parity to each of the 8,188 nonempty packets, with no new physical input coordinates. It is a separate cost model from individual coordinates or cross-cut decoding.

## Replay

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

console.log({lo,hi,v,w,early,union,details});

```
