# Minimum physical support for the shortest two-erasure Gilbreath packets

The exact per-cut optimum on the fixed discrepancy frontier is **31,322 XOR reports and 17,346 physical bit reads**, optimizing transmissions first. This tolerates two flagged losses or one wrong report at each cut. It takes only **49 more physical reads** than [the minimum-support clean optimum](https://github.com/eliottcassidy2000/math/blob/1198c8223c3ef4aaf11d4991a7bfcfe0e456f9ed/research/gauss-gilbreath-physical-support-at-minimum-xor-budget.md), whose packets use 17,297 physical positions. For distance four the analogous optimum is **39,510 reports on the same 17,346 physical positions**: append parity to each nonempty packet for the upper bound; puncture one report per cut for the lower bound.

The [known transmission optimum](https://github.com/eliottcassidy2000/math/blob/06db30412dc1d24499ea1bee18161ca407cc50a6/research/gauss-gilbreath-two-erasure-linear-packets-exact.md) is per cut. At all but 22 cuts its length is precisely the length of a Hamming extension of a shortest clean packet. Applying that extension to a minimum-support clean packet achieves the same physical support, and each explicit packet is checked on every original discrepancy. For the exceptions, four-report packets use either four or five physical bits, adding a total of 49 bits over the clean optimum at those cuts.

## Lower bound for physical support

* If a cut has three reports, every report separately must distinguish every rejected discrepancy. The clean support lower bound then applies even if the three rows are different.
* At a nonexceptional cut where the raw cover bound equals the clean minimum support, every robust packet also needs at least that many physical coordinates: leaving a discrepancy uncovered sends it to zero.
* This leaves 52 nonexceptional cuts to test. For each candidate support size between the raw bound and the clean minimum, enumerate supports after merging equivalent physical columns. Project the exact discrepancy set and test for a linear map of the required shortest robust length. Quotienting equal output-column histories and testing unfinished coset domains is the same exact distance-three feasibility test as in the original census. All 52 exclude every smaller support; no search reaches a cut-off.
* At the 22 exceptional cuts, exhaust projected supports against the five-word criterion for four reports. The chosen packet must map all projected rejected words to 0111, 1011, 1101, 1110, or 1111. Those five labels are interchangeable under linear automorphisms because their only relation is their total sum. Each successful projected packet is lifted to its physical columns and checked directly.

Equivalent physical columns have identical bits on every discrepancy. Their contributions can be combined on a single representative without changing any relevant output. The support search branches on an untouched discrepancy when there is one; a covering completion must choose a column that touches it. All results are for the fixed measured finite frontier, not an unrestricted observer or the infinite conjecture.

## Replay

Append after the [minimum clean-support replay](https://github.com/eliottcassidy2000/math/blob/1198c8223c3ef4aaf11d4991a7bfcfe0e456f9ed/research/gauss-gilbreath-physical-support-at-minimum-xor-budget.md). It supplies the raw masks M, the sparsest shortest clean packets K, and rawCover. The per-cut four-report cases and total transmission bound are the already proved ones cited above.

```js
{
const bitindex=(b)=>b.toString(2).length-1;function pop(x){let a=0;while(x){x&=x-1n;a++;}return a;}const parity=x=>pop(x)&1;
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

function optRob(M,n,lo,hi){
 const uniques=new Map();
 let p=M.reduce((a,b)=>a|b,0n);
 for(;p;p&=p-1n){const b=p&-p;const str=M.map(x=>x&b?1:0).join("");if(!uniques.has(str))uniques.set(str,b);}
 const B=[...uniques.values()],active=B.reduce((x,y)=>x|y,0n);
 let calls=0,halts=0;
 for(let k=lo;k<hi;k++){
  const T=new Set();
  function go(s,dep){
   if(T.has(s))return null;T.add(s);
   const u=M.find(x=>!(x&s));
   if(dep===k){if(u!==undefined)return null;const X=[...new Set(M.map(x=>x&s))];const Q=makeBasis(X);const z=linearWithDistance(Q,n,200000);calls+=z.nodes;if(z.halt){halts++;return null;}return z.ok?build(X,z,n):null;}
   let p=(u??active)&active&~s;
   for(;p;p&=p-1n){const c=go(s|(p&-p),dep+1);if(c)return c;}
   return null;
  }
  const R=go(0n,0);if(R)return {k,calls,halts,bank:R.map(String)};
 }
 return {k:hi,calls,halts,bank:null};
}
function supportMin(M,robust){
const all=M.reduce((a,b)=>a|b,0n), uniq=new Set(),B=[];for(let p=all;p;p&=p-1n){const b=p&-p,key=M.map(w=>w&b?1:0).join();if(!uniq.has(key)){uniq.add(key);B.push(b);}}
function test(s){let res=null;function go(lo,k,mask){if(!k){const xs=[...new Set(M.map(x=>x&mask))];if(xs.includes(0n))return false;if(robust){const R=shortFour(xs);if(!R)return false;res=[mask,R];return true;}
let V=[0n];for(const b of B)if(b&mask)V=V.concat(V.map(x=>x^b));for(const a of V)for(const b of V)if(xs.every(x=>parity(x&a)||parity(x&b))){res=[mask,[a,b]];return true;}return false;}
for(let i=lo;i<=B.length-k;i++)if(go(i+1,k-1,mask|B[i]))return true;return false;}go(0,s,0n);return res;}
for(let k=2;k<=B.length;k++){const a=test(k);if(a)return [k,a[0].toString(),a[1].map(String)];}
}
const exceptional=new Set([1952,2083,2398,2400,2698,2859,3210,3362,3737,3998,4013,4074,4773,5321,5828,5866,5920,6089,6767,7059,7295,7596]);
let reads=0,reports=0,add=0,candidates=0;
for(let i=0;i<K.length;i++){
 const m=M[i],k=K[i].length;if(!k)continue;
 const clean=pop(K[i].reduce((x,y)=>x|y,0n));
 let R=hamming(K[i]);
 if(exceptional.has(i+1)){
   const [p,mask,c]=supportMin(m,true);R=c.map(BigInt);
   if(R.length!==4||pop(BigInt(mask))!==p)throw Error("bad four-report case");
   add+=p-clean;
 }else if(k>1){
   const raw=rawCover(m);
   if(raw<clean){candidates++;const a=optRob(m,R.length,raw,clean);if(a.halts||a.k!==clean)throw Error("support lower bound at cut "+(i+1));}
 }
 if(m.some(x=>R.reduce((a,y)=>a+parity(x&y),0)<3))throw Error("bad packet");
 reads+=pop(R.reduce((x,y)=>x|y,0n));reports+=R.length;
}
if(candidates!==52||add!==49||reads!==17346||reports!==31322)throw Error("wrong joint budget");
console.log({reports,reads,candidates,add});
}
```
