# Sharp five-grams: one gap, different alphabet for shared and separate starts

At the sharp five-gram width fifteen, use the pinned five-letter ends, the directed five-gram inventory and an **ordered bin of half-gap ten** to recover the first leading-one failure. A cut c separates integers at most c from integers greater than c. The bin calibration is fixed before seeing the record.

| Model for two candidates | Minimum number of bins | Every optimal cut list |
|---|---:|---|
| A common allowed start residue at each prime | 3 | (9,c), for 16 ≤ c ≤ 44 |
| Each candidate may have its own allowed start | 4 | (9,15,c), for 16 ≤ c ≤ 44 |

The common-start condition is a compatibility condition on the *pair*, not an intrinsic restriction on either tape by itself. For example the slot-ten values 15 and 16 genuinely collide in the same record with separate legal starts, but the concrete witnesses cannot share a start. No claim about actual consecutive-prime occurrence is made.

**Lower bounds.** Three concrete same-record pairs have slot-ten values (9,10), (15,16), and (16,45). The first and third are common-wheel; the middle is separately admissible and has no common wheel. To separate these pairs, a cut must lie in each applicable one of the disjoint sets {9}, {15}, and [16,44]. Their first-failure pairs are (9,7), (6,5), and (6,5), respectively. The replay checks the full directed records, the fold traces, and every relevant prime.

**Upper bounds without a gap-height cap.** Follow [the sharp width-fifteen proof](https://github.com/eliottcassidy2000/math/blob/62ae33525df8211fdc979a9fa5b8a6bd241f70ee/research/littlewood-gilbreath-fivegram-sharp-wheel-width-fifteen.md) and [Littlewood's slot-ten census](https://github.com/eliottcassidy2000/math/blob/08c62da64a90aa56a0140759681c0f770da2de08/research/littlewood-gilbreath-sharp-fivegram-slot-ten-and-xor-fault-law.md). We reconstruct its 22 necessary templates in the replay: the live five-gap prefix has six possibilities, the middle five gaps permute, matching the affected five-gram occurrences gives equality constraints, and coarsenings allow extra coincidences. At the first position where two tapes disagree the later-failing tape must still read leading one. Enumerate all literal safe prefixes through that position by exact inverse absolute differences. The wheel with separate starts gives a necessary screen for both models. There are ten surviving templates with initial fifth gap 16, and twelve with fifth gap 10.

In these templates slot ten differs and at least one of its competing values is already known (at most 16). A potential bin collision therefore bounds the only unknown nonterminal label by the finite upper cut of that known value's bin. Assign it as a literal integer. If a common final entry remains unknown, compare the two length-fourteen clocks first. If they already differ, test whether any possible tail residue could work at every prime independently, using the same final residue on both tapes at each prime. If both clocks already failed at the same depth, the tail cannot help. If both are still live, only the finite preimages of 1 under either right-edge composition can split the clocks. The replay eliminates every possible bin collision that could disagree in depth, even though the tape alphabet is unbounded. The largest union has 32 sites, so testing primes up to 31 always suffices for an exact shared-wheel check once the entries are known.

## Cross-topic method ledger

- [Staircase survival and address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) distinguishes the first-hit clock from full tape recovery; the marked slot only needs to preserve the former.
- [The LRC anchored deletion audit](https://github.com/eliottcassidy2000/math/blob/62ae33525df8211fdc979a9fa5b8a6bd241f70ee/04-computation/lrc14_anchored_deletion_cover_thm4160_independent_audit.py) suggested intersecting forbidden-address data. The ordered version here is stabbing half-open intervals of possible cuts.
- [The cubic-corner first-face certificate](https://github.com/eliottcassidy2000/math/blob/62ae33525df8211fdc979a9fa5b8a6bd241f70ee/01-canon/theorems/THM-4301-cubic-corner-first-face-keller-extinction.md) suggested isolating early screens from refinements; its Newton-face separability does not carry over to the integer fold.
- [Hardy's sharp slot-nine quantizer](https://github.com/eliottcassidy2000/math/blob/dfda73c8425c5dc01df46a9c22945c59add9ac15/research/gilbreath-width-thirteen-universal-slot-nine-quantizer.md) supplied the ordered-cut target. The five-gram setting changes the sharp alphabet if common-start compatibility is part of the record.

## Exact replay

```js

function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function ad(A,B,n,p,x0,joint=true){
 const x=Array(n).fill(-1), all=(1<<p)-1;for(let j=0;j<x0.length;j++){let t=A[j],z=x0[j]; if(x[t]!==-1&&x[t]!==z)return false; x[t]=z;}
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 if(x[i]>=0)return walk(i+1);for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}x[i]=-1;return false;}
 return walk(0);
}


function extend(a){let v=a.slice(),Last=[];for(let n=v.length;n;n--){Last.push(v[n-1]);for(let i=0;i+1<n;i++)v[i]=Math.abs(v[i]-v[i+1]);}let Q=[1];for(let x of Last.reverse())Q=[...new Set(Q.flatMap(z=>[x+z,...(x>=z?[x-z]:[])]))];return Q.filter(x=>x>0)}
function offsets(A){let b=[0];for(let x of A)b.push(b.at(-1)+2*x);return b;}
const pp=[2,3,5,7,11,13,17,19,23,29,31,37,41,43];
function admiss(A,B=[]){let q=[...new Set([...offsets(A),...offsets(B)])];return pp.every(p=>p>q.length||new Set(q.map(x=>x%p)).size<p);}
function depth(a){let n=a.length,v=a.slice();for(let d=0;n;n--,d++){if(v[0]!==1)return d;for(let i=0;i+1<n;i++)v[i]=Math.abs(v[i]-v[i+1]);}return a.length;}
function leading(k){let x=[[1]];for(let j=1;j<k;j++)x=x.flatMap(a=>extend(a).map(v=>[...a,v]).filter(a=>admiss(a)));return x;}
const pfx=leading(5);

const W=15,K=5,I=[...Array(W).keys()],H=I.slice(K,W-K), runs=[];
for(const prefix of pfx){
 const standard=[...new Set(prefix)];const first=I.map(i=>i<5?prefix.indexOf(prefix[i]):i);
 const shapes=new Map;
 for(const h of perm(H)){
  const b=I.slice();H.forEach((x,i)=>b[x]=h[i]);const d=I.slice(0,W-K+1).filter(i=>I.slice(i,i+K).some(j=>b[j]!==j));
  if(!d.length)continue;
  function meet(i,s,P){
   if(i===d.length){
    const m=new Map;const A=P.map(x=>{if(!m.has(x))m.set(x,m.size);return m.get(x);}),B=b.map(x=>A[x]);
    if(A.some((x,j)=>x!==B[j]))shapes.set(A.join()+":"+B.join(),[A,B,m.size]);return;
   }
   for(let j=0;j<d.length;j++)if(!(s>>j&1)){
    let Q=P.slice(),ok=true;for(let z=0;z<K;z++){let x=Q[d[i]+z],y=Q[b[d[j]+z]];if(x===y)continue;if(x<y)[x,y]=[y,x];if(x<K){ok=false;break;}for(let l=0;l<W;l++)if(Q[l]===x)Q[l]=y;}
    if(ok)meet(i+1,s|(1<<j),Q);
   }
  }meet(0,0,first);
 }
 const pairs=new Map;for(const [a,b,n] of shapes.values()){
 const labels=standard.map((_,i)=>i);
 function rec(M){if(labels.length<n){for(let i=0;i<=M+1;i++){labels.push(i);rec(Math.max(M,i));labels.pop();}return;}
  const A=a.map(i=>labels[i]), B=b.map(i=>labels[i]);const aK=A.join(),bK=B.join();
  if(aK===bK || ![3,5,7].every(p=>ad(A,B,M+1,p,prefix.map(x=>x%p),false)))return;
  pairs.set(aK+":"+bK,[A,B,M+1]);}
 rec(labels.length-1);
 }
 const keep=[];
 function pref(p,n){if(p.length===n)return [p];return extend(p).flatMap(x=>pref([...p,x],n));}
 for(const [a,b,m] of pairs.values()){
  const d=a.findIndex((x,i)=>x!==b[i]);for(const v of pref(prefix,d+1)){
   let val=Array(m).fill(null), seen=new Map, ok=true;
   for(let i=0;i<v.length;i++){const t=a[i],x=v[i];if(val[t]!==null&&val[t]!==x||seen.has(x)&&seen.get(x)!==t){ok=false;break;}val[t]=x;seen.set(x,t);}
   if(ok&&[3,5,7,11,13,17,19,23].every(p=>ad(a,b,m,p,v.map(x=>x%p),false)))keep.push([a,b,val,d]);
  }
 }
 runs.push({prefix,count:shapes.size,pairs:pairs.size,keep});
}

function missed(R,cuts,joint=false){
 const good=(a,b,p)=>joint?new Set([...offsets(a),...offsets(b)].map(x=>x%p)).size<p:[a,b].every(w=>new Set(offsets(w).map(x=>x%p)).size<p);
 const bin=x=>cuts.filter(c=>x>c).length, result=[];
 for(const [a,b,V] of R){
  const ia=a[9],ib=b[9],slot=[ia,ib].find(j=>V[j]===null);
  if(V[ia]===null&&V[ib]===null)throw Error("two free slot values");
  const C=V.slice();
  function finish(){
   if(bin(C[ia])!==bin(C[ib]))return;
   const A=a.slice(0,-1).map(i=>C[i]),B=b.slice(0,-1).map(i=>C[i]);
   if(A.includes(null)||B.includes(null))throw Error("free not tail");
   const q=a.at(-1);if(q!==b.at(-1))throw Error("tail");
   if(C[q]!==null){const x=[...A,C[q]],y=[...B,C[q]];if(depth(x)!==depth(y)&&[3,5,7,11,13,17,19,23,29,31].every(p=>good(x,y,p)))result.push([x,y]);return;}
   const l=depth(A),r=depth(B);
   if(l!==r){for(const p of [3,5,7,11,13,17,19,23,29,31]){
     if(!Array.from({length:p},(_,u)=>u).some(t=>good([...A,t],[...B,t],p)))return;
    }result.push([A,B,"tail maybe"]);return;
   }
   if(l<14)return;
   for(const x of new Set([...extend(A),...extend(B)]))if(!C.includes(x)){
    const X=[...A,x],Y=[...B,x];if(depth(X)!==depth(Y)&&[3,5,7,11,13,17,19,23,29,31].every(p=>good(X,Y,p)))result.push([X,Y]);
   }
  }
  if(slot===undefined)finish();else{
  const mark=C[ia]??C[ib], j=bin(mark);
  if(j===cuts.length)throw Error("unbounded colliding bin");
  for(let x=1;x<=cuts[j];x++)if(!C.includes(x)){C[slot]=x;finish();C[slot]=null;}
  }
 }
 return result;
}

const R=runs.flatMap(x=>x.keep);
if(String(runs.map(x=>x.keep.length))!=="10,0,12,0,0,0")throw Error("patterns");
const witnesses=[[[1,2,4,8,10,8,10,8,10,9,8,10,8,10,2],[1,2,4,8,10,8,10,9,8,10,8,10,8,10,2],[9,7]],[[1,2,4,8,16,2,4,8,16,15,2,4,8,16,2],[1,2,4,8,16,15,2,4,8,16,2,4,8,16,2],[6,5]],[[1,2,4,8,16,2,4,8,16,45,2,4,8,16,2],[1,2,4,8,16,45,2,4,8,16,2,4,8,16,2],[6,5]]];
const rec=a=>[a.slice(0,5),a.slice(-5),a.slice(4).map((_,i)=>a.slice(i,i+5).join(",")).sort()].join("|");
for(const [i,[a,b,f]] of witnesses.entries()){
 if(rec(a)!==rec(b)||String([depth(a),depth(b)])!==String(f)
  ||f[0]===f[1]||!admiss(a)||!admiss(b)||admiss(a,b)!==(i!==1))
  throw Error("witness "+i);
}
for(let c=16;c<=44;c++){
 if(missed(R,[9,15,c]).length||missed(R,[9,c],true).length)throw Error("cut "+c);
}

```
