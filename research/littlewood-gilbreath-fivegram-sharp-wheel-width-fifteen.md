# Fifteen is the sharp wheel width for a pinned directed five-gram alias

The sharp width progression for the *wheel-admissible* local Gilbreath order problem is 10 for [three-grams](https://github.com/eliottcassidy2000/math/blob/a40ac1e0966a995fd3cb74fc13b18bfb8546f77a/research/gilbreath-trigram-common-wheel-sharp-width-ten.md), 13 for [four-grams](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md), and **15 for five-grams**. Fix both five-letter ends and retain the directed five-gram inventory. The lower bound even permits different initial wheel residues for the two tapes. The example has a common allowed residue at every prime. This does not claim an unconditional pair of actual consecutive-prime windows.

Use
```
A = (1,2,4,8,16, 2,4,8,16, 45,2,4,8,16, 2)
B = (1,2,4,8,16, 45,2,4,8,16, 2,4,8,16, 2).
```
In the five-gram graph the head reaches state (2,4,8,16); then the two loops append (2,4,8,16) and (45,2,4,8,16) in opposite orders, followed by the common exit 2. The span is 276. Their local leading difference traces first fail at depths 6 and 5, respectively. The union of offset sites misses a residue at every prime. To realize the windows conditionally, place their starting points a distance H apart, with H greater than the span and divisible by all primes up to 31. The union test handles primes ≤31 and the combined 32 sites cannot obstruct larger primes. The [distinct CRT guards construction](https://github.com/eliottcassidy2000/math/blob/07537d57e0212366d3b74de95970f5d6ea633a47/research/littlewood-gilbreath-trigram-alias-common-all-prime-wheel.md) turns Dickson's conjecture into infinite *consecutive* realizations for this fixed separation.

## Exhaustion below width 15

Up through width 11 the pinned ends and total five-gram sum determine all letters. In widths 12,13,14 there are two, three or four hidden letters. Their unordered multiset is recovered from the letter inventory of the five-grams: each hidden position has weight five, so subtract the known endpoint contributions. As in the four-gram proof, enumerate all permutations of that multiset and all matchings between the uncanceled five-gram indices. Union-find gives the most general equality pattern for each matching; this covers an unbounded positive alphabet. There are 10, 54, and 386 distinct ordered patterns respectively before imposing the prefix and wheels.

A mismatch requires five common leading ones. Start from (1), use the exact append inverse for each next letter (invert each absolute difference, then retain positive values), and impose the wheels at 3 and 5 on the prefix. This gives precisely
```
(1,2,4,8,16), (1,2,4,8,12), (1,2,4,8,10),
(1,2,4,8,6),  (1,2,4,6,2),  (1,2,4,6,8).
```
For every width below 15, every one of its equality patterns and every prefix above fails at least one of the independent modular tests at 3, 5, and 7. A modular coloring of the equality classes is only a necessary condition, so this already rules out every positive integer realization. The certificate enumerates only equality patterns and residue choices, not bounded gap values.

## Exact replay
```js
function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p]));}
function shape(k,w){
 const idx=Array.from({length:w},(_,i)=>i),H=idx.slice(k,w-k),out=new Map();
 for(const h of perm(H)){
  const B=idx.slice();for(let i=0;i<H.length;i++)B[H[i]]=h[i];
  const diff=idx.slice(0,w-k+1).filter(l=>B.slice(l,l+k).some((x,i)=>x!==l+i));
  if(!diff.length)continue;
  for(const g of perm(diff)){
   const parent=idx.slice();function root(x){while(x!==parent[x])x=parent[x];return x;}
   for(let i=0;i<diff.length;i++)for(let j=0;j<k;j++)parent[root(diff[i]+j)]=root(B[g[i]+j]);
   const mapping=new Map(),A=idx.map(i=>{const j=root(i);if(!mapping.has(j))mapping.set(j,mapping.size);return mapping.get(j);}),C=B.map(i=>A[i]);
   if(A[0]===A[1]||A.every((x,i)=>x===C[i]))continue;
   const key=A.join(",")+"|"+C.join(",");out.set(key,[A,C,mapping.size]);
  }
 }
 return [...out.values()];
}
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
if(String(pfx)!=="1,2,4,8,16,1,2,4,8,12,1,2,4,8,10,1,2,4,8,6,1,2,4,6,2,1,2,4,6,8")throw Error("prefix");
for(const [w,count] of [[12,10],[13,54],[14,386]]){
 const S=shape(5,w);if(S.length!==count)throw Error("shape count");
 for(const a of pfx)if(S.some(q=>[3,5,7].every(p=>ad(...q,p,a.map(t=>t%p),false))))
  throw Error("short pattern");
}
const A=[1,2,4,8,16,2,4,8,16,45,2,4,8,16,2],B=[1,2,4,8,16,45,2,4,8,16,2,4,8,16,2];
const hist=w=>[w.slice(0,5),w.slice(-5),w.slice(4).map((_,i)=>w.slice(i,i+5).join(",")).sort()].join("|");
if(hist(A)!==hist(B)||!admiss(A,B)||depth(A)!==6||depth(B)!==5||offsets(A).at(-1)!==276)
 throw Error("witness");
```
