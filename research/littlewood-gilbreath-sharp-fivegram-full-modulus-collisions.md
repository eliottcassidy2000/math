# At sharp five-gram width an entire fixed-modulus tape can still lose first failure

Width fifteen is [the sharp wheel-admissible width for pinned directed five-grams](https://github.com/eliottcassidy2000/math/blob/73484f845dddafa726110a687f51dd83917d8ef7/research/littlewood-gilbreath-fivegram-sharp-wheel-width-fifteen.md). At exactly that width, a preselected modulus (M), however large, cannot recover the local first failure, even after reading every half-gap residue. Furthermore if the whole tapes agree modulo 15, there is only **one possible family up to exchanging the tapes** for a wheel-admissible depth alias. Its shortest shared-wheel span is **282**.

```
A = 1 2 4 8 16  x 4 8 16 2 4 8 16 2 z
B = 1 2 4 8 16  2 4 8 16 x 4 8 16 2 z
```

The two tapes share both five-letter ends and the five-gram multiset. In the folded tape with x=2, slots 6 and 10 each have the same four-letter left context (2,4,8,16) and the same four-letter right context (4,8,16,2). Replacing the central 2 by x at either one of those slots therefore removes and adds the same five-gram submultisets. The two slots are unpinned.

For (x>32), A first fails at depth 5, since the right-edge difference against the fixed dyadic prefix gives (x-31). B first fails at depth 6, with leading value 3 computed from its first seven letters. The equalities do not depend on the last gap (z).

Choose (z=3) and (x=2+\operatorname{lcm}(M,19\#)t), with a positive integer (t). Then the tapes agree coordinatewise modulo (M). The two lists of physical offsets share the first six and last six sites, so their union contains at most 20. For every prime through 19 the residues of both lists are those of the folded (x=2) tape. The offset list there is
```
0 2 6 14 30 62 66 74 90 122 126 134 150 182 186 192
```
and misses (1,1,3,5,4,3,1,3) modulo (2,3,5,7,11,13,17,19) respectively. No larger prime can be covered. This is a common-wheel construction for every modulus, not just individual admissibility in each window. The direct small example (x=47,z=3) already agrees modulo 15 and has span 282. As in the [four-gram construction](https://github.com/eliottcassidy2000/math/blob/1c425be9160bb3de224b1420fe1febba6b72d3cb/research/littlewood-gilbreath-sharp-fourgram-arbitrary-modulus-collision.md), actual consecutive-prime realizations follow only conditionally on Dickson, via fixed separation and distinct CRT guards at omitted interior sites.

## Exhaustion for the mod-15 read and minimum span

Use the six possible exact five-letter live prefixes from the sharp-width proof. Pins fix both ends; the five-gram inventory fixes the multiset on the five hidden positions. For every permutation of those positions, match uncanceled grams and form their most general equality partition, rejecting an identification of two different known prefix values. There is no need to enumerate coarsenings separately for the lower bound: any equality required by a matching really holds, and permitting free labels to coincide can only enlarge the modular tests; a nonidentical numerical pair cannot arise from an identically labeled pattern. The two static modular tests at 3 and 5 identify the classes of every pair of corresponding positions (they agree modulo 15), and then ask if the resulting quotient word is admissible. The six lists of most general patterns have sizes 178,178,178,178,258,178. Exactly two ordered patterns pass, the displayed family and the same pair in the opposite order. In particular, a width-fifteen collision for any modulus divisible by 15 must be of this form, with (x=2\pmod{15}).

The equal-word case (x=2) is irrelevant. For (x=17) and (x=32) the union already covers mod 7 before the final gap, so the smallest possible (x) on a shared wheel is 47. At (x=47), the two smaller tails (z=1,2) fail mod 5 and mod 3 respectively. The span formula is (182+2(x+z)), so (x=47,z=3) is the minimum. This last lower bound concerns a common start phase; it does not assert the same minimum for separate starts.

## Replay

```js
function collect(k,w,P){
 let out=new Map(),idx=Array.from({length:w},(_,i)=>i),H=idx.slice(k,w-k);
 function perm(a){if(!a.length)return [[]];return a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(t=>[v,...t]));}
 for(const h of perm(H)){
  const B=idx.slice();h.forEach((x,i)=>B[k+i]=x);
  let diff=idx.slice(0,w-k+1).filter(i=>B.slice(i,i+k).some((x,j)=>x!==i+j));
  if(!diff.length)continue;
  function visit(i,used,M){
   if(i===diff.length){
    let C=B.map(x=>M[x]);if(M.every((x,j)=>x===C[j]))return;
    let t=new Map();function can(i){if(!t.has(i))t.set(i,t.size);return t.get(i);}
    let X=M.map(can),Y=C.map(can);
    out.set(X.join()+"/"+Y.join(),[X,Y,t.size]);return;
   }
   for(let z=0;z<diff.length;z++)if(!(used>>z&1)){
    let T=M.slice(),ok=true;
    for(let b=0;b<k;b++){
     let p=T[diff[i]+b],q=T[B[diff[z]+b]];if(p===q)continue;
     if(p<k&&q<k&&P[p]!==P[q]){ok=false;break;}
     let u=Math.min(p,q),v=Math.max(p,q);for(let j=0;j<w;j++)if(T[j]===v)T[j]=u;
    }
    if(ok)visit(i+1,used|1<<z,T);
   }
  }
  visit(0,0,idx.map((i)=>i<k?P.indexOf(P[i]):i));
 }
 return [...out.values()];
}function admits(A,B,n,p,joint=true){
 const x=Array(n).fill(0);x[0]=1%p;x[1]=2%p;const all=(1<<p)-1;
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}
 return false;}
 return walk(2);
}
function ad(A,B,n,p,x0,joint=true){
 const x=Array(n).fill(-1), all=(1<<p)-1;for(let j=0;j<x0.length;j++){let t=A[j],z=x0[j]; if(x[t]!==-1&&x[t]!==z)return false; x[t]=z;}
 function mask(a){let s=0,m=1;for(const g of a){s=(s+x[g])%p;m|=1<<s;}return m;}
 function walk(i){if(i===n){let a=mask(A),b=mask(B);return joint?(a|b)!==all:a!==all&&b!==all;}
 if(x[i]>=0)return walk(i+1);for(let a=0;a<p;a++){x[i]=a;if(walk(i+1))return true;}x[i]=-1;return false;}
 return walk(0);
}


function fold(A,B,n){
 let U=Array.from({length:n},(_,i)=>i);
 for(let i=0;i<A.length;i++){let a=U[A[i]],b=U[B[i]],k=Math.min(a,b),l=Math.max(a,b);if(k!==l)U=U.map(x=>x===l?k:x);}
 let m=new Map();return A.map(x=>{x=U[x];if(!m.has(x))m.set(x,m.size);return m.get(x)});
}
function OK(a,p,prefix){return ad(a,a,Math.max(...a)+1,p,prefix.map(x=>x%p),false)}


const P=[[1,2,4,8,16],[1,2,4,8,12],[1,2,4,8,10],[1,2,4,8,6],[1,2,4,6,2],[1,2,4,6,8]];
const C=P.map(p=>collect(5,15,p));
const R=C.map((L,i)=>L.filter(q=>[3,5].every(p=>OK(fold(...q),p,P[i]))));
if(String(C.map(x=>x.length))!=="178,178,178,178,258,178"||String(R.map(x=>x.length))!=="2,0,0,0,0,0")throw Error("patterns");
const A=[0,1,2,3,4,5,2,3,4,1,2,3,4,1,6],B=[0,1,2,3,4,1,2,3,4,5,2,3,4,1,6];
const key=(a,b)=>a.join()+"/"+b.join();
if(String(R[0].map(([a,b])=>key(a,b)).sort())!==String([key(A,B),key(B,A)].sort()))throw Error("family");

function tapes(x,z){return [[1,2,4,8,16,x,4,8,16,2,4,8,16,2,z],
                            [1,2,4,8,16,2,4,8,16,x,4,8,16,2,z]];}
function off(w){let s=0;return [0,...w.map(x=>s+=2*x)];}
function U(x,z){return [...new Set(tapes(x,z).flatMap(off))];}
function covers(u,p){return new Set(u.map(x=>x%p)).size===p;}
function depth(v){let j=0;while(v.length&&v[0]===1){j++;v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));}return j;}
function rec(w){return [w.slice(0,5),w.slice(-5),w.slice(4).map((_,i)=>w.slice(i,i+5).join(",")).sort()].join("|");}
const p19=[2,3,5,7,11,13,17,19],W=p19.reduce((a,b)=>a*b,1);
if(W!==9699690||p19.some(p=>covers(U(2,3),p)))throw Error("folded wheel");
for(let x of [17,32])if(!covers(tapes(x,1).flatMap(w=>off(w.slice(0,-1))),7))throw Error("small x");
if(!covers(U(47,1),5)||!covers(U(47,2),3)||Math.max(...U(47,3))!==282)throw Error("small tail");
for(let x of [47,2+W,2+101*W]){
 const [a,b]=tapes(x,3);if(rec(a)!==rec(b)||U(x,3).length>20||
   depth(a)!==5||depth(b)!==6||p19.some(p=>covers(U(x,3),p)))throw Error("witness");
}
```
