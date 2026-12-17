# Thirteen is the sharp wheel-admissible width for pinned four-grams

This extends the [sharp trigram width ten](https://github.com/eliottcassidy2000/math/blob/a40ac1e0966a995fd3cb74fc13b18bfb8546f77a/research/gilbreath-trigram-common-wheel-sharp-width-ten.md) and sharpens the larger [all-k ramp construction](https://github.com/eliottcassidy2000/math/blob/47fe1c73bee8d599cf62e288d6047c298dd55229/research/gilbreath-k-gram-alias-admissible-at-every-prime.md) at k=4. **With identical directed four-gram inventories and both four-letter ends pinned, 13 half-gaps are necessary and sufficient for an all-prime-admissible local leading-one mismatch.** The lower bound even allows the two tapes to have different starts modulo each prime. The witness can use the same starts. This is a sharp statement about wheel-admissible tapes, not an unconditional prime pair.

```
A  1 2 4 8 6 12 12  6 12 12 12 6 40
B  1 2 4 8 6 12 12 12  6 12 12 6 40
```

Their physical span is 266. A first fails at depth 12; B has no failure in its 13 rows. Their combined offset tuple misses residues modulo every prime, verified below (for primes ≥29 there are fewer offset sites than residues). As in the trigram result, placing the second window at a fixed separation exceeding the span and divisible by the primes through 23 makes the combined 28 designated prime sites admissible. Reserving each unwanted intermediate site by a distinct large prime then makes a conditional Dickson construction of paired **consecutive** windows. No unconditional consecutive realization is claimed.

## Why widths at most twelve fail

Up through width 8 the ends give the full tape. At width 9 the total of the letters in all four-grams gives the one hidden value. At widths 10–12, any mismatch requires the wall to survive the first four cells: the positive common prefix starts 1,2, and its third letter is 2 or 4 by the second difference. The modulo-3 wheel eliminates 2. Then the fourth letter is 2,4,6,8 by the third difference; modulo 3 excludes 4, and modulo 5 excludes 2, because the five prefix offsets in half-gap units are 0,1,3,7,9. Hence the only possibilities are (1,2,4,6) and (1,2,4,8).

The histogram of single letters with multiplicity obtained from the four-grams determines the hidden **multiset**: each hidden position has weight four and the exposed contributions are fixed. So enumerate permutations of the hidden block of at most four letters. To avoid any numerical alphabet cutoff, enumerate all bijections between the potentially changed four-grams and impose equality of their four corresponding positions. Union-find gives a most-general equality pattern for each matching. Coarsenings, if any, are already covered when its letter values or residues are assigned. Every valid pair appears, because unchanged index tuples can be canceled from both inventories before matching the remainder. This is the same reason a shared comparison must be made on one address, not two independently chosen lifts.

At width 10 modulo 3 alone rules out every pattern. At width 11 the exact prefixes plus 3 and 5 rule out all patterns. At width 12 two unordered patterns remain, one per fourth letter, under the 3 and 5 wheels. In each the first difference is after the fifth letter x, so that common x must preserve leading one through depth 4. Compute its allowed values without a search cap: append x to a known prefix, compose the absolute differences against the last entry of each of the prefix's rows, then invert those comparisons starting from 1. This gives x∈{2,4,6,8,10} after (1,2,4,6), and the even x in [2,16] after (1,2,4,8). In the first pattern only x=6 passes mod 3 and only x=8 passes mod 5; in the second only x=6 or 12 pass mod 3 and only x=8 passes mod 5. Neither has a joint x, even when each tape uses its own wheel start. The replay checks all of the exact pattern and residue assertions.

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
function admits(A,B,n,p,joint=true){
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

function ex(a){
 a=a.slice();const tail=[];
 for(let n=a.length;n>0;n--){tail.push(a[n-1]);for(let j=0;j<n-1;j++)a[j]=Math.abs(a[j]-a[j+1]);}
 let x=new Set([1]);
 for(const b of tail.reverse()){const y=new Set;for(const v of x){y.add(b+v);if(b>=v)y.add(b-v);}x=y;}
 return [...x].filter(z=>z>0);
}
for(const joint of [false,true]){
 if(shape(4,10).some(q=>ad(...q,3,[1,2],joint)))throw Error("width 10");
 for(const w of [11,12])for(const v of [6,8]){
   const z=shape(4,w).filter(([A])=>new Set(A.slice(0,4)).size===4)
          .filter(q=>[3,5].every(p=>ad(...q,p,[1,2,4,v].map(t=>t%p),joint)));
   if(z.length!==(w===11?0:2))throw Error("residual pattern census");
   if(z.some(q=>ex([1,2,4,v]).some(x=>[3,5].every(p=>ad(...q,p,[1,2,4,v,x].map(t=>t%p),joint)))))throw Error("late prefix");
 }
}
const A=[1,2,4,8,6,12,12,6,12,12,12,6,40],B=[1,2,4,8,6,12,12,12,6,12,12,6,40];
function hist(a){return JSON.stringify([a.slice(0,4),a.slice(-4),a.slice(3).map((_,i)=>a.slice(i,i+4).join(",")).sort()]);}
function fail(a){a=a.slice();for(let t=0,n=a.length;n>0;t++,n--){if(a[0]!==1)return t;for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i]-a[i+1]);}return a.length;}
if(hist(A)!==hist(B)||fail(A)!==12||fail(B)!==13)throw Error("alias");
let off=new Set([0]);
for(const a of [A,B]){let s=0;for(let x of a){s+=2*x;off.add(s);}}
for(const p of [2,3,5,7,11,13,17,19,23])if(new Set([...off].map(x=>x%p)).size===p)throw Error("witness wheel");
if(off.size>=29||Math.max(...off)!==266)throw Error("span");

```
