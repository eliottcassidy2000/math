# Exact Paley square-certificate frontiers from 23 to 41

Use the [odd-prime linked-square recurrence](https://github.com/eliottcassidy2000/math/blob/341bf7a0214cf8ca557e9f0713464ac73ac769f9/research/collatz-linked-square-guards-general-prime-paley-helly-law.md): at precision p^(2k+1), let B_p(k) be the largest size of an inclusion-minimal failing unit-slope bank T−rᵢ on a full disk. Write a for the number of active occupied digits after the first digit test. The following are the next exact frontiers. A dash denotes an impossible frontier entry, not zero.

| p | m(0), m(1), … | B_p(k) |
|---:|---|---|
| 23 | 5, 4 | 4k+5 |
| 29 | 5, 4, 3, 2, 0 | 5·4^k |
| 31 | 5, 4 | 4k+5 |
| 37 | 6, 6, 4, 2, 0 | 6·4^k |
| 41 | 6, 4, 4, 2, –, 0 | 6·5^k |

In particular, at 41 an active clique of size five is possible, but an admissible digit set with exactly four active digits is not. This is a frontier statement about the active set, not the false assertion that the graph has no four-cliques. The graph rows are pure exponentials from the first rung because every nonmaximal affine line aB+m(a) is at most the largest-clique line for all B≥m(0). As usual this is a full-disk certificate bound, not a claim that such a bank occurs in the Collatz atlas.

## Why these scans are exhaustive without a 2^p table

For m(0), translate one root to 0 and append the other roots in increasing order. A minimal empty intersection has the following hereditary property: in every partial root set, each retained root has a private witness, a point covered by all other translates but not its own. If the new translate is C, the old private witnesses must survive intersection with C; the new root has private witness set A\\C, where A is the current common intersection. Empty witness sets can be pruned forever. This yields a search of 2,091 through 49,031 retained recursion nodes across the five new primes.

For m(a), a>0, translate an active digit to 0. Then 0 is occupied and every other root must lie in −Q, since it must read square at 0. The table therefore needs at most 2^((p−1)/2) entries. Compute the intersection for each subset of those roots, require every active digit to be occupied, and require deleting an inactive root to enlarge the intersection. The 0 root is active by construction. These are exactly the conditions of the recurrence, so the computed maxima come with explicit digit witnesses.

```js
function counts(p){
 const full=(1n<<BigInt(p))-1n,one=j=>1n<<BigInt(j),Q=[...new Set(Array.from({length:p},(_,x)=>x*x%p))];
 const T=Array.from({length:p},(_,c)=>Q.reduce((a,x)=>a|one((x+c)%p),0n));
 const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
 let best=0,Z=0, W0=[];
 function dfs(c,A,W,D){
  Z++;
  if(!A){if(D.length>best){best=D.length;W0=D;}return;}
  for(let j=c;j<p;j++){
   const B=A&T[j];if(B===A)continue;
   const V=W.map(x=>x&T[j]);if(V.some(x=>!x))continue;
   dfs(j+1,B,[...V,A^B],[...D,j]);
  }
 }
 dfs(1,T[0],[full^T[0]],[0]);
 const out={0:best},ex={0:W0};
 const roots=Array.from({length:p},(_,i)=>i).filter(i=>i!==0&&(T[i]&1n));
 const n=1<<roots.length,I=new BigUint64Array(n); I[0]=T[0];
 for(let s=0;s<n;s++){
  let D=1n;if(s){const v=s&-s;I[s]=I[s^v]&T[roots[31-Math.clz32(v)]];}
  const A=I[s];
  for(let v=s;v;v&=v-1)D|=one(roots[31-Math.clz32(v&-v)]);
  if(A&~D)continue;
  let ok=true;
  for(let v=s;v;v&=v-1)if(!(A&one(roots[31-Math.clz32(v&-v)]))&&I[s^(v&-v)]===A){ok=false;break;}
  if(!ok)continue;
  let a=pop(A),c=pop(D&~A);
  if(c>(out[a]??-1)){out[a]=c;ex[a]=Array.from({length:p},(_,i)=>i).filter(i=>D&one(i));}
 }
 return {p,out,ex,Z};
}
const need=[[23,[5,4]],[29,[5,4,3,2,0]],[31,[5,4]],[37,[6,6,4,2,0]],[41,[6,4,4,2,null,0]]];
for(const [p,a] of need){const q=counts(p),b=a.map((_,i)=>q.out[i]??null);if(String(a)!==String(b)||Object.keys(q.out).length!==a.filter(x=>x!==null).length)throw Error("frontier "+p);}
```
