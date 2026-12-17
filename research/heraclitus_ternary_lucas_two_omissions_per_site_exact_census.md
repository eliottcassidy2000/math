# Ternary Lucas windows: exact budgets one step beyond the overlap clique

The [pair-overlap obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/1a153c0c83fd448fc436a587c5eb3bb0fd605889/research/gilbreath-odd-lucas-clique-cover-and-unbounded-rounding-loss.md) settles the case of at most one omission per site. To allow two omissions, forbid a *triple* of omitted translates with a common site. Pair overlap continues to hold, so an omission graph would throw away the needed information. The following exhausts the triple test for four ternary Lucas masks.

- Depth 4 on 9 sites: sharp 2-cover size **5**; 4 omissions, 9 labeled optima in 1 rotation class.
- Depth 13 on 27 sites: sharp 6-cover size **22** (counting bound 21); 5 omissions, 513 optima in 19 rotation classes.
- Depth 40 on 81 sites: sharp 14-cover size **74** (counting bound 71); 7 omissions, 4,293 optima in 53 rotation classes.
- Depth 41 on 81 sites (width 42): sharp 22-cover size **76** (counting bound 75); 5 omissions, 7,938 optima in 98 rotation classes. One optimum omits starts 0,3,24,42,60. The 23-cover size is 80 by the pair obstruction: reducing required coverage by one saves four physical reads here.

The depth-4 double cover independently agrees with [the ternary adaptive replay](https://github.com/eliottcassidy2000/math/blob/a0cb6fdab4e0d15f7b49b5c7391ba4211bdd2c2a/research/fermat-p-ary-lucas-regular-cover-quantum-and-adaptive-gap.md). The [double-cover-plus-one theorem](https://github.com/eliottcassidy2000/math/blob/6744e661137faae9f187626762c9a6ab7e2d7a11/research/heraclitus_prime_radix_adaptive_read_equals_double_cover_plus_one.md) then gives six adaptive reads for one bad report, versus eight fixed.

## Exact exhaustive certificate

Bitmask M[x] contains the indexed sites reported by start x. A set of omissions is legal iff M[x]&M[y]&M[z] is zero for all distinct triples in it. Normalize one omission to zero by rotation. In the recursion, C contains only candidates compatible with every pair of already chosen omissions A. When adding x it is enough to check each new pair (a,x). The cardinality bound retains equality to count optima. Double count the incidences of an optimum bank with any of its starts to restore all labeled banks: total=N times the normalized count divided by the number of omissions. For rotation classes choose the least string among rotations with 0 present.

```js
for (const depth of [4,13,40,41]) {
 let N=3; while (N<=depth) N*=3;
 function dig(x) {
   let a=[]; for(let t=N;t>1;t/=3){a.push(x%3);x=Math.floor(x/3);}
   return a;
 }
 const D=dig(depth), all=Array.from({length:N},(_,i)=>i);
 const S=all.filter(i=>dig(i).every((x,j)=>x<=D[j]));
 const M=all.map(i=>S.reduce((b,x)=>b|(1n<<BigInt((i+x)%N)),0n));
 let k=0,max=[];
 function dfs(A,C) {
   if(A.length>k){k=A.length;max=[];}
   if(A.length===k)max.push(A);
   while(C.length && A.length+C.length>=k){
     let x=C.shift(), pairs=A.map(a=>M[a]&M[x]);
     dfs(A.concat(x),C.filter(y=>pairs.every(p=>(p&M[y])===0n)));
   }
 }
 dfs([0],all.slice(1));
 const cls=new Set(max.map(A=>A.map(t=>A.map(i=>(i-t+N)%N)
   .sort((a,b)=>a-b).join(",")).sort()[0]));
 console.log(depth,N-k,N*max.length/k,cls.size,max[0]);
}
```

The result is an indexed-support budget, not a classification of integer apex weights or a prime-wall result. In particular binary width 42 and ternary width 42 are different observers, with different carriers and supports.
