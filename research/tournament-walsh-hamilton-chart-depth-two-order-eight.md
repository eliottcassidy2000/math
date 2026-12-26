# Walsh evaluation of the strict tournament Hamilton chart: depth two is exact through order eight

26 December 2026. Extends the [all-horizon wiggly observer and finite-depth census through n=7](https://github.com/eliottcassidy2000/each-problem/commit/6abfe225f8332eaaf1c6bb7a5425ddd8dd59b42e). The scalar Hamilton-path observer at depth two distinguishes every one of the **2,097,152 strict size-eight chart states**. At depth one it has 2,096,022 distinct signatures, so depth two is necessary. The algorithm avoids orbit enumeration and avoids doing a separate subset-DP for every board.

## 1. All-chart Walsh evaluation

Let the n-vertex increasing spine be fixed. Mark the m=(n-1)(n-2)/2 nonconsecutive pairs with bits x_e, one denoting reversal relative to increasing order. A permutation P of the n names can be a Hamilton path in a strict chart iff it never steps from i+1 to i. For a surviving permutation, let U(P) be its set of nonconsecutive steps and R(P) its subset traversed backwards. Each free edge is used at most once. Its contribution to the Hamilton count at chart x is exactly
```
2^(-|U|) prod_(e in U) [1+(-1)^(x_e+1[e in R])].
```
Consequently in the Walsh expansion of H, the scaled coefficient (scale=2^(n-1)) at subset Q is
```
A_Q = sum_(eligible permutations P: Q subset U(P))
          2^(n-1-|U(P)|) (-1)^|Q intersect R(P)|.
```
Accumulate these coefficients by enumerating the eligible permutations and all subsets of their at most n-1 marked edges, then run one exact Walsh-Hadamard transform. This takes O(n! * n + n! * 2^(n-1) + m*2^m) scalar integer operations and O(2^m) space (the permutation scan can be recursive). Every output is scale times the exact H at the corresponding named mask. No approximation or graph-isomorphism oracle is involved.

By inclusion-exclusion over the forbidden descending adjacent blocks, the number of eligible permutations is
```
sum_(r=0)^(n-1) (-1)^r binom(n-1,r) (n-r)!.
```
Indeed any set of r descending adjacencies fuses chains of consecutive labels, leaving n-r ordered blocks. At n=8 this gives 16,687 eligible words. The sum of absolute Walsh coefficient contributions is at most 16,687*128, so all signed integer additions at n=8 are safely within a 32-bit integer. The count bound, not a type-guess about the result, justifies the arithmetic.

## 2. Exact ordered signature test

The radius-one signature of x is (H(x), H(x xor 2^0), ..., H(x xor 2^(m-1))). For every exact collision of radius-one signatures, compare all binom(m,2) ordered two-toggle reads; this is equivalent to radius-two language equality because repeated toggle letters cancel and any mask of weight<=2 is a legal word. Use a 32-bit hash only to look up candidate signature collisions: every equal-hash candidate is checked by comparison of the actual ordered integer values. Occupied hash-table slots are never discarded even if hashes differ or signatures coincide. Thus no hash collision can cause a mistaken equality or missed equality.

|n|free bits|states|eligible words|max H|distinct H|radius-one classes|radius-two classes|exact radius-one equal-signature pairs|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|4|3|8|11|5|3|7|8|1|
|5|6|64|53|15|7|64|64|0|
|6|10|1024|309|45|19|1022|1024|2|
|7|15|32768|2119|189|77|32723|32768|76|
|8|21|2097152|16687|661|320|2096022|2097152|1192|

At n=8 the sum of all H values is 815,136,768. All 1,192 radius-one collision pairs separated within radius two. For example masks 2441 and 32972 agree at radius one with H=45 (lexicographic free-pair order 02,03,...,07,13,...,57). They separate at some two-toggle query. The independent Hamilton subset-DP on 1,066 test inputs including the displayed collision pairs and extreme states agreed exactly (1,048 distinct masks). Since the scalar H is a function of ordinary or converse-merged tournament class, either richer output language also separates all size-eight states at depth two. The minimum depth for those richer observers has not been determined here.

## 3. Standalone exact JavaScript replay

```js

function chartH(n){
 const id=Array.from({length:n},()=>Array(n).fill(-1)),pairs=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){id[i][j]=id[j][i]=pairs.length;pairs.push([i,j]);}
 const m=pairs.length,N=2**m,A=new Int32Array(N),scale=2**(n-1);let words=0;
 function dfs(last,left,used,rev){
  if(!left){words++;let q=used,fac=scale/2**pop(used);for(;;){A[q]+=pop(q&rev)%2?-fac:fac;if(!q)break;q=(q-1)&used;}return;}
  for(let v=0;v<n;v++)if(left>>v&1&&v!==last-1){let b=last<0?0:id[last][v]===-1?0:1<<id[last][v];dfs(v,left^(1<<v),used|b,rev|(v<last?b:0));}
 }
 function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
 dfs(-1,(1<<n)-1,0,0);
 for(let len=1;len<N;len*=2)for(let s=0;s<N;s+=2*len)for(let i=0;i<len;i++){let a=A[s+i],b=A[s+i+len];A[s+i]=a+b;A[s+i+len]=a-b;}
 let min=999999,max=0,sum=0,count=0;for(let i=0;i<N;i++){if(A[i]%scale)throw Error("nonintegral");A[i]/=scale;min=Math.min(min,A[i]);max=Math.max(max,A[i]);sum+=A[i];if(A[i]===1)count++;}
 if(min!==1||count!==1||A[0]!==1)throw Error("minimum");
 return {A,m,N,pairs,words,min,max,sum};
}
function check(n){
 const {A,m,N,pairs,words,min,max,sum}=chartH(n),table=new Int32Array(2*N),hashes=new Uint32Array(2*N),mask=2*N-1;
 const init=new Set(A),coll=[],two=[],count1eq=0;let comparisons=0,distinct1=0,distinct2=0;
 for(let x=0;x<N;x++){
  let h=Math.imul(2166136261^A[x],16777619);for(let j=0;j<m;j++)h=Math.imul(h^A[x^(1<<j)],16777619);h>>>=0;
  let z=h&mask,had1=false,had2=false;
  while(table[z]){
   if(hashes[z]===h){let y=table[z]-1;if(A[x]===A[y]){
    let eq=true;for(let j=0;j<m;j++)if(A[x^(1<<j)]!==A[y^(1<<j)]){eq=false;break;}
    if(eq){had1=true;comparisons++;let same=true;outer:for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){let d=(1<<i)^(1<<j);if(A[x^d]!==A[y^d]){same=false;break outer;}}if(same){had2=true;if(two.length<20)two.push([y,x,A[x]]);}if(coll.length<20)coll.push([y,x,A[x],same]);}
   }}
   z=(z+1)&mask;
  }
  table[z]=x+1;hashes[z]=h;if(!had1)distinct1++;if(!had2)distinct2++;
 }
 return {n,m,N,words,min,max,sum,init:init.size,distinct1,distinct2,comparisons,coll,two,pairs};
}

for(let n=4;n<=8;n++)console.log(check(n));
```

## 4. Scope and archive lenses

- [March S277 original factorization and projected NFA](https://github.com/eliottcassidy2000/math/commit/333954ed0522730a2735dbbdc5d80407e1fd3ba5) addresses projected class adjacency, not a common marked word. The present construction sums only paths compatible with one actual marked source mask.
- [Hamilton-spine fibers and recursive registers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hamilton-spine-tiling-fibers-and-recursive-state.md) and [golden sliding memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tiling-slides-golden-memory-square-sum-graceful-registers.md) distinguish state reconstruction from a Markov quotient. Our ordered Walsh mask preserves all physical tile names.
- The [reachable Collatz-language quotient](https://github.com/eliottcassidy2000/each-problem/commit/4caded8d94a43de99519c872f93819d3d132889a) merges states with identical future language, while here the radius-two quotient is already discrete in a finite case. The two mechanisms share the exact language test, not a common arithmetic model.
- Next: order nine has 2^28 strict masks, so storing every mask and signature is the bottleneck; test a memory-bounded prefix-hash sort or prove a structural separation theorem. Depth two remains unproved at arbitrary n. No conclusion on ordinary Collatz, Gilbreath, or general tournament Hamilton spectra follows.
