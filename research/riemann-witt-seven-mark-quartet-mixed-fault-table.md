# Seven-name signed quartet banks: exact distance budgets 3 through 10

For seven marked rational nodes at a fixed place, the minimum physical report counts are:
```
required distance D    3   4   5   6   7   8   9  10
minimum bank size     12  14  18  21  25  28  33  35
```
Distance D means 2t+e<D for t wrong and e erased symbols. The upper bounds are for the linear pair-weight code; the lower bounds are witnessed by local split trees over p≥7. In particular one wrong plus one erasure costs 14, and two wrong cost 18. Budgets D=1,2 are not addressed here.

The proof of D=3 is the [unique false eleven-read bank](https://github.com/eliottcassidy2000/math/blob/6892a7fb7f09657753316cc5fe7e6f8fa685e7c4/research/riemann-witt-seven-mark-one-lie-quartet-optimum.md). For D=4,5,6,7,8, use the isolated-pair lower bound ceil(21D/6). The fixed certificates below attain it. For D=9 one may omit no two quartets sharing a pair. Three distinct omitted four-subsets would then have pairwise intersections of size at most one, forcing their union to have size at least 12−3=9. Thus at most two can be omitted. Omitting 0123 and 0456 works: each isolated pair loses at most one report, and any non-single-pair difference has full weight at least 16 by [the full-code gap](https://github.com/eliottcassidy2000/math/blob/8d475de59912a31a575770dc92e8014a48b76499/research/heraclitus-signed-quartet-code-second-distance.md). The same gap verifies the D=8 bank: omit the seven complements of a Fano plane. Each pair loses precisely two reports from that omission, and non-single-pair differences lose at most seven. At D=10 any omission lowers the distance of a pair in the omitted quartet.

## Fano structure at the optimum for D=4

Equality of the pair bound at 14 reads forces a 2-(7,4,4) block design. Its complementary triples form a 2-(7,3,2) design. In particular, **every union of two disjoint labelled Fano planes**, read via their complementary quartets, has distance four. Enumerating the 30 labelled planes gives 120 disjoint pairs, and all 120 pass the rank certificate. This reports a verified sufficient family, not a classification of all 14-read optima.

## Standalone certificates

The rows of a quartet are differences of its pairing sums, with vertex 0 gauged away. Rank 14 over F₂ suffices for rank 14 over Q and recovery modulo the seven-dimensional vertex gauge. The first four banks below retain rank 14 after any D−1 deletions, checked in 364, 3,060, 20,349 and 177,100 cases respectively.
```js
const V=[0,1,2,3,4,5,6];
const sub=(a,k)=>k?a.flatMap((x,i)=>sub(a.slice(i+1),k-1).map(y=>[x,...y])):[[]];
const Q=sub(V,4).map(q=>q.join("")); const P=sub(V.slice(1),2);
function row(q){
 const [a,b,c,d]=[...q].map(Number);
 const v=(i,j)=>i===0?0:1<<P.findIndex(([x,y])=>x===i&&y===j);
 return [v(a,b)^v(c,d)^v(a,c)^v(b,d),v(a,b)^v(c,d)^v(a,d)^v(b,c)];
}
const data=[
 [4,"0123 0145 0246 0356 1256 1346 2345 0124 0136 0256 0345 1235 1456 2346".split(" ")],
 [5,"1256 0245 0256 0456 0125 0235 0356 0146 1234 0135 0145 0136 0234 2346 1345 1246 3456 1236".split(" ")],
 [6,"0125 0126 0134 0135 0146 0156 0234 0235 0236 0245 0346 0456 1234 1236 1245 1246 1345 1356 2356 2456 3456".split(" ")],
 [7,Q.filter(q=>!"0156 0136 0256 1246 2346 0235 0123 1345 3456 1245".split(" ").includes(q))]
];
for(const [D,B] of data){
 const E=B.map(row);
 for(const missing of sub(B.map((_,i)=>i),D-1)){
  const gone=new Set(missing), H=[];let rank=0;
  for(let i=0;i<B.length;i++)if(!gone.has(i))for(let x of E[i])while(x){
   const k=31-Math.clz32(x);
   if(H[k])x^=H[k];else{H[k]=x;rank++;break;}
  }
  if(rank!==14)throw Error([D,missing,rank]);
 }
}
```
Use the omitted set 0123 0145 0246 0356 1256 1346 2345 for D=8 (the complements of the first seven blocks' Fano triples in the D=4 construction). The table is a fixed local tree-readout result, not an arithmetic gluing theorem.
