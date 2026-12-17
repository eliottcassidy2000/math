# Sharp fourth, fifth, and sixth Gilbreath parity-band increments

The [sharp third-exception increment](https://github.com/eliottcassidy2000/math/blob/d3d6a3c5274c670c9746b910b843439b3b355331/research/gilbreath-final-band-third-outlier-sharp-increment.md) is 3P/8 at width P. Independently, [our third-exception note](https://github.com/eliottcassidy2000/math/blob/723fc680e0da5e7af26f689a60bc3d76397dfe40/research/hardy-gilbreath-sharp-third-outlier-gain.md) used slicing by unmentioned bits. The same slice reduction yields the following exact **synthetic** ceilings for D_(k−1)−D_k (minimum raw flips gained by allowing exception k):

| k | Width condition | Sharp ceiling | At P=1024 |
|---:|---:|---:|---:|
|4|P≥16|3P/8|384|
|5|P≥32|5P/16|320|
|6|P≥64|5P/16|320|

They are attained by parity of k distinct address bits. The fifth and sixth ceilings use a finite, width-independent exhaustive calculation on at most six bits, not a search over the full 1,024-lane band. These do not predict how many flips a given true-prime endpoint saves.

## Reduce arbitrary tapes to two tiny targets

Write V_k for the family of XORs of at most k Boolean address monomials and use Hamming distance with address zero omitted, as in the [upper-band witness chart](https://github.com/eliottcassidy2000/math/blob/f785a8d5ef430d83f49503f63434e79bb3447929/research/gilbreath-upper-half-edit-witness-two-exceptions.md). The largest possible increment is max_(f∈V_k) dist(f,V_(k−1)): the triangle inequality with a nearest k-term target gives the upper bound and choosing that very target as input gives equality.

A target of fewer than k monomials has distance zero. If one of its terms involves at least two bits, deleting it costs at most P/4. Otherwise it is parity of k distinct bits or complementary parity of k−1 distinct bits. Both are determined by very few variables, so it remains to compute their exact distance.

More generally let f depend on r named bits. Write d for its distance to V_j on the **full** r-bit cube, and let ε be one iff some optimal r-bit approximant disagrees at the all-zero address. Its exact distance on the larger cube with address zero omitted is
```
(P/2^r) d − ε.
```
Indeed, restrict a candidate to each assignment of the irrelevant variables. A restriction is still an at-most-j-term polynomial. In the unique slice missing its origin, its optimum is d−ε: a drop of one needs a full-slice minimizer disagreeing at zero. The other slices each cost at least d. Conversely take an r-bit minimizer independent of the irrelevant variables, choosing one disagreeing at zero when possible. This attains the bound. In particular, mixed terms involving irrelevant bits cannot improve the approximation.

For k=4,5,6 respectively the pairs (d,ε) for k-bit parity are (6,0), (10,0), (20,0); for complementary (k−1)-bit parity they are (2,1), (4,1), (8,1). The exact replay below exhausts all monomial subsets of size at most k−1 on the small cubes. The complementary cases therefore cost P/4−1, and deletion of a degree-two term costs at most P/4. The pure parity case is strictly larger in each row, proving both sharpness and that every extremal exact k-term target in these cases must be parity of k named singleton bits.

For the fourth increment there is also a short direct check: on four bits the signed parity sum on every proper monomial support is zero and on the full support is +1. Three proper terms improve the baseline eight by two exactly when their three pairwise unions are full (the signed score is −6+4). A full-set term cannot improve that score. A triple containing the constant cannot realize the improvement, so the six-error optimum never disagrees at zero.

## Reproducible finite certification

The 64 addresses fit in two 32-bit words. Every subset is visited once by its increasing monomial labels.

```js

function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
function local(r,k,comp){
 const N=1<<r,A=new Int32Array(N),B=A.slice(),best=[Infinity,false],hist=[];
 let T=0,U=0;
 for(let i=0;i<N;i++){
  if((pop(i)&1)^comp){if(i<32)T|=1<<i;else U|=1<<(i-32)}
  for(let a=0;a<N;a++)if((i&a)===a){if(i<32)A[a]|=1<<i;else B[a]|=1<<(i-32)}
 }
 let ct=0;
 function go(start,L,R,j){
  const x=L^T,d=pop(x)+pop(R^U);ct++;
  if(d<best[0]){best[0]=d;best[1]=false}
  if(d===best[0]&&(x&1))best[1]=true;
  if(j<k)for(let a=start;a<N;a++)go(a+1,L^A[a],R^B[a],j+1);
 }
 go(0,0,0,0);return {best,ct};
}
const table=[4,5,6].map(k=>[k,local(k,k-1,0),local(k-1,k-1,1)]);

if(JSON.stringify(table.map(([k,a,b])=>[k,a.best,b.best]))!==
 '[[4,[6,false],[2,true]],[5,[10,false],[4,true]],[6,[20,false],[8,true]]]')throw Error('local rows');
console.log(table);
```

The endpoint-specific values, including the independently reproduced 407 with nine triples at 993,913, are documented in [the parallel prime replay](https://github.com/eliottcassidy2000/math/blob/1ade539706ba453b4693e45bbff2907bf9f97f80/research/heraclitus-gilbreath-three-exceptions-can-abandon-optimal-pair.md). The synthetic ceilings here are a separate object, not a prime-run estimate.
