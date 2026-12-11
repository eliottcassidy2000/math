# Eight-wire butterfly: exactly two mixture directions survive four endpoint moments

**Finite exact, over every coefficient ring.** In the marked three-layer butterfly there are 4,096 distinct switch words. All endpoint entry moments of order at most four have an integer kernel of rank two, with disjoint 1,024-word supports. Neither hidden direction is torsion: every nonzero Smith factor is 1. Order five recovers the entire law.

This answers the linear-span question left open by the token-cover certificate in the [endpoint-switch note](cauchy_one_endpoint_quadratic_switch_paths_pollock_separator_20261211.md). A report order here counts individual permutation-matrix entries multiplied **before** taking the average. It is not polynomial degree in the original factor variables, the number of noisy reports, or an elementary symmetric read of unmarked row sums.

## 1. Four-entry fibers and the two explicit trades

Number addresses 0,…,7 and use stages k=0,1,2, processing the four switches i↔i xor 2^k by increasing i with bit k zero. The 12-bit word w stores the first switch in the least significant bit. Each route is uniquely determined by its two endpoints, hence every switch word gives a different marked endpoint permutation. Write

    M(w) = floor(w/16) mod 16
    χ(w) = (−1)^popcount(w AND 4047)
    A = {1,7,8,14},   B = {2,4,11,13}.

The two coefficient vectors f_A(w)=1_(M(w)∈A)χ(w) and f_B(w)=1_(M(w)∈B)χ(w) form a basis for the kernel. Each gives a 512-point versus 512-point equal-weight probability trade. Every nonzero real trade invisible at order four has at least 512 positive and 512 negative atoms: a nonzero basis coefficient forces that many of each sign on its support, and the supports are disjoint.

To prove exactness, a product of four consistent entries specifies the input token at each of four distinct output positions. Its measurement row is the indicator of that partial matching's fiber. Repeated entries do not increase degree; inconsistent products are zero. Lower orders are sums of order-four indicators, extending the observed output set and summing over the additional labels. Thus the nonempty fibers in the replay suffice for every moment in scope.

## 2. Unit certificate, not a rank tolerance

There are 56,576 nonempty fibers when indexed by the four output positions. The union of their one-word fibers consists of 2,048 words, all those with M outside A∪B. Any kernel element vanishes there. After subtracting these forced-zero coordinates, the remaining fiber sizes are 0,2,4,8, with multiplicities 10,496; 26,624; 16,384; 3,072 respectively.

Join the two words in each remaining size-two fiber by an edge. The resulting graph has exactly two connected components of 1,024 words, one for A and one for B. The exact replay checks that χ changes sign on every such edge and its restricted sum on **every** fiber vanishes separately for A and B. Therefore each edge imposes f(v)=−f(u), propagation fixes a single free value per component, and the larger fibers impose no further constraints. The same argument is valid in characteristic two: the alternating condition then becomes equality, not a new loss.

For the Smith claim, retain 2,048 distinct singleton rows and the 2,046 size-two rows of two spanning trees, removing their forced-zero coordinates using the singleton rows. Delete one root column per component. Leaf elimination gives a square minor with determinant ±1 and order 4,094. Thus the measurement rank is 4,094 over any field, its affine dimension on probability vectors is 4,093, and all nonzero Smith factors are 1. At order five all 4,096 words have singleton fibers, by the replay. This closes the gap between a single-monomial certificate and the full linear span at order four: neither recovers every word in this case.

## 3. Relations and limits

- [Nemenyi's simplex report bound](nemenyi_tetrahedral_simplex_report_budget_griesmer_20261211.md) concerns distance of a physically separated code with faults. Here there are exactly two integral kernel directions even without faults. The difference between loss of injectivity and insufficient Hamming distance is essential.
- [Ramanujan's Catalan and staircase result](ramanujan_permutation_carry_catalan_rank_and_staircase_powers_20261211.md) uses permutation-symmetric reports on all gluings. Our observable retains the labeled output positions and is restricted to the noncommuting butterfly word family. Its kernel is two disjoint restricted Walsh signs, not a single unmarked permutation-parity vector.
- The current Moore fixed-cover work also tests whether a sparse signed kernel can survive incidence constraints. The quantitative conclusion here is an exact least support, not an inference about any near/far realization of the Moore graph.
- For Pollock, the next useful transfer is the *known-zero → pair constraints → signed components* proof pattern. Apply it only to an actual incidence matrix for the two exact escaped quotients, keeping the singleton and the integer center attached. This note supplies no such matrix for all centers and no new Pollock representations. Finite congruence survival and exact positive coverage stay distinct.

### Three fresh historical sources

- [March S72b Walsh energy versus β₁](https://github.com/eliottcassidy2000/math/commit/655eb710d8869e07aa8cb89aaf8c775b0ecc67c7): an energy summary need not separate states deterministically. Here exact sparse signed kernel vectors, not a power-spectrum estimate, settle separation.
- [July THM-1936 signed Rédei order-join factorization](https://github.com/eliottcassidy2000/math/commit/22a79703856534bcfb53dcce8e428142f75f0059): separate sign from product before taking a quotient. Here the sign is a restricted switch-word character and the operation is a marked matrix moment, not a Hamilton-path count.
- [November THM-5133 two-port kernel and signature](https://github.com/eliottcassidy2000/math/commit/bdb2f8edd8d7f82d42b9cefa2d0eed0e35b8c6b7): preserve the typed endpoints before contracting interior states. Here literal endpoint fibers are the matrix rows and the pair graph supplies a unit minor; no analytical determinant approximation is imported.

## 4. Tensor amplification to every larger butterfly

For h≥3, fix every switch in stages k≥3 to be off. The first three stages then act independently in B=2^(h−3) eight-wire blocks, distinguished by the high bits. On this subfamily place the signed tensor measure f_A^{⊗B}. Any endpoint-entry product specifying a cross-block match vanishes there. Every other product factors by block; if its total order is below 5B, at least one block receives at most four entries, and that factor has zero integral. The tensor trade therefore vanishes against every lower-order moment, while a product of order-five singleton indicators, one in each block, reads a nonzero coefficient at order 5B.

Thus on the full 2^h-wire butterfly, complete mixture recovery requires order at least **5·2^(h−3)**, not just half the number of wires. For h=4 this already rules out orders eight and nine. Each trade has 1024^B atoms with exactly half of either sign, and its positive and negative parts can be normalized to probability measures. This is a lower bound for the full chart, not an upper bound: the high-layer switches were fixed only for the obstruction.

Next: determine whether the exact two-component kernel structure has a clean generalization at four butterfly stages, where enumerating all 2³² configurations directly is infeasible. A useful route is to aggregate by middle-layer transfer before forming fibers, or to exhibit a larger signed trade by tensoring while retaining the output-coordinate marks.

## Integer replay

```js
function replay(){

const assert=(b,msg)=>{if(!b)throw Error(msg)};
const N=4096, n=8, parity=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const X=[];
for(let w=0;w<N;w++){
  let p=[0,1,2,3,4,5,6,7],bit=0;
  for(let d=0;d<3;d++)for(let i=0;i<n;i++)if(!(i>>d&1)){
    const j=i^(1<<d);
    if(w>>bit&1)[p[i],p[j]]=[p[j],p[i]];
    bit++;
  }
  X.push(p);
}
assert(new Set(X.map(p=>p.join())).size===N,"not faithful");
function fibers(k){
  const F=[];
  for(let M=0;M<256;M++){
    const I=[0,1,2,3,4,5,6,7].filter(i=>M>>i&1);
    if(I.length!==k)continue;
    const z=new Map();
    for(let w=0;w<N;w++){
      const key=I.reduce((s,i)=>8*s+X[w][i],0);
      if(!z.has(key))z.set(key,[]);
      z.get(key).push(w);
    }
    F.push(...z.values());
  }
  return F;
}
const F=fibers(4),zero=new Set(F.filter(f=>f.length===1).map(f=>f[0]));
const sets=[new Set([1,7,8,14]),new Set([2,4,11,13])];
const type=w=>sets.findIndex(A=>A.has(w>>4&15));
const chi=w=>parity(w&4047)?-1:1;
const G=Array.from({length:N},()=>[]);
const stats={}, counts=[[0,0],[0,0]];
assert(F.length===56576&&zero.size===2048,"frequency inventory");
for(let w=0;w<N;w++){
  const j=type(w);
  assert(zero.has(w)===(j<0),"bad support");
  if(j>=0)counts[j][chi(w)>0?0:1]++;
}
for(const f of F){
  const R=f.filter(w=>!zero.has(w));
  stats[R.length]=(stats[R.length]??0)+1;
  const t=[0,0];
  for(const w of R)t[type(w)]+=chi(w);
  assert(t[0]===0&&t[1]===0,"trade does not vanish");
  if(R.length===2){
    const [a,b]=R;G[a].push(b);G[b].push(a);
  }
}
let sizes=[],seen=new Set();
for(let w=0;w<N;w++)if(!zero.has(w)&&!seen.has(w)){
  let Q=[w];seen.add(w);
  for(let j=0;j<Q.length;j++)for(const v of G[Q[j]])if(!seen.has(v)){
    assert(type(v)===type(w),"wrong connected component");seen.add(v);Q.push(v);
  }
  sizes.push(Q.length);
}
assert(sizes.join()==="1024,1024","pair graph");
assert(counts.flat().every(x=>x===512),"trade sign counts");
const five=new Set(fibers(5).filter(f=>f.length===1).map(f=>f[0]));
assert(five.size===N,"five failed");
return {degree4Fibers:F.length,singletons:zero.size,remainingFiberSizes:stats,
        pairComponents:sizes,counts,degree5Singletons:five.size};

}
console.log(replay());
```
