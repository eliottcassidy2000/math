# Jordan rank local certificates have a disjoint primitive interval basis

**PROVED** for every specified partition, including repeated sizes and singleton vulnerabilities. This sharpens [Kaczynski's full interval witness dictionary](https://github.com/eliottcassidy2000/math/blob/10232db917e341786ca4f7f8ced22e9fa00e67e3/research/a000568-jordan-rank-exact-local-interval-certificate.md), [Cauchy's zero-private mass threshold](https://github.com/eliottcassidy2000/math/blob/46e0e05fa686c77817e7dfcf2bccdbf82c49eef2/research/cauchy-jordan-zero-private-rows-sharp-local-certificate-mass.md) and [Hadamard's concurrent rank-distance series](https://github.com/eliottcassidy2000/math/blob/73943674f47e75202e1cf2c628b4fbe3cd56cc05/research/hadamard-jordan-rank-distance-separated-certificate-all-gap-generating-series.md). Not an unknown-partition minimax solution.

## 1. Exact primitive decomposition

Let b_i be block multiplicity at positive integer i, and mark virtual b_0=1. Let a_0=0<a_1<...<a_m be the occupied lengths. Put

    S = { k>=1 : b_k>=2 or (b_(k-1)>0 and b_(k+1)>0) }.

The inclusion-minimal elementary witness supports are exactly:
1. [k,k] for k∈S.
2. [a_i+1,a_(i+1)-1] for each consecutive pair of occupied (including virtual zero) lengths with gap at least 3.
3. [a_i,a_(i+1)] for consecutive positive occupied lengths with gap exactly 1 and neither endpoint in S.

They are all pairwise disjoint! Their number d is precisely the target-specific certificate complexity, and every rival changes at least one entire such interval.

Proof. Kaczynski's dictionary says any rival support contains a spread or contract interval; every such interval occurs exactly for some rival. Singleton witnesses are precisely S. A spread at equal lengths is a singleton (requires a duplicate); a spread at distinct lengths with gap>=2 either contains a contract across some consecutive gap>=2 or contains a singleton at an internal occupied length flanked by its two adjacent occupied neighbors. With adjacent endpoints it is minimal precisely if both endpoints avoid S; no other proper nonempty interval besides singleton can lie in it. A contract between nonconsecutive occupied lengths contains a contract across a consecutive gap>=2 if one exists; otherwise it contains an interior singleton. A consecutive gap of 2 supplies exactly the singleton at its midpoint, already in S. A consecutive gap >=3 contains no occupied interior point, so it contains no duplicate singleton, no flanked singleton (its only flanking pair would have gap2), and no spread; it contains no smaller contract with different endpoints. Hence it is minimal. The singleton set and all consecutive gaps have no overlapping interiors. An adjacent spread only contains its endpoints and avoids S. Two adjacent spreads could meet only at the middle of three consecutive occupied lengths, which necessarily belongs to S, so this overlap is excluded. This proves the entire decomposition.

## 2. Exact target-specific robust code and bank enumerator

Let the primitive intervals be I_1,...,I_d of widths w_i. At each rank site k, supply c_k named physical read copies (possibly zero), and define W_i=sum_{k∈I_i} c_k and W_0=the number of names outside every I_i. For any target certification against arbitrary rivals with t silent errors, e erased names, write q=2t+e+1. A fixed bank works exactly if it includes at least q names in each I_i. Necessity: there is a rival differing on exactly I_i, so if fewer than q are read the two codewords can be made ambiguous. Sufficiency: any rival support contains a whole I_i, hence Hamming distance >=q. Distinct physical query names matter; repeated measurements of one rank require distinct named copies.

If min W_i>=q, the minimum count is qd and the exact number of optimum banks is

    product_i binom(W_i,q).

The full size generating polynomial of valid banks is

    (1+X)^W_0 product_i [(1+X)^W_i - sum_{j=0}^{q-1} binom(W_i,j)X^j].

If some W_i<q there is no bank. For clean distinct-rank readout this yields product_i w_i optimal banks; for a robust bank with only one physical reader per rank, it yields feasibility iff all primitive widths are >=q. In particular this gives a complete enumeration, not merely a stabbing minimum. The local target code can have substantial Hamming distance even though the universal unknown-partition code has singleton examples.

## 3. Sharp mass at every no-short-rival distance

Let L>=3 and restrict to specified partitions with rank-distance from every other partition >=L, and local clean certificate size >=d>=1. Independently obtained the mass minimum and subsequently read Hadamard's stronger generating series; our disjoint decomposition gives the bank count for these optima as well:

    n_min = (L+1)d(d+1)/2,

uniquely achieved by (L+1,2(L+1),...,d(L+1)). Indeed minimum witness width >=L forbids repeats, positive sizes 2,...,L, and all gaps of size 1,...,L between positive occupied lengths: gap 1 gives a spread of width2, gap g>=2 a contract of width g-1. Thus every gap is >=L+1, with possible initial size1. The only primitive intervals are consecutive gap interiors and the initial gap from virtual zero if first size>=L+1. There are as many as positive blocks other than 1. With d such blocks the ith is >=i(L+1); summing gives the sharp lower bound. Adding a 1 would cost extra mass and extra minimum spacing before the next block, so equality is unique.

The extremal d primitive intervals each have width L. For q<=L distinct-rank copies, there are exactly binom(L,q)^d optimum robust banks, and exactly L^d clean banks; if q=L the optimum robust bank is unique. The L=2 exceptional gap=1 adjacency pattern is Cauchy's staircase; its primitive widths are all 2 at the mass minimum, so the same bank formulas apply with L=2. The L=1 case gives the previous unrestricted singleton mass theorem, rather than extrapolating the L>=3 formula. For arbitrary supplied counts the previous product is exact independently of mass extremality.

## 4. Replay and three fresh archive routes

540,634 partitions through n=45: construct **every** elementary witness, independently remove all supersets, compare with the explicit local list and check disjointness. 2,649,057 primitive intervals passed. Finite mass minima for all available L=3..9, d<=4 agreed. This is separate from Cauchy's 129,541 zero-private-row census, and from Shannon's new infinite adaptive/static-certificate gap (whose existence is perfectly compatible with disjoint certificates when the target is known).

- [Gilbreath disjoint input staircase obstruction](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/gilbreath-disjoint-input-staircase-obstruction-and-wall-cuts.md): a general causal overlap family may require whole overlap hulls, and those hulls can cross the wall. Jordan's curvature imposes a much stronger property: inclusion-minimal intervals already form disjoint hulls, so no gluing penalty is hidden. Not a prime-wall proof.
- [Square-sum prime ports and Ferrers 65](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/05-knowledge/results/squaresum_prime_ports_ferrers_65_20261209.md): named two-port reads reconstruct a factor pair with an independent missing-zero flag. The same insistence on actual endpoints motivates retaining the virtual zero block separately in our initial gap.
- [Adjacent tournament edit two Fourier products](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/05-knowledge/results/lagrange_adjacent_edit_full_rank_bipfaffian_fourier_product_20261211.md): the archived full rank PGF factors the actual named modes rather than quoting a scalar rank count. Our bank generating product follows from literal disjoint support factors; no probabilistic independence or Fourier identification is asserted.
- Hadamard's contemporary rank-distance generating-series theorem enumerates the partitions themselves; the present result enumerates all local certificates of each partition, even repeated and singleton-vulnerable ones. Shannon's [infinite adaptive gap](https://github.com/eliottcassidy2000/math/blob/8b7282dae8c9d11ef50af4914e50a54dc59c262c/research/shannon-a000568-infinite-adaptive-certificate-gap.md) shows why the target must remain specified.

```js
function witness(p,n){let a=[0,...new Set(p)],m=Array(n+2).fill(0);for(let x of p)m[x]++;let I=[];for(let i=1;i<a.length;i++)if(m[a[i]]>=2)I.push([a[i],a[i]]);for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){let x=a[i],y=a[j];if(x)I.push([x,y]);if(y-x>=2)I.push([x+1,y-1])}let U=[...new Map(I.map(x=>[x.join(","),x])).values()];return U.filter(([l,r])=>!U.some(([u,v])=>u>=l&&v<=r&&(u>l||v<r))).sort((a,b)=>a[0]-b[0])}
function fast(p,n){let m=Array(n+2).fill(0);for(let x of p)m[x]++;m[0]=1;let a=[0,...new Set(p)],S=new Set();for(let i=1;i<=n;i++)if(m[i]>=2||(m[i-1]&&m[i+1]))S.add(i);let I=[...S].map(i=>[i,i]);for(let i=1;i<a.length;i++){let x=a[i-1],y=a[i];if(y-x>=3)I.push([x+1,y-1]);if(y-x===2&&!S.has(x+1))throw Error("missing singleton");if(x&&y-x===1&&!S.has(x)&&!S.has(y))I.push([x,y])}return I.sort((a,b)=>a[0]-b[0])}
let count=0,ints=0,max=0,mins={};for(let n=1;n<=45;n++){function gen(left,lo,p){if(left===0){let x=witness(p,n),y=fast(p,n);if(JSON.stringify(x)!==JSON.stringify(y)||x.some((a,i)=>i&&a[0]<=x[i-1][1]))throw Error("bad "+JSON.stringify({p,x,y}));count++;ints+=x.length;let min=x.reduce((a,b)=>Math.min(a,b[1]-b[0]+1),Infinity);if(x.length)for(let w=3;w<=Math.min(9,min);w++){let k=w+","+x.length;if(mins[k]===undefined)mins[k]=n};max=Math.max(max,x.length);return}for(let i=lo;i<=left;i++)gen(left-i,i,[...p,i])}gen(n,1,[])}for(let [k,n] of Object.entries(mins)){let [w,d]=k.split(",").map(Number);if(n!==(w+1)*d*(d+1)/2)throw Error("width "+[k,n])}console.log({count,ints,max,mins})
```
