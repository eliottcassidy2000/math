# The fourth-order blind spot of rooted triangle counts

[Euler's finite transfer](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) converts a forbidden-pair graph on physical reads into fixed-quota rebuild odds. In the [rooted-cut stability model](https://github.com/eliottcassidy2000/math/blob/0bc3407f8765c7d14a6cdf3210207a3df7c05ef6/research/gilbreath-selector-two-sided-nearly-regular-edit-stability.md), triangles locate a near-extreme cut. They do not determine exact rebuild odds. Here is an exact regular family that preserves **every named rooted compatibility triangle count** and still has a fourth-order split.

## Construction and enumeration

Start with two forbidden cliques A and B, each of size k. On each shore delete a matching of t edges, with 2t≤k. Add a cross perfect matching on the 2t active endpoints of each shore, keeping the two internal matchings fixed. View an internal deleted edge as a vertex and collapse each shore's deleted pairs. The resulting cross graph is a 2-regular bipartite multigraph on t+t pair vertices. Let b be the number of doubled edges (count each pair of parallel edges once), equivalently its number of 2-cycle components.

A set of omitted reads is allowed precisely when it is independent in the forbidden graph. The core independence polynomial is exactly

    I(z) = 1 + 2k z + k² z² + 2t(k−2) z³ + (t²−2t+b) z⁴.

- The forbidden graph remains (k−1)-regular, giving k² allowed pairs.
- An allowed triple has one intact deleted pair on one shore and a singleton on the other. The pair excludes its two cross neighbors, so there are 2t(k−2) triples. Each active vertex belongs to k−2 triples through its own deleted pair and t−1 triples as the singleton. Each inactive vertex belongs to t triples as a singleton. **These counts hold at each named vertex independently of b.** The compatibility degrees are likewise fixed, so the named open-wedge counts are fixed too.
- At most two vertices can be selected on either shore. An allowed four-set is a pair of deleted edges, one from each shore, that do not touch in the quotient. There are t² possible pairings and 2t−b distinct occupied cells. This recovers precisely the displayed coefficient.

For t≥2 the exact b-spectrum is {0,1,…,t−2,t}. After removing the b doubled components, the residual is a union of ordinary even cycles, so one leftover vertex per shore is impossible. Every other size is realized by one even cycle of the appropriate length, or by the empty graph. In particular for k=4,t=2, a cross 4-cycle in the quotient gives zero allowed four-sets; two doubled components give two. Degrees, named triangle and open-wedge counts, and the number of edited physical pairs are identical.

## Fixed-quota consequence

With N total reads and these 2k core reads, omit exactly r distinct physical reads uniformly. The exact pair-based rebuild probability is

    [z^r] (1+z)^(N−2k) I(z) / binom(N,r).

For two cross matchings with the same marked shores and b-values b1,b2, the **signed** difference in rebuild odds is therefore

    (b1−b2) binom(N−2k,r−4) / binom(N,r).

This identity needs no independence approximation. It is zero for fewer than four omissions. More generally the edit-count bound discards which core omission sizes can tell the graphs apart; here only exactly four omitted core reads matter. In the window k,r proportional to √N, the coefficient multiplying b1−b2 is asymptotic to (r/N)^4 exp(−2kr/N). This follows by first requiring four specific reads in the sample, then excluding the other 2k−4 via the hypergeometric product. Even the extreme b-gap O(k) is thus only O(N^(-3/2)) in rebuild probability. For two fixed panels with allowable triple counts but unknown paired incidence, this is the exact residual uncertainty in this family.

If the endpoint cross matching is uniformly random, the doubled-component count satisfies

    E[(b)_j] = (t)_j² 2^j / (2t)_(2j),

with falling factorials. Choose j ordered distinct pairs on A, their j distinct partner pairs on B, then either of two matchings on each pair. The limit is Poisson(1/2) by factorial moments; before any limit, E[b]=t/(2t−1) for t≥1 yields the exact mean rebuild probability. The two levels of pairing are related to the repository's [four-label matching switch](https://github.com/eliottcassidy2000/math/blob/94ee5038139d7ef5f7e565d4456ea24e0a4bc1fe/research/balanced_split_matching_integer_switch_inverse_sharp_all_orders.md), but the statistic here is different: it records collision of the two cross edges after contraction, not weighted transversal parity.

This is a statement about a *pair selector*. It neither asserts a realization of the two models by later prime tapes nor addresses longer suffix failures. A concrete larger-selector test is to compare the quotient multiplicity profile after fixing the same roots, rather than only comparing the degree or triangle ledgers.

## Exact check

```js

function audit(k,t){
 const n=2*k,deg=k-1,h=new Map();let cells=0;
 function run(p){
  let a=Array(n).fill(0);
  function join(i,j){a[i]|=1<<j;a[j]|=1<<i}
  for(let q of [0,k])for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)if(!(i<2*t&&i%2===0&&j===i+1))join(q+i,q+j);
  for(let i=0;i<p.length;i++)join(i,k+p[i]);
  let m=0;for(let i=0;i<2*t;i+=2)m+=+((p[i]>>1)===(p[i+1]>>1));
  const I=[0,0,0,0,0],T=Array(n).fill(0);
  function pop(v){let c=0;for(;v;v&=v-1)c++;return c}
  for(let v=0;v<n;v++)if(pop(a[v])!==deg)throw Error("degree");
  for(let S=0;S<(1<<n);S++){
    let ok=true;for(let v=0;v<n;v++)if((S>>v&1)&&(S&a[v])){ok=false;break}if(!ok)continue;
    const j=pop(S);if(j>4)throw Error("independent five");I[j]++;
    if(j===3)for(let v=0;v<n;v++)if(S>>v&1)T[v]++;
  }
  if(I.join()!==[1,n,k*k,2*t*(k-2),t*t-2*t+m].join())throw Error("polynomial");
  if(T.some((z,i)=>z!==((i%k<2*t)?k+t-3:t)))throw Error("root count");
  h.set(m,(h.get(m)??0)+1);cells++;
 }
 function dfs(p,N){if(p.length===2*t)return run(p);for(let j=0;j<2*t;j++)if(!(N>>j&1))dfs([...p,j],N|(1<<j))}
 dfs([],0);return {k,t,cells,hist:[...h].sort((x,y)=>x[0]-y[0])};
}
console.log(audit(4,2),audit(6,3));
// b-distributions: {0:16,2:8} and {0:384,1:288,3:48}.
```
