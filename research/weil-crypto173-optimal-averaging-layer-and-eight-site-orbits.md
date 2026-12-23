# Equality geometry of optimal finite averaging: eight-site 5+3 orbit split

2026-12-23 · cyclic session 54/223 · 000173.
[Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000173-frege-depth-hierarchy/README.md) read in full. We isolate only the mathematical theme of matching chains by considering real averaging projections and their equality geometry. No secret-sharing design, masking, Frege or arithmetic hierarchy theorem is analyzed or claimed.

Consider n=b^k named vertices, b≥2 an integer. An operation chooses b distinct vertices and replaces their scalars by their common arithmetic mean, leaving all other values unchanged. Require the final linear map to be J/n on all inputs. The optimal number nk/b of operations is classical for pairwise gossip and fixed clique extensions; see [Finite-time Convergent Gossiping](https://arxiv.org/abs/1206.0992) and [Clique Gossiping](https://arxiv.org/abs/1706.02540). We examine its equality structure and exact small named/orbit counts, not claim priority for the optimum itself.

## Exact equality classification up to commuting disjoint operations

Track each current row of the linear map as a probability vector over n original coordinates. Initially all rows are point masses, and finally each is uniform. Let H be ordinary Shannon entropy in natural logs. An average on b sites can increase their total entropy by at most b log b because for probability distributions p_i,
H((Σp_i)/b)≤log b+Σ H(p_i)/b.
Equality holds iff the b supports are pairwise disjoint (the mixture label is determined by sampled coordinate). This follows directly from the entropy chain rule with uniform mixture label. Total entropy must increase by n log n, hence at least nk/b operations. Coordinatewise averaging on the b-ary k-cube attains it.

At exact optimum every operation has disjoint incoming supports. Further, every current row must have uniform weights on its support: any two unequal positive coefficients of a site's row survive in its own later rows with identical scalar discounts, because future averaging supports are disjoint. The two unequal coefficients would persist to the final uniform row, contradiction. At each operation uniform output therefore forces equal cardinalities of its b incoming supports (all weights after mixing are 1/(b*size_i)). By induction each site has level j with support size b^j; each operation is at a single level j−1 and increases all b sites to j. Each site participates in exactly k operations.

Operations of different levels that are inverted chronologically cannot share a site; disjoint operations commute. Sort by level by adjacent swaps, preserving the actual result. Each level then consists of a partition of all named vertices into b-element sets, and the incoming supports of the b rows in any set are pairwise disjoint. Conversely any sequence of k such partitions automatically has uniform full support at level k and is optimal. There is a bijection between these ordered partition sequences and optimum schedules modulo commuting disjoint operations: each schedule's level assignment is uniquely determined by counts of previous updates at its sites, while within a level all its operations commute. This is a stronger equality statement than a single hypercube construction. In particular optimal schedules need not have a global partition of the ORIGINAL coordinate support into equal disjoint blocks at intermediate levels.

If b is prime, finite exact averaging also forces n to be a power of b (all coefficients lie in Z[1/b], so final 1/n must), whereas for a composite b we make only the n=b^k statement.

## Two layers, n=b²: exact counts

First partition into b groups of size b: n!/((b!)^b b!) possibilities. Each second group must be a transversal of the first partition and all second groups partition the sites. Number of such unordered collections is (b!)^(b−1) (fix a reference first group to name the second groups). Thus the count modulo disjoint commuting is n!/(b!)². Every second operation depends on every first operation through a shared site. Thus all first operations precede all second ones chronologically; multiplying by (b!)² gives exactly n! ordered optimum schedules at n=b².

## Three binary layers, n=8: exact geometric split

Fix the first matching M1=01,23,45,67. Second matching M2 must join vertices from distinct first pairs. Contract each first pair to a vertex with two half-edges. The second matching becomes a loopless 2-regular multigraph on four names. There are two possibilities:
- two double edges: three ways to pair the four names, two bijections in each double pair. 12 possible M2. The second supports are two complementary size4 sets, repeated on four sites each; M3 any bijection between shores, 4!=24. Total 288 second/third sequences.
- one simple four-cycle: three undirected 4-cycles, each vertex has two assignments of its two half-edges. 48 possible M2. Four different second supports each repeated twice; opposite edges' supports are complementary and must be matched by M3. Independent bijections, 2!²=4 choices. Total192 sequences.

Thus for fixed M1 exactly480 layer sequences, versus total 105 first matchings, giving 50,400 named optimum schedules modulo commuting. The split is genuine: the four-cycle case has no common intermediate partition of original supports, even though the averaging map is the same.

Full relabeling preserving round names: for fixed first matching take its stabilizer S2 wr S4 (order384). Exact enumeration gives the following eight orbits of M2/M3, with representatives written as edge words and orbit sizes under the first-matching stabilizer:
02-13-46-57/04-15-26-37 | 48 | Aut 8
02-13-46-57/04-15-27-36 | 48 | Aut 8
02-13-46-57/04-16-25-37 | 48 | Aut 8
02-13-46-57/04-16-27-35 | 96 | Aut 4
02-13-46-57/04-17-26-35 | 48 | Aut 8
02-14-36-57/05-13-27-46 | 48 | Aut 8
02-14-36-57/05-16-27-34 | 96 | Aut 4
02-14-36-57/07-16-25-34 | 48 | Aut 8

Five classes fall in the double-edge geometry, three in the four-cycle geometry. Thus eight unlabeled optimal chains split 5+3 under a literal quotient distinction, not an asserted identity to tournament metagraph counts.

### Count chronological schedules as well

For each 3-round sequence form the event poset: at each site impose predecessor order among its three incident events, with all consequences by transitivity. Every optimum chronology in that class is exactly a linear extension. Fix M1, sum the extension counts over the480 choices by exact subset DP. The histogram:
double 51200 extensions: 96 layer sequences
double 49920 extensions: 192 layer sequences
cycle 49920 extensions: 192 layer sequences
Total with M1 fixed 24,084,480 chronologies; multiplying by105 gives 2,528,870,400 named chronological optimal schedules. Counting commuting classes and counting physical time orders are genuinely different even though both are optimal.

## Independent replay

Enumerate all 105 perfect matchings of eight sites. For fixed first matching, apply all possible M2, rejecting any pair with overlapping source support, then all 105 possible M3; direct bitset unions verify exactly 480 full-support sequences. Relabel using all384 stabilizer permutations and deduplicate (eight classes). For each sequence, order its twelve events by round and create for each event predecessor bitmask from each site's last event. DP on the 4096 subsets adds event i iff all predecessor bits already included; full mask count gives the extension count above. Reproducible recursion:
```js
function match(a){
  if(!a.length)return [[]];
  const out=[];
  for(let i=1;i<a.length;i++)for(const m of match(a.slice(1,i).concat(a.slice(i+1))))
    out.push([[a[0],a[i]],...m]);
  return out;
}
const ms=match([0,1,2,3,4,5,6,7]),first=ms[0];
function apply(v,mm){
  const w=v.slice();
  for(const [i,j] of mm){if(v[i]&v[j])return null;w[i]=w[j]=v[i]|v[j]}
  return w;
}
function extensions(E){
  const last=Array(8).fill(-1);
  const pre=E.map((e,i)=>{
    let m=0;for(const x of e){if(last[x]>=0)m|=1<<last[x];last[x]=i}return m
  });
  const dp=new Float64Array(1<<E.length);dp[0]=1;
  for(let m=0;m<dp.length;m++)if(dp[m])
    for(let i=0;i<E.length;i++)if(!(m>>i&1)&&(m&pre[i])===pre[i])dp[m|1<<i]+=dp[m];
  return dp[dp.length-1];
}
const v=apply(Array.from({length:8},(_,i)=>1<<i),first);
let count=0,chron=0;
for(const M of ms){const w=apply(v,M);if(!w)continue;
  for(const N of ms){const z=apply(w,N);if(z&&z.every(x=>x===255)){
    count++;chron+=extensions([...first,...M,...N]);
  }}
}
console.log(count*105,chron*105);
```

## Historical bridges

- [Catalan common marked strand compression](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-common-loss-full-marked-strand-column-compression.md): equal marked columns can be merged while keeping feasibility, but erasing names loses the certificate. Here disjoint averaging support is the exact entropy equality invariant; equal total mass alone is insufficient.
- [Cyclic seam norm and averaging denominator](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-seam-clock-norm-and-averaging-denominator.md): denominators obstruct equivariant splitting. Prime fan-in likewise imposes an exact p-power integrality obstruction, while the support-disjoint equality structure is an additional property.
- [Cubic pinch ribbon matching Gram](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-pinch-ribbon-matching-gram-holonomy-and-girth.md): four-cycles change legal matching joins. Here contracting the first pairs gives exactly two coupled alternatives, with the C4 case carrying three colored matching orbit types.
- [Peer binary rainbow basis partition classification](https://github.com/eliottcassidy2000/math/commit/b752b49bd417b8f3f27a61b629e7d2d33e1a2c): exact flag structure emerges from transversal independence; our two-layer partition has literal transversal complements but the third layer already admits a coupled C4. This is a different equality grammar.

Open: exact number and orbit classification at n=b³ for b>2 and n=16,k=4, and characterization of relabeling-fixed optimal schedules. Pure stochastic projection geometry; no proof-depth hierarchy claim.
