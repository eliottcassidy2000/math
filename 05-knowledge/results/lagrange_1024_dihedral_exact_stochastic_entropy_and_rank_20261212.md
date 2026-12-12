# Exact dihedral gluing costs 0.24 bits, and the same cost can recover 96 more dimensions

2026-12-12. Use the original two 1,000-state actions in [Riemann's exact deterministic defect calculation](riemann_1024_dihedral_defect_exact_rotation_reflection_tradeoff_20261212.md): the reflection acts on nonregular pentagon tournaments by relabeling plus converse, and on ordered edge triples by ordinary relabeling. We do not change either action. A deterministic isomorphism is impossible, but an exactly equivariant doubly stochastic map exists. Its minimum average row entropy is **0.24 bits**, and its minimum number of nonzero entries is **1,240**. At that entropy minimum, its available real ranks are **880,884,…,976**; 976 is also the maximum rank of *any* equivariant linear map between the two spaces.

## Twelve hundred and forty channels, and why the 240 bits cannot be avoided

For equal-sized finite D5-sets X,Y an equivariant transport is a nonnegative matrix K with row and column sums one and K(gx,gy)=K(x,y). Take X uniformly distributed. The average row Shannon entropy H(Y|X) is measured in bits.

Both actions have rotation free. X has 56 five-point self-reflecting orbits and 72 free ten-point orbits; Y has 8 self-reflecting orbits and 96 free orbits. A self-reflecting source row is fixed by some reflection. On target free orbits that reflection has no fixed point and pairs all states, so equivariance forces equal weights within each pair. If the row sends mass p into target free orbits, its entropy is at least p, by conditioning on that part and its complement. Summing over the 280 self-reflecting source rows, at least 280−40=240 units of mass must go to free target orbits, because self-reflecting target columns have total capacity 40. Thus H(Y|X)≥240/1000. The same lower bound holds for H(X|Y) by uniform marginals. Also at least 240 source rows have positive mass in the target free part; each has at least two entries. Thus K has at least 1,000+240 nonzero entries.

Match the eight common self-reflecting orbits and the 72 common free orbits bijectively. For each remaining target free orbit, take two source five-point orbits. Each source state now distributes uniformly on a two-point fiber in that free orbit. Choose the fibers in each source orbit as a full equivariant partition of the free orbit into five pairs. Every target state receives one half from each source orbit. This has 760 deterministic rows, 240 rows with one fair bit, and exactly 1,240 entries. The extra 240 is a stochastic cost in a different unit, not a proof of Riemann's generator defect count (which also equals 240 under exact rotation).

Equality forces exactly this orbit organization up to equivariant identifications. Indeed the per-row bound is sharp only at p=0 with a deterministic row, or p=1 with a uniform pair on a single reflection orbit; mixing the two kinds of targets introduces a positive binary entropy. Free source rows must be deterministic at equality. Such a free orbit cannot map deterministically to a self-reflecting orbit because that map would give load two on its columns. This fixes the common matches and leaves exactly two source five-point orbits per unused target free orbit.

## The point of the extra perspective: same entropy, more rank

Identify a target free orbit with D5 under left multiplication. One five-point source orbit gives the five row supports of a *matching* on the ten target points: the translated pairs of a single right reflection subgroup. There are five possible matchings, according to the reflection axis. In one two-to-one block compare the two chosen axes:

- Equal axes give the same five unordered pairs twice, so the ten rows have rank 5.
- Distinct axes give a union of two matchings that is one alternating C10: the product of the two reflections is a nontrivial rotation and visits all five phases. The rows are weighted unsigned edge–vertex incidences of that cycle, so their kernel is the one alternating sign vector and their rank is 9.

For each of the 24 exceptional blocks choose either relation independently. With k distinct-axis blocks the total real rank is 760+5(24−k)+9k=880+4k. For any equivariant linear map, the orbit-constant subspace of the source has dimension 128 and must map into the corresponding dimension 104 space at the target. This forces a kernel of dimension at least 24 even without positivity, proving that 976 is optimal.

The exact integral comparison is just as transparent. Multiply K by 2. The 760 matched states give Smith factors 2. A repeated matching gives five unit factors and five zeros; an alternating C10 gives nine unit factors and one zero (a spanning path incidence minor is unimodular). Thus the integral profile among entropy-optimal transports is
`1^(120+4k), 2^760, 0^(120−4k)`.
The entropy test does not see the difference between two redundant readings and two complementary readings.

For an odd composite polygon size m the same local argument replaces rank 9 by 2m−gcd(m,a−b), with the coincident-axis convention gcd(m,0)=m, because two reflection matchings have gcd(m,a−b) cycle components. This is a finite axis-gluing statement, not a substitute for compatibility across Darby wing overlaps in [Erdős #592](https://www.erdosproblems.com/592).

## Local replay

```js
for(const m of [5,9,11,15]){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(let b=0;b<m;b++){
  const M=Array.from({length:2*m},()=>[]);
  for(const a of [0,b])for(let i=0;i<m;i++){
   const j=m+(a-i+m)%m;M[i].push(j);M[j].push(i);
  }
  const S=new Set;let comps=0;
  for(let i=0;i<2*m;i++)if(!S.has(i)){
   comps++;const q=[i];S.add(i);
   for(let j=0;j<q.length;j++)for(const y of M[q[j]])if(!S.has(y)){S.add(y);q.push(y)}
  }
  if(comps!==gcd(m,b))throw Error([m,b,comps]);
 }
}
```
