# Unequal site levels can beat the equally spaced three-wheel ceiling

For three odd prime wheels p<q<r, allow any three integer site levels B, pairwise distinct modulo each wheel, and an adjustable slope A coprime to pqr and large enough for increasing sites. This extends the [exact equally spaced calculation](https://github.com/eliottcassidy2000/math/blob/2b8f50c977c5ed2b4df0113d39d9ebb1d74bdc2b/research/ramanujan-gilbreath-three-equispaced-levels-joint-wheel-exact-ceiling.md). At the wheels 3,5,7 the unrestricted sharp ceiling is **85**, one more than the best equally spaced levels.

## Exact two-parameter search

Put M=pqr and index the primes by j=0,1,2. Label the six CRT conflicts by the permutations of the three levels. A conflict is an index at which each level is blocked by one different prime; distinctness of the levels on each wheel makes the six classes distinct. In a shortest circular interval containing them, translate the first conflict to 0 and relabel levels so that this conflict is the identity assignment. Let e=(0,e1,e2) be the remaining even assignment positions, using assignment of level i−j to prime j for e_i, with indices modulo 3. Use assignment of level k+j to prime j for the odd positions o_k. Then
```
o_k ≡ e_(k−j)   (mod prime j),   k,j in {0,1,2}.
```
Thus two integers e1,e2 determine the odd positions by CRT, using their least nonnegative representatives. Conversely for any e with pairwise distinct residues at every wheel, these six classes arise from a choice of B: choose A≡1, take all omitted residues zero, and choose level b_l modulo prime j to be −e_(l+j). The two triplets each contain distinct entries, and no odd position can equal an even position because their permutations differ in at least one prime coordinate. A common choice of large positive A then makes all site choices increasing.

Minimize max(e1,e2,o_0,o_1,o_2) over e1,e2 of size at most the known equally spaced minimum span. This is exact: the translation and labeling are always available for an actual optimal arc, and every candidate in the minimization is attainable. If the minimum is L, the maximum allowed initial run is M−1−L, by translating the complementary maximal gap to the start. This takes O(L_AP²) trial pairs, with L_AP the equally spaced span, instead of scanning independent level pairs modulo M.

## The parity balance forces span at least twice the largest prime

Each prime reads the same three residues across the even class as across the odd one, so e_0+e_1+e_2≡o_0+o_1+o_2 mod M. The optimal span is at most the equally spaced bound, strictly below M/3. Hence the equality holds over the integers. Match the even and odd positions according to their residues at r. The three nonzero signed differences are multiples of r and sum to zero; one must have magnitude at least 2r. This supplies L≥2r even without symmetry of the level spacing.

## Sharp 3,5,7 witness and comparison

At 3,5,7 the above two-parameter check yields no pairs at spans 14–18, and exactly two ordered pairs at span 19. One witness is e=(0,2,19), o=(9,5,7).

For implementation use B={93,91,5}, A=106 and omit normalized residue 85 on all three wheels, reduced modulo each prime. The forbidden indices are 85,87,90,92,94,104 modulo 105. At indices 0–84 choose any level that avoids all three forbidden residues; at 85 there is none. This is a three-wheel witness, not a fixed folded plateau and not a prime realization.

For all 220 triples drawn from {3,5,7,11,13,17,19,23,29,31,37,41}, the same finite optimization beats the equally spaced optimum in 56 cases and ties in 164. A larger strict example is (3,17,19), where its span is 55 instead of 68. The equality of signed parity sums, rather than symmetry of the individual levels, is the preserved S₃ datum; compare the [same signed spacing before pooling](https://github.com/eliottcassidy2000/math/blob/c4ceb934336936f9da94fd3bb5de56fc460ec5ff/research/heraclitus-gilbreath-signed-overlap-density-order-comparison.md).

Replay for any specified triple and proposed span cap L:
```js
function rows(ps,L){
 const M=ps.reduce((a,b)=>a*b), E=ps.map(p=>{
  const z=M/p;let u=1;while(z*u%p!==1)u++;return z*u;
 });
 const out=[];
 for(let i=1;i<=L;i++)for(let j=1;j<=L;j++){
  if(!ps.every(p=>i%p&&j%p&&(i-j)%p))continue;
  const e=[0,i,j],o=[0,1,2].map(k=>E.reduce((s,z,l)=>s+z*e[(k+3-l)%3],0)%M);
  if(Math.max(...o)<=L)out.push([e,o]);
 }
 return out;
}
if(rows([3,5,7],18).length||rows([3,5,7],19).length!==2)throw Error("ceiling");
```
