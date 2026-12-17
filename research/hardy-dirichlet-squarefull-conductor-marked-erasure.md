# At squarefull conductors, every pure-grid direction detects every primitive character

[Riemann's conductor-45 test](https://github.com/eliottcassidy2000/math/blob/65962b5d1cc7d8d813fe22036537b67794678a94/research/dirichlet-conductor45-marked-character-exact-erasure-distance.md) distinguishes keeping *some* conductor-pure test from keeping one prescribed primitive character visible. That distinction is real at 45. At a conductor with **every prime exponent at least two**, there is an exact opposite theorem: for any erasure pattern, every prescribed primitive character is visible if and only if some pure test survives. The exact number of adversarial erasures required to blind a prescribed character is the entire primitive-conductor dimension.

## Proof by a marked cyclotomic grid

Let c=∏ p^a, all a≥2. Apply the [last-fiber projector](https://github.com/eliottcassidy2000/math/blob/25ecafafefa98b3e40c4c8a11a0107a10c26e786/research/hardy-dirichlet-grh-native-conductor-smith-normalization.md). The ports are a disjoint union of B=∏ φ(p^(a−1)) grids of sizes p along their axes. Each axis is a coset of the last reduction kernel of order p. The conductor-pure rational space on one grid is the tensor product of the axis zero-sum spaces W_p={u∈Q^p : Σu=0}. This statement uses actual line sums, not the stricter integral image of the cleared projector.

Fix any primitive character χ modulo c. Its local restriction to each last kernel is nontrivial by primitivity; as the coordinate varies in that fiber the values are the pth roots of unity, times a common nonzero phase. Removing that phase and reindexing the fiber, the local evaluation is
```
W_p → Q(ζ_p),     u ↦ Σ_j u_j ζ_p^j.
```
The only rational relation on the p roots is their sum. The all-ones vector has augmentation p≠0 in Q, so it is not in W_p. This local map is an isomorphism. The cyclotomic fields for **distinct** primes tensor faithfully into Q(ζ_∏p): the map is onto by Bézout and its dimensions agree by the degree φ(∏p)=∏(p−1). It follows that on each marked grid the character functional is an isomorphism of rational vector spaces onto this field, up to the common phase. In particular **every nonzero rational pure vector supported in a single grid pairs nontrivially with every primitive character**.

This does not assert injectivity on arbitrary complex vectors, or on sums across several different grids. For the erasure conclusion this is enough: the pure space splits as a direct sum of grids even after imposing an arbitrary set of erased coordinates, so if any test remains, a rational one can be chosen in a single surviving grid.

## Sharp erasure count

A grid has dimension d₀=∏(p−1). Erasing one port imposes at most one linear condition on that dimension. Thus fewer than Bd₀ erasures in all cannot kill all pure directions, and cannot blind even one primitive character. Conversely delete the (p−1)-by-…-by-(p−1) information box in each grid, omitting one last coordinate value on each axis. Its entries determine the whole grid: first recover the missing hyperplane on one axis by the zero line sums, then recover the others successively. Deleting these Bd₀ ports makes every pure direction vanish. Therefore the exact threshold is
```
B d₀ = φ(c) ∏_(p|c) (1−1/p).
```
At c=225=3²·5² there are eight 3×5 grids, and **64 erasures** are necessary and sufficient to blind any specified primitive character. On two prime axes this also shows every simple cycle has nonzero period: its signed indicator is a nonzero rational pure vector.

## The separate integral defect

In the primitive zero-sum basis e_j−e_(p−1), j<p−1, and the power basis of Z[ζ_p], the above map has matrix I+J, since ζ_p^(p−1)=-Σ_(j<p−1)ζ_p^j. Its Smith factors are p once and 1 a total of p−2 times: in the cokernel all coordinate generators equal the negative of their sum, so the quotient is cyclic and has order p. Tensoring over the distinct primes gives a per-grid index ∏_p p^[∏_(q≠p)(q−1)] after removing the common phase. These factors are for the **character period map**, not for the earlier cleared projector. Rational detectability, preservation of ports, and integral reachability are three separate questions. The theorem does not certify a positivity margin or Dirichlet GRH.

## Replay
```js
const n=(()=>{
const mod=x=>(x%101+101)%101;
function rank(L,n){let piv=[];for(let row of L){let v=row.slice();for(let j=0;j<n;j++)if(v[j]){if(!piv[j]){const z=v[j];let q=1;while(mod(q*z)!==1)q++;piv[j]=v.map(x=>mod(q*x));break;}const q=v[j];for(let k=j;k<n;k++)v[k]=mod(v[k]-q*piv[j][k]);}}return piv.filter(Boolean).length;}
const cart=(d)=>d.reduce((A,k)=>A.flatMap(a=>Array.from({length:k},(_,i)=>[...a,i])),[[]]);
let checks=0,seed=725;
for(let p of [[2],[3],[2,3],[3,5],[2,3,5],[3,7],[3,5,7]]){
 const B=cart(p.map(j=>j-1)), S=cart(p), n=B.length;
 const period=B.map(x=>B.map(y=>x.reduce((m,a,i)=>m*(1+Number(a===y[i])),1)));
 if(rank(period,n)!==n)throw Error("period");
 const evals=S.map(x=>B.map(y=>x.reduce((m,a,i)=>m*(a===p[i]-1?-1:Number(a===y[i])),1)));
 if(rank(evals.filter((_,i)=>S[i].every((x,j)=>x<p[j]-1)),n)!==n)throw Error("deletion box");
 for(let q=0;q<100;q++){
 const E=evals.filter(()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%17<3;});
 if(E.length<n&&rank(E,n)>=n)throw Error("too few erasures");
 checks++;
 }
}
return checks;
})();
if(n!==700)throw Error("case count");
console.log(n);
```
