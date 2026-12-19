# Two full rounds of a mixed zero clock force alignment

Let θ be an irreducible cubic field multiplier, and let M be its **projective** order. All clocks use one nonzero linear read, with potentially different seed states. Write D for the projective zero line. For every nonzero d modulo M, there is exactly one point x on D with θ^d x also on D: two distinct lines meet in exactly one point. They are distinct because a nonscalar cubic multiplier has no invariant proper nonzero subspace. This is the pair counterpart to the [same-clock triple Smith theorem](https://github.com/eliottcassidy2000/math/blob/612cfc986d1bfe8d83b778ded3158da93e252a9d/research/chan-pak-cubic-clock-equal-step-smith-defect.md).

Take a repeating list of m clock labels L_j and sample them at equal stride d. If md≠0 mod M, two full rounds vanish only if all m adjusted first-round projective states are the **same** point: each must be that unique x for the difference md. Conversely, if the adjusted states agree and lie on the orbit of x, there is exactly one starting phase mod M yielding two full rounds. The next read cannot vanish; the first, (m+1)st and (2m+1)st reads would then repeat the ordered pair at the same nonzero difference, an impossibility. Thus the exact ceiling is two rounds for such an aligned schedule. If md=0, this argument does not apply: the second round simply repeats the first projectively.

If seeds share an orbit, give them offsets a_i relative to one seed. The alignment test is a_(L_j)+jd constant. If a schedule uses seeds in two different orbits, it necessarily fails the two-round test for md≠0. This applies unchanged to the [actual shorter cubic-coset periods](https://github.com/eliottcassidy2000/math/blob/62a8ca0ac3df9e8982195b01f43ac339101e46ba/research/chan-pak-tribonacci-cubic-norm-one-factor-three.md), without counting repeated visits in a longer artificial period.

## Exact replay at five

Repeating II, IP, PP twice yields six zeros for exactly (start,stride)=(22,3) mod 31. The seventh read fails by the theorem. All 25 lifts of that starting phase and stride to mod 155 fail the six-read condition modulo 25. This is different from the [zero-stride pair of clocks](https://github.com/eliottcassidy2000/math/blob/d46a143655c063aa094159bd81a27c04729d52da/research/riemann-chan-pak-uniform-return-pairwise-zero-phases.md) that survives to 125. These are marked sampling statements, not prime attainment.

```js
const V=[[81281,82467,83673],[95481,97335,99225],[190337,193995,197721]];
function replay(q,N){
 let w=V.map(r=>r.map(v=>v%q)),F=Array(N),out=[];
 for(let s=2;s<N+2;s++){
  F[s%N]=w[0];
  w=[w[1],w[2],w[0].map((v,i)=>(v+w[1][i]+w[2][i])%q)];
 }
 for(let s=0;s<N;s++)for(let d=0;d<N;d++)
  if(Array.from({length:6},(_,j)=>F[(s+j*d)%N][j%3]).every(v=>v===0))
    out.push([s,d]);
 return out;
}
if(JSON.stringify(replay(5,31))!=="[[22,3]]"||replay(25,155).length)throw Error("six reads");
```
