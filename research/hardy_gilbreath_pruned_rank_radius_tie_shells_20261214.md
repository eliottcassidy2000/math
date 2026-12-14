# Tied repeated reads protect the rank of a pruned parity bank

In the closed-gate repeated-read model, each of N old bits is independently reported R times through identical binary noise of crossover 0<p<1/2. Write a,b for the probabilities that majority strictly agrees or disagrees with the true bit, u=1−a−b for the tie probability, τ=a−b, and e*=b/(a+b). In the **closed-history bank**, omit the all-zero old word. For N≥2, uniform per-row total variation ε cannot destroy ordinary row rank if
```
2 ε < τ^N/(1−(e*)^N) + N u τ^(N−1)/(2^N−1).                 (1)
```
In particular this beats the full-cube lower radius τ^N/2 even when R is odd, and even R adds a separate tie term. For p=1/4, R=2, N=2, the lower radius rises from 1/8 to 299/1584≈0.188763. The earlier upper radius τ^(N−1)/2 is unchanged; (1) is a lower bound, not the exact pruned radius. [Prior full-cube radius and decoder](https://github.com/eliottcassidy2000/math/commit/1ef9807be61bbd4ae020217206cae2905cd4ddd9) · [Finite repetition setup](https://github.com/eliottcassidy2000/math/commit/b70fff68479beebf5ea8e14dd1ceaa19137430ad).

## Split the output by exactly which reports tie

For any signed coefficient array c on the cube let v be its combination of the original output rows. Normalize ||c||₁=1 and let M_S c sum the two old-bit coefficients over each coordinate in S. Output atoms with tie set S occupy disjoint strata. On a tied coordinate the two old-bit laws have identical pointwise masses summing to u. On each other coordinate collapse strict-majority outcomes to their majority bit. The majority matrix on this non-tie subprobability law is
```
K=[[a,b],[b,a]],    (K^-1)=1/τ [[1−e*,−e*],[−e*,1−e*]].
```
Thus the L1 norm in stratum S is at least u^|S| τ^(N−|S|)||M_S c||₁. This includes S empty and uses no randomized choice on a tie.

## Two separate gains when a row is missing

First consider S empty. The absolute inverse divided by its row sum is the BSC(e*) probability kernel. Each such inverse output row puts at least (e*)^N of its absolute mass in the omitted coordinate x=0. Since c_0=0, the triangle inequality on the other coordinates gives ||v_non-tie||₁≥τ^N/(1−(e*)^N). More generally, deleting a set F instead of 0 uses the denominator 1−min_y P(BSC(e*)(y)∈F); the coordinates must remain registered to apply this statement.

Now use just the strata with one tied coordinate. Put g_x=(-1)^|x|c_x; then ||M_{i}c||₁ is the sum of |g_x−g_y| on cube edges in direction i. Sum over i and replace g by |g|, which can only decrease these differences. Every nonempty level set of |g| avoids zero, so has at least N boundary edges. This minimum-cut fact follows by splitting the cube into two facets: two nontrivial slices contribute at least 2(N−1) by induction, one nontrivial slice adds at least one crossing edge to its N−1 internal cost, and opposite constant slices give 2^(N−1). A level set contains at most 2^N−1 vertices, so integration of the level sets gives total edge variation at least N/(2^N−1) times ||g||₁. The singleton tie strata therefore give the second term on the right of (1), **in addition** to the no-tie term. A uniform row-TV perturbation changes any normalized signed row combination by at most 2ε in L1, proving the rank bound.

One more consequence: for the **full** cube with positive tie probability, the only signed direction attaining the minimum contraction τ^N is the alternating parity vector (up to overall scale). To attain equality all singleton tie contributions must vanish, forcing M_i c=0 for every coordinate i. The alternating vector indeed attains it by tensoring P_0−P_1. If there are no ties, this uniqueness argument does not apply.

This is a linear conditioning theorem for registered binary product channels. It is not a construction of smaller nonnegative banks, a claim about closed histories under the true primes, or an online memory bound.

## Replay

The seeded numerical replay checks the lower inequality on 1,150 signed vectors across 24 small channel/size choices.
```js
// Reproduce the finite norm inequality on seeded signed rows.
let seed=1234567;
function rnd(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;}
const pop=x=>x?1+pop(x&(x-1)):0;
let tests=0;
for(const p of [1/8,1/4,3/8])for(let R=1;R<=4;R++)for(let N=2;N<=3;N++){
 const A=2**R,F=2**N;
 const P=Array.from({length:2},(_,x)=>Array.from({length:A},(_,y)=>{const k=pop(x?(y^(A-1)):y);return p**k*(1-p)**(R-k);}));
 let u=0,a=0,b=0;
 for(let y=0;y<A;y++){if(2*pop(y)===R)u+=P[0][y];else if(2*pop(y)<R)a+=P[0][y];else b+=P[0][y];}
 const tau=a-b,e=b/(a+b),bound=tau**N/(1-e**N)+N*u*tau**(N-1)/(F-1);
 let matrix=Array.from({length:F},(_,x)=>Array.from({length:A**N},(_,y)=>{
  let w=1;for(let j=0;j<N;j++)w*=P[x>>j&1][y>>(j*R)&(A-1)];return w;
 }));
 for(let z=0;z<48;z++){
  const c=Array(F).fill(0);for(let i=1;i<F-1;i++)c[i]=(rnd()>>>9)%31-15;
  c[F-1]=-c.reduce((s,v)=>s+v,0);
  const den=c.reduce((s,v)=>s+Math.abs(v),0);
  if(!den)continue;
  let v=0;
  for(let y=0;y<A**N;y++){let s=0;for(let x=1;x<F;x++)s+=c[x]*matrix[x][y];v+=Math.abs(s);}
  if(v+1e-10<bound*den)throw Error([p,R,N,c]);
  tests++;
 }
}
console.log(tests);

```
