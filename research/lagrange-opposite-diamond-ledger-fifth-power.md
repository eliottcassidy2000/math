# The vertex–edge cross term is a weighted opposite-diamond ledger

In [the two-power inflation law](https://github.com/eliottcassidy2000/math/commit/e2d10398e69300d1509c65f49fd9c49957bafb0e), the candidate fifth power is governed by tr(N CC^T), from [Boxeph's incidence decomposition](https://github.com/eliottcassidy2000/each-problem/commit/34e2a808eaa3c35c0f0a035a62ac74decf1cd938). Here is a named local description.

For a tournament, let h_xy count directed triangles containing edge {x,y}, let r_x count those containing x, and let D_e be the set of third vertices completing the directed triangle on e={u,v}. Define

    J = sum over e sum over unordered {x,y} ⊆ D_e of h_xy.

Thus each pair of directed triangles sharing e charges the completion count of the *opposite* edge between the two unshared vertices. Equivalently J counts a marked pair of triangles with a shared edge and a third triangle containing the opposite edge. The triple can involve four or five distinct vertices; in fact the two endpoints of e cannot complete the opposite edge, because each sees both completing sites in the same direction. Thus a charged witness uses exactly five distinct vertices.

There is an exact identity without regularity:

    tr(N CC^T)
      = Σ_(e={u,v}) (r_u+r_v) h_e² + 2Σ_e h_e³ + Σ_x r_x²
        + 4Σ_(triangle τ) Σ_(e<f in τ) h_e h_f + 2J.

Expand a column quadratic c_e^T N c_e. The two endpoints have coefficient h_e each; their off-diagonal product contributes 2h_e³. The completion sites have coefficient 1. Summing their diagonals counts r_x exactly r_x times for each x, giving Σ r_x². Each term between an endpoint and completion site lies in a unique directed triangle; summing the three edge columns of that triangle counts each pair product four times. The remaining terms are precisely 2J.

For regular tournaments matching the edge-codegree and triangle-overlap-degree histograms, all terms except 2J already agree. Therefore the two-power family reads

    ΔK' = t⁶ Δtr(N³) − 6t⁵ ΔJ,

and a pure fifth-power gap is equivalent to a matched weighted vertex cube with different weighted opposite diamonds. At the ninth-trace correction level with the common squared row sum understood, its signed coefficient is +9ΔJ. This is a named five-vertex motif plus an independently weighted vertex triangle, rather than a trace of a giant triangle-overlap matrix.

## Bounded controls

The exact expansion was checked on 1,000 seeded arbitrary tournaments of orders 3–12. An exhaustive circulant affine-orbit scan found no pure fifth-power witness through odd order 39 under the two stated histograms and the fixed vertex cube. A more permissive scan omitting the fixed vertex cube found no cross-term gap at all through 35 with those histograms. These are finite exclusions, not an all-order invariance claim. They do not rule out noncirculant bases or a construction tuning several module types.

## Three historical lenses

* The [projective quadrangle secant ledger](https://github.com/eliottcassidy2000/math/blob/e839205abb8c66209b7273725ffae78f151e08e7/research/project11-rank-three-quadrangle-second-third-RS-boundaries.md) distinguishes concurrence at a shared site from crossings of opposite sides. Here it is not the shared arc that receives the extra charge.
* The [symplectic quadrangle Betti alias](https://github.com/eliottcassidy2000/math/blob/e839205abb8c66209b7273725ffae78f151e08e7/research/littlewood-erdos151-maximal-repeated-centers-symplectic-quadrangle-betti-alias.md) likewise warns that matching scalar overlap does not fix the named opposite read.
* The [S315 diamond-to-staircase codec](https://github.com/eliottcassidy2000/math/blob/e839205abb8c66209b7273725ffae78f151e08e7/04-computation/diamond_codec_s315.py) uses a different diamond and is a numerical/structural comparison only: named endpoints are retained before recording the compressed staircase.

```javascript
console.log((()=>{
let seed=353121, trials=0;
for(let n=3;n<=12;n++)for(let z=0;z<100;z++){
let A=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;A[i][j]=seed&1;A[j][i]=1-A[i][j];}
let N=Array.from({length:n},()=>new Int32Array(n)),T=[],E=Array.from({length:n*n},()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(A[i][j]===A[j][k]&&A[i][j]===A[k][i]){T.push([i,j,k]);N[i][i]++;N[j][j]++;N[k][k]++;for(let [a,b,c] of [[i,j,k],[i,k,j],[j,k,i]]){N[a][b]++;N[b][a]++;E[a*n+b].push(c);}}
let lhs=0,rhs=N.reduce((val,row,i)=>val+row[i]**2,0);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let h=N[i][j],L=E[i*n+j],B=[i,j,...L], w=[h,h,...L.map(()=>1)];
for(let v=0;v<B.length;v++)for(let u=0;u<B.length;u++)lhs+=w[u]*w[v]*N[B[u]][B[v]];
rhs+=(N[i][i]+N[j][j])*h*h+2*h*h*h;
for(let p=0;p<L.length;p++)for(let q=0;q<p;q++)rhs+=2*N[L[p]][L[q]];
}
for(let [i,j,k] of T){let [a,b,c]=[N[i][j],N[i][k],N[j][k]];rhs+=4*(a*b+b*c+c*a);}
if(lhs!==rhs)throw [n,z,lhs,rhs];trials++;
}return trials;})());
```
