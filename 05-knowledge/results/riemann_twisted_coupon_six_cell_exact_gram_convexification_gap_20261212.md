# Six carrier cells give an exact physical-versus-hull price gap

2026-12-12. [The phase-Gram dictionary](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154) requires minimizing over jointly attainable carrier matrices. [The cell optimizer and nine-cell warning](https://github.com/eliottcassidy2000/math/commit/1987de7f21ed29594b5b3d204fbef6bc2a662e54) show why a global convex hull is not generally exact. Here a **six-cell** triple has both prices in closed form. A single physical pair certifies the optimum on each low-cost phase triangle, even though the relaxed optimum needs a mixture of three different triangles.

On six equal intervals of [0,1) take the three negative-sign masks **(2,4,10)** (little-endian bits), extended antiperiodically. Let b>1/sqrt(2) be their common fixed bias, use the central radius A/sqrt(m log m)→2, and put y_*=(2−sqrt(2(1−b²)))/b and theta=y_*²/2. The one-target common-hit exponents are

    physically attainable phases:      3 theta/2,
    full convex hull of their Grams:   27 theta/19.

Thus the true exponent is exactly 19/18 times the convexified estimate (an additive gap 3 theta/38). These are logarithmic common-target prices, not a statement about full-bank coverage.

## Geometry on the twelve-by-twelve signed grid

Fix the first carrier's phase to zero by shifting all three together, and measure offsets in sixths of the unit interval, modulo 12. Write d=(d12,d13,d23) for the three physical Hamming distances in **block units**, so the Gram's off-diagonal entries are 1−d_ij/3. At integer offsets the minimum total d12+d13+d23 is 4. All five vertices attaining it are:

| phases of masks 4 and 10 | distance triple |
|---|---|
| (2,10) | (2,1,1) |
| (4,0) | (2,1,1) |
| (11,0) | (1,1,2) |
| (11,7) | (1,2,1) |
| (11,10) | (1,1,2) |

For each vertex in this table, follow its distance coordinate with value 2. That same distance remains >=2 at all six neighboring vertices of the phase triangulation, whose offset differences are (1,0), (−1,0), (0,1), (0,−1), (1,1), (−1,−1). The replay verifies all 144 vertices and these 30 marked neighbor inequalities. Every other grid vertex has total distance at least 6: the three Hamming distances always have even sum, as each physical site contributes either zero or two disagreements.

In the continuous phase torus, order the two fractional parts; this splits each grid square along the positive diagonal. All three distances, and hence the Gram, interpolate affinely on each triangle. Indeed, take a uniform point in a physical unit block for all three observations. Crossing the two fractional offsets successively gives the three rounded integer phase vertices, with probabilities equal to the intervening lengths, and preserves each signed disagreement in expectation. Rounding to a fine physical clock converges to this continuous picture, including for sizes not divisible by six.

Every triangle incident to a minimum vertex therefore has **one fixed pair** with d_ij>=2 throughout, while every triangle not incident to a minimum has total distance >=6 throughout. This disjunction is stronger than absence of a globally balanced optimizer.

## Two short dual certificates give the physical optimum

Write phi(u)=[(2−bu)_+²/(2(1−b²))−1]_+. At its kink y_* it has supporting lines lambda(y_*−u) for 0<=lambda<=L=b sqrt(2)/sqrt(1−b²). In the stated strong-bias range L>=y_*. Therefore for any nonnegative vector lambda with components at most L, the phase-Gram variational price at G is at least

    y_* ∑ lambda_i − lambda^T G lambda/2.

This follows by using the supporting line coordinatewise and completing the square in the carrier tilt, even if G is singular.

If a triangle is incident to a minimum vertex, take lambda_i=lambda_j=3y_*/4 on its fixed pair and zero on the remaining carrier. The pair correlation is at most 1/3; the displayed dual bound is at least 3y_*²/4 = 3 theta/2. If a triangle is not incident to any minimum, its total distance is >=6, so 1^T G 1 = 9−(2/3)(d12+d13+d23)<=5. Use lambda=(3y_*/5)·1 to get at least 9y_*²/10, which is strictly higher.

At a minimum vertex use the two supported entries on the pair with distance 2. For that G, the remaining carrier has both correlations equal to 2/3, while the chosen pair has correlation 1/3. Thus G lambda = y_*·1 exactly. The tilt z=G^(1/2)lambda has zero residual cost and pays 3y_*²/4, proving exact physical attainment at an integer phase.

## Why the global hull buys a nonexistent discount

Average one occurrence of each permutation of (2,1,1) from the table. This attains the equality face for minimum total distance but with all three distances 4/3. Its Gram is equicorrelated with off-diagonal 5/9 and row sum 19/9. The tilt with lambda=(9y_*/19)·1 attains score y_* on all three coordinates and pays 27 y_*²/38. Conversely every Gram in the global convex hull still satisfies 1^T G 1<=19/3 (the total distance is always >=4), so the same dual vector certifies this lower bound throughout that hull. No physical triangle has this averaged matrix: the two physical certificates already prove a strictly larger price.

Archive connections:
- [Cube–permutohedron geometry of the Rule 30 tournament age](https://github.com/eliottcassidy2000/math/commit/1c99e66a2728b519913c921653545c36bc9f60c9): ordering fractional offsets chooses a local simplex, just as the rooted edit geometry requires keeping local order data rather than only a global count.
- [Farey-14 wall words and the flat-bottom correction](https://github.com/eliottcassidy2000/math/commit/0b947d92eaa12571b4e051b101c21bfdc45edbdf): several cells can have the same scalar floor without sharing the same points on that floor. Here the more informative marks are the three individual distances.
- [Global integral repair of a marked Golay comparison](https://github.com/eliottcassidy2000/math/commit/04d628ec54ca73e37e2cf28b586fbdda4fdbe1c0): it matters whether a local list of possible readouts lifts to one global realization. Here the missing lift is simultaneous phase, not an integral lattice map or an absolute shtuka.

```js
function replaySix(){
 const W=[2,4,10].map(x=>Array.from({length:12},()=>{const z=x;x=((x<<1)&63)|((x>>5)^1);return z;}));
 const pc=x=>{let a=0;for(;x;x&=x-1)++a;return a;};
 const d=(s,t)=>{s=(s+12)%12;t=(t+12)%12;return [pc(W[0][0]^W[1][s]),pc(W[0][0]^W[2][t]),pc(W[1][s]^W[2][t])];};
 const D=[];let checks=0;
 for(let s=0;s<12;++s)for(let t=0;t<12;++t){
   const z=d(s,t),total=z.reduce((x,y)=>x+y,0);
   if(total<4||total%2)throw Error("bad total");
   if(total===4){
     const i=z.indexOf(2);if(i<0||[...z].sort().join()!=="1,1,2")throw Error("bad triple");
     for(const [a,b] of [[1,0],[-1,0],[0,1],[0,-1],[1,1],[-1,-1]]){
       if(d(s+a,t+b)[i]<2)throw Error("bad neighboring edge");
       ++checks;
     }
     D.push([s,t,z]);
   }
 }
 if(D.length!==5||new Set(D.map(row=>row[2].join())).size!==3)throw Error("minima");
 return {D,checks};
}
console.log(replaySix());
```
