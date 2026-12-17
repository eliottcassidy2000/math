# Runner M3c: exact integral seam and all large-odd modular tournament aliases

This is the *Lonely Runner M3c* mechanism, not the [functional-digraph MC3 return](https://github.com/eliottcassidy2000/math/blob/2e4a20ca25917d5df166fd63d535426e6dbb3e64/research/tournament-simplex-frieze-mc3-paired-smith-returns.md). The [old M3c score frieze](https://github.com/eliottcassidy2000/math/blob/3f08bd3ac027749a02eb2e3b4d5ec0945be898f4/research/m3c-frieze-tournament-simplex-exact-score-recovery.md) is the gradient part; [Euler's simplex dictionary](https://github.com/eliottcassidy2000/math/blob/a6d713ced06c0bacf535a273cf9a5d1407f32858/research/m3c-frieze-simplex-score-circulation-volume.md) restores circulation with named triangle curls. Those data are independent over Q. Over Z they have an exact compatibility defect; on actual unit tournaments its observable aliases have a much smaller and explicit geometric description.

## The integral repair is the reduced Laplacian of the simplex

[Erdős independently obtained the unrestricted modular count](https://github.com/eliottcassidy2000/math/blob/6db8fc4fa0ed9e3cb36adf1712f0da315bca4b32/research/m3c-integral-score-circulation-critical-group-and-modular-blindness.md) in the same discussion. The unit-tournament fiber classification below explains exactly which of those weighted aliases survive the ±1 condition.

For a skew integer edge array S on n≥2 named vertices, let d=S1 be its ordered row sums, whose total is zero. At a distinguished vertex o read c_ij=S_oi+S_ij+S_jo for i,j≠o. Subtract the skew array B with all o-edges zero and B_ij=c_ij. The difference has zero curl on every anchored triangle, and equals a gradient x_i−x_j with x_o=0 (set x_i=S_io). Thus if r=d−B1, the reconstruction is
```
x_i = (r_i−r_o)/n,    i≠o.
```
The edge array exists integrally iff all r_i are congruent mod n. The cokernel of the score-and-curl read is (Z/n)^(n−2): after the integral shear (d,c)↦(r,c), the only nonidentity block in the read is nI_(n−1)−J_(n−1), the reduced Laplacian of K_n. Its determinant is n^(n−2). Its cokernel is killed by n since (nI−J)(I+J)=nI, and modulo every prime dividing n its rank is one. By ordinary Smith theory these three facts force one invariant factor 1 and all the remaining factors n.

This also prices modular loss exactly for unrestricted edge arrays: modulo m there are gcd(n,m)^(n−2) edge arrays per nonempty read fiber. In particular the split into score and curl, though unimpaired over Q, has one n-primary loss per hidden direction. The simplex skeleton, not the choice of triangle anchor, gives the reduced Laplacian.

## Unit tournament aliases for every odd m≥5

Now take S,T with all off-diagonal entries ±1. Equality of their anchored curls mod m means T_ij−S_ij=x_i−x_j mod m. Consequently every pair of potential values differs by 0 or ±2. For odd m≥5 any such potential uses at most two distinct values: after translating and multiplying by the inverse of 2 a triple would have to be {0,1,−1}, and its last difference 2 is neither 0 nor ±1. A nonconstant potential therefore partitions the labels into two shores. All crossing arcs switch, in one uniform direction; all within-shore arcs are unchanged. Equality of scores requires both shore sizes divisible by m. These conditions are also sufficient.

Uniform directed cuts of a tournament are precisely the cuts between successive strongly connected components in their unique topological order: a strong component cannot straddle a one-way cut, and the condensation of a tournament is transitive. Reversing the entire cut rotates that ordered list, leaving each component intact. Thus **the full fiber** is given by rotating the component order at prefix sizes divisible by m, including the zero cut. With m∤n the read is injective; with m|n the largest fiber has exactly n/m elements, attained by a transitive tournament. A strongly connected tournament is always injective in this read, even when m divides n. If scores are kept exactly rather than mod m, a nonempty cut cannot preserve them, so even modulo-m curls then recover every tournament.

## Why three is different

Modulo 3 there can be three potential values. In the three-class case each interclass arc switches along a uniformly oriented directed 3-cycle of shores. Scores agree mod 3 exactly when the three sizes are congruent mod 3; with exact scores they must be equal. Two classes still require a uniform cut with each size divisible by three. The first collision is the two orientations of a directed triangle, with identical zero exact scores. A finite replay at n=6 gives 29,328 singleton read fibers and 1,720 two-element fibers mod 3; all 32,768 reads at modulus 9 are different. The classification is all-orders and does not assume the latter finite pattern persists.

For a frieze plate, this separates three operations: least-squares scoring, naming the cycle transport, and lifting that transport integrally. For the Mondrian thread this is a finite comparison of marked seam data, not a proof that any such seam is geometrically realizable. [Prior simplex–cuboid edge chart](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/07-reflections/simplex-cuboid-duality.md) · [Named Smith-landscape atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md).

## Exact small replay
```js
for(const q of [3,9]){
 const n=6,E=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const f=x=>(x%q+q)%q,D=new Map();
 for(let w=0;w<1<<E.length;w++){
  const S=Array.from({length:n},()=>Array(n).fill(0));
  E.forEach(([i,j],k)=>S[j][i]=-(S[i][j]=1-2*(w>>k&1)));
  const d=S.map(row=>f(row.reduce((a,b)=>a+b))), c=[];
  for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)c.push(f(S[0][i]+S[i][j]+S[j][0]));
  const k=d.concat(c).join(",");D.set(k,(D.get(k)||0)+1);
 }
 const H={};for(const v of D.values())H[v]=(H[v]||0)+1;
 if(Object.values(H).join()!==(q===3?"29328,1720":"32768"))throw Error("read histogram");
}
```
