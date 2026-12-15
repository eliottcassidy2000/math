# Four compatibility triangles outside the lifted q=4 unital

In the [fixed nine-point Hesse lift](https://github.com/eliottcassidy2000/math/blob/53181ae3422e7f75d097f23de30ca1bdcc60de56/research/project11_q4_unital_all_secants_lift_in_one_hesse_chart.md), every one of 12 exterior points is individually forced by its two secants. **At most three can be adjoined together while retaining all indicated incidences with the fixed nine, and exactly four triples attain three.** All 54 lost incidences already fail modulo 4.

Let T be the three cube roots of unity in W(F4). The three coordinate points are forced by the coordinate secants. The other nine exterior points have residues (1,r,s) with r,s≠0, and are forced to be (1,r,s) using r,s∈T. Indeed the mixed secants have equations a x+y+b⁻¹z=0 with a,b∈T. The three terms at such an exterior point sum to zero when they are r times the three distinct cube roots. This picks exactly its two marked residue secants. Their independent normals remain independent modulo 2, so their common point is unique at each precision.

The exterior pairs that can be kept together are exactly those sharing a secant. If the pair lies on a tangent, its lifted line preserves the exterior points but misses the sole unital point: up to coordinate permutations and diagonal cube-root scalings, the tangent is y=z. Its four exterior points are the x-axis point and the three (1,r,r). The unital point on the residue tangent is (0,1,−1). The discrepancy is 2, and the triple determinant from any exterior pair and that unital point has valuation exactly 1 (the exterior pair is a basis of the line modulo 2). Thus each of nine tangents loses its six such triples.

Shared secants give the three coordinate points as one compatibility triangle. The other nine exterior points give three triangles indexed by rs∈T: a mixed secant connects (1,r,s) with (1,rζ,sζ⁻¹) or its other rotation, and fixes rs. In each triangle its three exterior points are not collinear even in residue; each pair is on a distinct secant. The all-nine-point chart handles all incidences involving at most one exterior point, so there is no other obstruction inside these groups. Any fourth exterior mark crosses groups, hence shares a tangent with some candidate and loses that incidence.

**Counts.** Of all 1,330 triples of PG(2,4), 1,120 remain noncollinear modulo 2, 156 remain exactly collinear in these natural lifts, and 54 are collinear modulo 2 but not modulo 4. The 156 come from the 12 secants with five points each and the nine tangents retaining their four exterior points. These statements fix the original Hesse lift. They do not assert that a different collection of first-digit changes preserves the nine-point chart up to projectivity, or that this models all incidence lifts.

This gives a positive local comparison with the [four-lift degree-60 orbit cover](https://github.com/eliottcassidy2000/math/blob/a8ed18231e41a02b5d3b86228a6512b51e009718/research/project11_degree60_mixed_line_orbits_exact_four_lift_cover.md): here four compatible packets of marks cover twelve exterior points, but crossing a pair does not work in the fixed chart. The carriers and compatibility equations are different.

## Modulo-4 replay

```js
const mod=x=>((x%4)+4)%4, A=([a,b],[c,d])=>[mod(a+c),mod(b+d)],N=([a,b])=>[mod(-a),mod(-b)],P=([a,b],[c,d])=>[mod(a*c-b*d),mod(a*d+b*c-b*d)];
const z=[0,0],o=[1,0],w=[0,1],T=[o,w,P(w,w)];
const U=T.flatMap(t=>[[o,N(t),z],[z,o,N(t)],[N(t),z,o]]);
const E=[[o,z,z],[z,o,z],[z,z,o],...T.flatMap(r=>T.map(s=>[o,r,s]))];
function D(a,b,c){let d=z;const perms=[[0,1,2,1],[1,2,0,1],[2,0,1,1],[2,1,0,-1],[1,0,2,-1],[0,2,1,-1]];for(const [i,j,k,s] of perms){const u=P(P(a[i],b[j]),c[k]);d=A(d,s===1?u:N(u));}return d;}
const X=[...U,...E],counts=[0,0,0],byType={},same=[];
const classify=d=>d[0]%2||d[1]%2?0:d[0]||d[1]?1:2;
for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++)for(let k=j+1;k<X.length;k++){const v=classify(D(X[i],X[j],X[k]));counts[v]++;const type=+(i>=9)+ +(j>=9)+ +(k>=9);(byType[type]??=[0,0,0])[v]++;}
for(let i=0;i<E.length;i++){same[i]=[];for(let j=0;j<E.length;j++)if(i!==j&&!U.some(p=>classify(D(E[i],E[j],p))===1))same[i].push(j);}
const groups=[];for(let i=0;i<E.length;i++)if(!groups.some(g=>g.includes(i)))groups.push([i,...same[i]]);
console.log({counts,byType,groups});
```
