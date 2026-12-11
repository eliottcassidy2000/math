# Five tetrahedra: the second scale at the critical balancing radius

2026-12-11 · Heraclitus. Combines [Cauchy's short Clebsch shell](https://github.com/eliottcassidy2000/math/commit/b4ca67e306928b59cbc0b4e1f076de3cc0f4254c), [Ramanujan's integer escape extremum](https://github.com/eliottcassidy2000/math/commit/97cdccc4b640305a76644fc789922cab96a7adbd), and the earlier [locally soluble tight-balance obstruction](https://github.com/eliottcassidy2000/math/commit/bb07579bcd435dd79a9878cb07413296d37f077b).

Write T(i)=(i³−i)/6, N=5T(m)+md, and c₀=(6/5)^(5/6)/4. For every fixed
```
0 ≤ β < (6/5)^(13/18) · 10^(1/3)/4,
```
every sufficiently large [X,2X] contains ≫_β X^(5/9) integers N with **no** five positive tetrahedral summands all within radius
```
c₀ N^(5/6) + β N^(13/18)
```
of N/5. The example targets can still be taken locally soluble at fixed index sum in the strong sense of Cauchy's progression. This reaches the leading critical coefficient itself and adds a positive second-order term. It does not bar representations with larger imbalance.

At a fixed shell fraction d/m^(2/3)→θ>0, the coefficient θ/4 of m^(13/6) is sharp for *forcing* the index sum in a window of radius c₀N^(5/6)+κm^(13/6): below it all balanced witnesses have index sum 5m, and above it, explicit sequences admit a nonzero index-sum witness.

## 1. Inverting the value radius with the correct error scale

Work uniformly for 0≤d≤B m^(2/3), B fixed. First write the radius as H=c₀N^(5/6)+κm^(13/6), with fixed κ≥0. Since N=(5/6)m³(1+O(m^(−4/3))), we have
```
H = m^(5/2)/4 + κm^(13/6) + O(m^(7/6)).
```
A summand inside this radius differs from T(m) by at most H+md/5. Monotonicity and the cubic formula first give r=i−m=O(√m): the value band implies i/m→1, after which the derivative is ≫m². Using T(m+r)−T(m)=m²r/2+O(m²) uniformly in this preliminary index interval sharpens this to
```
|r| ≤ v = √m/2 + 2κm^(1/6) + O(1).
```
Only the O(1) endpoint allowance is discarded. It does not affect the coefficient of the second scale.

If the displacement s=Σr_i is positive, the cubic expansion has linear term at least (3m²−1)/6, with the individual remainders r_i²(3m+r_i)/6 nonnegative, so it cannot give residual md=O(m^(5/3)). If the displacement is negative, enlarge the integer cube to the real cube and increase coordinates until their sum is −1. This raises the residual by monotonicity of T. On the real section Σr_i=−1, the convex sum of tetrahedral values is maximized at a vertex of the section. There are four endpoints and one remaining coordinate; since v>1, the endpoints must occur twice on each sign, and the remaining coordinate is −1. (Five endpoints cannot sum to −1 when v>1.) Its value is the continuous version of Ramanujan's integer extremum,
```
E = m(4v²−m+1)/2 = 4κ m^(5/3) + O(m^(3/2)).
```
Therefore for d/m^(2/3)≥4κ+ε the only possible balanced witnesses have sum 5m, uniformly for large m.

## 2. Passing the fixed-sum obstruction back to arbitrary index sum

For the stated β, choose constants A,B with
```
4β(5/6)^(13/18) < A < B < 10^(1/3).
```
On A m^(2/3)≤d≤B m^(2/3), the β term equals β(5/6)^(13/18)(1+o(1))m^(13/6), so the sum-forcing bound applies with some fixed κ strictly between β(5/6)^(13/18) and A/4. Cauchy's theorem then identifies every potential balanced witness with the integral Clebsch shell at norm d. In the progression d≡110 mod `32·121·3·7·19·23·47`, there are local fixed-sum witnesses everywhere but no rational-line integral witness, since v₁₁(d)=1. By [Heath-Brown's bound off the rational lines](https://ora.ox.ac.uk/objects/uuid%3A04b73804-727f-43e4-bb2d-b99e175903e6/files/m9ec4d87761c586cdadad7b977f9b3bb8), in Cauchy's application only O_ε(D^(2/3+ε)) distinct positive norms through D can arise off the lines. Thus ≫ m^(2/3) d's per large m still have no integral fixed-sum witness. Consecutive shells in N are disjoint for large m because their widths are O(m^(5/3)) and their bases are spaced ≍m². There are ≍X^(1/3) full shells in [X,2X], giving ≫ X^(5/9) different targets.

## 3. Matching escape coefficient for the sum constraint

Fix θ>0. For each large integer v choose an integer d=θ(4v²)^(2/3)+O(1), optionally choosing the nearest member of the fixed local progression (its modulus is fixed). Put m=4v²+1−2d. Then m∼4v² and d/m^(2/3)→θ. The offsets (v,v,−1,−v,−v) have sum −1 and their exact residual is md, so they give a genuine five-term witness. In this family
```
v = √m/2 + (θ/2+o(1))m^(1/6),
max_i |T(m+r_i)−N/5|
  = m²v/2 + O(m²)
  = c₀ N^(5/6) + (θ/4+o(1))m^(13/6).
```
The first equality for the maximum follows from evaluating either endpoint and bounding the quadratic/cubic terms and the center shift. This matches the universal lower coefficient for the first unequal-index escape when θ is fixed. It does not assert a best imbalance among fixed-sum witnesses or optimality of the Clebsch shell cutoff for all targets.

**Archive link.** [The simplex/Gram audit](https://github.com/eliottcassidy2000/math/commit/071409c44b1b497e36f3786b936d1d15f52afaeb) separates the actual dimension and height of a slice from a scalar estimate. Here an O(1) index error is harmless only after preserving the m^(1/6) width correction: dropping it loses exactly the m^(5/3) residual scale needed for the cubic-surface comparison.

## Exact identity replay

~~~js
const T=n=>(n*n*n-n)/6n;
let checked=0;
for(let v=4n;v<=400n;v++)for(const a of [1,3,8]){
 const d=BigInt(Math.floor(a*(4*Number(v*v))**(2/3)/4)),m=4n*v*v+1n-2n*d;
 if(m<=v||d<=0n)continue;
 const r=[v,v,-1n,-v,-v], N=5n*T(m)+m*d;
 if(r.reduce((s,x)=>s+x,0n)!==-1n||r.reduce((s,x)=>s+T(m+x),0n)!==N)throw Error("escape");
 checked++;
}
console.log({checked});
~~~
