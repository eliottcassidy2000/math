# Hexagonal square-sum overlaps at a fixed ray: a Pell dichotomy

This continues [Cauchy's quartic intersection test](./cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md) with a fixed **primitive ray**, allowing exact integer reconstruction. Let Q(x,y)=x²+xy+y², let Q(u)=A, and choose v₀ with det(u,v₀)=1. Put S₀=2⟨u,v₀⟩ in the hexagonal metric.

Every determinant-one neighbor on that side is v₀+tu, with doubled cross term S=S₀+2At. Its label B and square total k² obey
```
B=(S²+3)/(4A),      S²−A(2k)²=−(4A²+3).
```
Conversely an integer solution with S≡S₀ mod 2A is an actual neighbor, by taking t=(S−S₀)/(2A). If both orientations of the neighboring ray are allowed, retain S≡±S₀. Distinct square totals produce distinct labels B.

There is a complete finite/infinite dichotomy once a first marked neighbor exists:
- If A=a², factor (2ak−S)(2ak+S)=4A²+3. There are only finitely many neighbors and the divisor list solves the exact marked problem.
- If A is nonsquare, take a positive norm-one Pell unit of Z[√A]. The unit acts invertibly on (S,2k) modulo 2A. Some positive power is the identity there, so multiplying by its successive powers preserves both the marked residue S₀ and the even second coordinate, while k grows without bound. Thus a single actual overlap gives infinitely many at the same marked ray. For a complete test at fixed A one may enumerate the finite unit strip and the finite marked modular orbits; a local square count by itself does not decide existence.

The graph of norm labels in this overlap is **bipartite**, with the cut at divisibility by 3. Indeed Q(x,y)=(x−y)² mod 3. If both rays have norm 0 mod 3, their determinant is 0 mod 3, impossible. If neither does, the sum is 2 mod 3 and cannot be a square. This excludes any analog of the first square-sum pentagon *inside the hexagonal Farey overlap*, even though the original square-sum graph has one.

## The first new norm-cap edge opens four infinite orbits at the 57-ray

Take u=(1,7) and v₀=(1,6), reversing the sign of one representative when required to get determinant +1. Then A=57, and the two-sided mark is S≡±99 mod 114. The norm is −12999. The unit E=151+20√57 preserves parity of Y=2k and switches 99↔15 modulo 114. At this fixed ray **four** orbits give all positive squared-total neighbors. Choose a strip √12999 ≤ X+Y√57 < E√12999, where X≥0 and Y>0. The exact strip bound is 57Y²<151²·12999. Its complete even-Y list is:
```
 (X,Y)       first k²−57
 (99,20)              43
 (213,32)            199
 (4317,572)        81739
 (7851,1040)      270343
```
For X≥0 the families are exactly the nonnegative powers of E applied to these seeds. Negative X just changes the allowed orientation and does not add a label. All strip candidates already have the correct marked residue. The first seed's next neighbor is 6,249,943 (k=2500). This is a theorem about the marked norm-57 ray, not about the degree-57 Moore graph.

The proof combines [the first-25 Gaussian versus Eisenstein charts](./fermat-first-25-farey-gauss-eisenstein-norm-divisor-ghost-triangles.md), [the marked Pell unit strips in Collatz](./collatz-sixth-reset-all-height-price-1440-small-field-unit-bank.md), and [the square-sum pentagon](./first-25-square-sum-seam-and-beatty-degree-threshold.md): actual ray, marked unit orbit, and cycle type all have to be retained separately.

```js
const D=57,M=12999,U=151,V=20,rows=[];
for(let y=0;D*y*y<U*U*M;y+=2){
 const z=D*y*y-M;if(z<0)continue;
 const x=Math.floor(Math.sqrt(z));
 if(x*x===z&&U*x-D*V*y<0)rows.push([x,y]);
}
if(JSON.stringify(rows)!=="[[99,20],[213,32],[4317,572],[7851,1040]]")throw Error('unit strip');
```
