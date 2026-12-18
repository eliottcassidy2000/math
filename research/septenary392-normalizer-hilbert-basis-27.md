# The 392-permutation normalizer carrier has 27 primitive banks

The [two-coordinate scale conductor](https://github.com/eliottcassidy2000/math/blob/84932bb0b3685155c52c27d6cbf8d2acbdd2bfd3/research/septenary39-order21-carrier-392-exact-conductor-302.md) gives 11 minimal *scales*. If the two free orbit multiplicities u,v are kept instead of forgotten, there are exactly **27 indecomposable nonnegative integer banks**. They form the Hilbert basis in (d,u,v) coordinates. Thus even a decomposable scale can carry an indecomposable bank at that same scale. For example at scale 317 there are two primitive banks, (317,44,20) and (317,104,80), and the primitive at scale 2412 cannot be decomposed despite 2412 being a sum of positive feasible scales.

## A finite completeness certificate from the cone

Write each orbit multiplicity as (a d+b u+c v)/480, using the coefficient triples of the linked note, including the two free rows. The cone section d=1 is a hexagon. In cyclic order, its rays have the following **primitive heights in the actual congruence lattice** (not the ordinary denominator of the rational vertex):
```
ray triples     (60,0,0), (84,36,36), (1629,696,576),
                (135,24,48), (258,0,48), (2412,336,144)
```
To verify this, find all pairwise intersections of the inequalities on d=1 and retain the feasible ones. Without the congruence, the rays are proportional to (1,0,0), (7,3,3), (543,232,192), (45,8,16), (43,0,8), (201,28,12). The least positive integral multipliers making all 24 orbit multiplicities integral are respectively 60, 12, 3, 3, 6, 12. The section order can be restored by any exact orientation test; the five edges not incident to the ray at (0,0) follow the upper and lower hull between it and the extreme slopes.

The correct cyclic order is given below. Triangulate from (60,0,0). Inside any cone, a nonray indecomposable lies in its half-open fundamental parallelepiped: if a coefficient on a primitive ray is ≥1, subtract that ray, leaving a nonzero feasible lattice point. Thus a cutoff above the maximum sum of heights in the fan is complete, including the rays.

## Exact census

The correct cyclic order, starting at ray (60,0,0), is
```
(60,0,0), (2412,336,144), (1629,696,576),
(84,36,36), (135,24,48), (258,0,48).
```
The fan from (60,0,0) has maximum height sum 4101. A conservative cutoff of 4200 is therefore sufficient. The following replay checks the Hilbert basis at that conservative cutoff, without relying on numerical optimization.

```js
// F is the full list of [a,b,c] in the linked 24-orbit parameterization.
const sol=[],set=new Set;
for(let d=1;d<=4200;d++)for(let u=4*d%12;u<=2*d;u+=12)
for(let v=(17*u+296*d)%480;v<=2*d;v+=480)
 if(F.every(([a,b,c])=>a*d+b*u+c*v>=0)){const q=[d,u,v];sol.push(q);set.add(q.join());}
const H=[];
for(const q of sol)if(!H.some(p=>p[0]<q[0]&&set.has(q.map((x,i)=>x-p[i]).join())))H.push(q);
if(JSON.stringify(H)!==JSON.stringify([[16,4,4],[60,0,0],[84,36,36],[131,8,32],[135,24,48],[159,0,24],[258,0,48],[305,56,32],[309,72,48],[313,88,64],[317,44,20],[317,104,80],[321,120,96],[325,136,112],[393,168,144],[606,96,48],[618,84,36],[702,300,252],[907,136,64],[1011,432,360],[1208,176,80],[1320,564,468],[1509,216,96],[1629,696,576],[1810,256,112],[2111,296,128],[2412,336,144]]))throw Error("Hilbert basis");
```
The induction behind the final test is elementary: if a bank is decomposable then one summand contains an indecomposable bank of strictly lower scale, so subtracting one of the already found primitive banks must succeed. This result classifies the banks on the named carrier, not banks with arbitrary permutation support.
