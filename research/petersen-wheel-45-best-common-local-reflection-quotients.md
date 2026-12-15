# How many of the 45 coordinates can keep both local reflections?

The [single joint reflection](gilbreath-width45-oriented-switch-minimum-integral-index.md) has a full rational match and minimum integral index four. The [two-reflection census](petersen45-two-reflection-sector-classification.md) shows that the local signs cannot be matched in full. Here we ask for the exact maximum common rank, **with or without keeping the already-matched joint sign**, for both optimal width-45 bottlenecks.

Order the character multiplicities by (++,+−,−+,−−). On L_p⊗L_q, local antipodal reflection on L_p has one negative line and (p−3)/2 regular pairs. Thus the two wheel profiles are
```
{7,11}: (8,10,12,15)     traces (−9,−5,+1)
{5,17}: (7,8,14,16)     traces (−15,−3,+1).
```
Represent the two local reflections by two commuting independent relabeling involutions g,h∈S₆ on the *oriented* nine-clock switch chain space. Optionally allow scalar signs a,b∈{+1,−1} on those two generators; the product then uses sign ab. These are the exact best common ranks:
 
| bottleneck | actual relabelings | allow scalar twists | actual relabelings, joint trace +1 | twists, joint trace +1 |
|---|---:|---:|---:|---:|
| {7,11} | 42 | 44 | 42 | 43 |
| {5,17} | 39 | 42 | 39 | 42 |

In particular, the best rank-44 match on {7,11} **cannot retain the old full joint-sign profile**. If the joint trace is required to stay +1, at least two directions are lost. On the other optimal bottleneck even with twists at least three are lost. These are rank bounds on equivariant linear maps; they are not denominators or primary critical groups.

For traces (t_g,t_h,t_gh), the character of sign pair (s,t) has dimension (45+s t_g+t t_h+st t_gh)/4. Any equivariant map respects these simultaneous eigenspaces; the largest possible rank for that pair is the sum of the four coordinatewise minima with the wheel dimensions. Conversely arbitrary maps of that rank on each eigenspace produce equality over Q, and clearing denominators yields an integral map of the same rank. The needed signed chain traces of a relabeling with one, two or three disjoint transpositions are 9,1,−3, respectively: count fixed unoriented edges positively when both ends are fixed, negatively when the ends exchange. This is the trace calculation in the [integral width note](gilbreath-width45-integral-smith-petersen-rail-obstructions.md).

For example the 44-coordinate match has twisted traces (−9,−3,−1): take g=(5 6), h=(1 2)(3 4)(5 6), with signs (−,+). Keeping joint +1 can use the pair g=(5 6), h=(3 4) with signs (−,−), traces (−9,−9,+1). This attains 43 at {7,11} and 42 at {5,17}. All optimality bounds follow from the finite six-label enumeration:

```js
function perm(xs){
 return xs.length===0?[[]]:xs.flatMap(x=>perm(xs.filter(y=>x!==y)).map(r=>[x,...r]));
}
const I=perm([0,1,2,3,4,5]).filter(p=>p.join("")!=="012345"&&p.every((x,i)=>p[x]===i));
const trace=p=>[45,9,1,-3][p.filter((x,i)=>x!==i).length/2];
const signs=[[1,1],[1,-1],[-1,1],[-1,-1]];
function best(wheel,twist){
 let all=0,joint=0;
 for(const g of I)for(const h of I){
  if(g===h||!g.every((x,i)=>g[h[i]]===h[x]))continue;
  const c=trace(g.map(x=>h[x]));
  for(const [a,b] of twist?signs:[[1,1]]){
   const r=signs.map(([s,t])=>(45+s*a*trace(g)+t*b*trace(h)+s*t*a*b*c)/4);
   const z=r.reduce((v,x,i)=>v+Math.min(x,wheel[i]),0);
   all=Math.max(all,z);if(a*b*c===1)joint=Math.max(joint,z);
  }
 }
 return [all,joint];
}
const got=[...[[8,10,12,15],[7,8,14,16]].flatMap(w=>[best(w,false),best(w,true)])];
if(JSON.stringify(got)!=="[[42,42],[44,43],[39,39],[42,42]]")throw got;
```
