# Exact screened gap = the largest projected conformal lattice atom

[Kaczynski's short-gap bound](https://github.com/eliottcassidy2000/math/blob/2154b32242c943da295a67ade0e4c059ef76d63d/research/gilbreath-screened-apex-short-gap-without-phase-modulus.md) uses primitive strides instead of [the universal phase LCM](https://github.com/eliottcassidy2000/math/blob/462d9993d95648f2a5affd39fe1b0157b225ebbd/research/shannon-gilbreath-screened-cone-exact-primitive-ray-phase-modulus.md). There is an exact worst-gap parameter between those two descriptions. It also identifies a type of legal move that is not a primitive ray.

Fix a full-dimensional sign chamber of the nonnegative Gilbreath stencil. Normalize the common box step to one and let N contain the input coordinates and every named cell's signed linear row, including the apex row c. A vector h is an **atom** if it is a nonzero integer vector and no nonzero proper integer part v satisfies
```
min(0,Nh) ≤ Nv ≤ max(0,Nh)       coordinatewise.
```
Equivalently it cannot be split into two nonzero lattice moves that are monotone in every named reading between the endpoints. This is a finite set (the conformal or Graver basis of this row embedding): fix the sign choices of Nh, then its absolute coordinate vector is a minimal nonzero integer element in the product order. Such minimal sets are finite by Dickson's lemma, and the input coordinates make the image injective. Let H be the largest positive c·h among these atoms, or zero if none.

**Exact equality.** Over all screened boxes in this chamber, the worst gap between consecutive attained heights is H in normalized units, not just at most H. For upper bounding, decompose the difference of two points into conformal atoms, by repeatedly refining any non-atomic increment. The sum of the absolute named coordinates strictly decreases on each proper split, so this terminates. Every prefix of the resulting walk stays between the two endpoint readings in every named row; hence it satisfies all screens. Including c means the height increases monotonically. A consecutive attained-height gap therefore cannot exceed the largest atomic step.

For sharpness, take an atom h achieving H and choose an integer base point x so deep in the strict chamber that both x and x+h are inside (scale an integral strict interior point). For every cell row, screen it to the interval between its readings at x and x+h. Every feasible lattice point would yield a conformal part of h, so the only feasible points are the two marked endpoints. This realizes exactly H. For required common step M, scale the whole fixture by M; the gap is MH. This sharpness is for freely prescribed named screens; it does not say real prime gaps realize the extremal boxes.

## Refine the dimension bound

For a particular gap h, let k=n−rank of the rows whose readings agree at the endpoints. Carathéodory for its sign cone uses at most k rays. If the normalized gap exceeds the largest projected primitive stride S in that cone, no positively projected ray in a conic expansion can have integer part ≥1: using one copy would give an intermediate feasible height. Thus the entire height change is strictly less than kS, even if there are many zero-projection ray copies. Consequently the gap is at most max(S,kS−1) for integer normalized bounds, and equals at most S on a rank-one face. This refines the ambient (d+1)S bound where named screens pin a face. It does not claim H>S in the actual Gilbreath stencils.

## An actual stencil where a primitive-only walk misses the gap

Use the positive forward sign chamber at depth three and the input boxes
```
{20}, [39,40], [78,80], [159,160].
```
Pin the left second-row value to 20 and the right one to [40,42]. The only apex heights are 20 and 22, with endpoints (20,40,80,160) and (20,39,78,159). Their difference h=(0,−1,−2,−1) is an atom but **not** an extreme ray of its sign cone: the only independent zero rows are the first input and the first second-row reading. One can perturb the last coordinate in both directions by a small real amount without changing any nonzero sign. The two natural integer parts (0,0,0,−1) and (0,−1,−2,0) each violate the named right screen, landing at 39 and 43. Thus real-cone generators alone are not a complete discrete movement record even in a small staircase.

```js
const base=[20,40,80,160],h=[0,-1,-2,-1];
function rows(a){let out=[a];while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));out.push(a)}return out}
let got=[];
for(let u=0;u<=1;u++)for(let v=0;v<=2;v++)for(let w=0;w<=1;w++){
 const x=[20,40-u,80-v,160-w],r=rows(x);
 if(r[2][0]===20&&r[2][1]>=40&&r[2][1]<=42)got.push(r[3][0]);
}
if(got.sort((a,b)=>a-b).join()!=="20,22")throw Error(got);
const q=[0,0,0,-1],p=[0,-1,-2,0],out=x=>rows(base.map((a,i)=>a+x[i]));
if(out(q)[2][0]!==20||out(p)[2][0]!==20||out(q)[2][1]!==39||out(p)[2][1]!==43||h.some((a,i)=>a!==p[i]+q[i]))throw Error("rays");

```
