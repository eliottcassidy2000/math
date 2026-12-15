# An exact endpoint count for two fresh rows on the pinned odd rails

Use the [pinned 187+5 construction](https://github.com/eliottcassidy2000/math/blob/484070f37c046728a9558c372d8e03583199016e/research/project11-pinned-27-links-194-fresh-zero-test.md). For a suspect old edge i from a to b in clockwise order, let D count allowed fresh odd arcs departing a, and A count allowed fresh odd arcs arriving at b, in its own rail. Let C_a,C_b count allowed cross pairs from those endpoints. Then the exact number of unordered successful two-probe choices **with both suspect coefficients nonzero** is
```
D A + D C_b + A C_a.
```
Thus the named fixture has no branch that critically depends on one particular pair of fresh probes. The least count is two on the long rail and nine on the short. This says the pair can be replaced if its specific combination is banned, not that a single banned *probe* is always avoidable. The count does not include any successful pair with one zero suspect coefficient.

## Why the endpoint conditions are necessary as well as sufficient

A chord has alternating coefficients on its unique clockwise odd arc, and each rail vertex row alternates on the whole rail except for the break between its two incident edges. Normalize coefficients at i to +1. Two chord rows both containing i cannot also share either immediate neighbor of i: on a shared adjacent edge their signs would agree. Since a fresh chord's arc has length at least three, each arc must contain at least one of the two neighbors of i. Therefore one starts at i and the other ends there. Conversely those two arcs share just i unless they overlap by wrapping around the odd rail; in that additional overlap the two relative signs differ because the rail length is odd. This gives D A.

With a chord and a cross probe, the cross row on the suspect rail has just one sign break. If the chord contained both neighbors, at least one neighbor would agree with it. Thus the chord must start or end at i, and the break of the cross row must occur between i and the sole neighboring edge in the chord. Equivalently its suspect-rail vertex is b for a departing chord and a for an arriving chord. This condition suffices: the break reverses the relative sign over the entire remaining part of the arc. The chord vanishes everywhere on the other rail. This gives D C_b + A C_a.

Two cross probes cannot succeed, by the [odd-rail break test](https://github.com/eliottcassidy2000/math/blob/f15e4ccb77989bc19a98567be2cc4ef562b5c29e/research/project11-pinned-rim-two-rail-fresh-obstruction.md): their normalized rows on the suspect rail can agree only at i only if their respective vertices are its endpoints; the normalization factors then agree, and two full vertex rows on the other rail necessarily have a common nonzero coefficient.

## Replay

Use M,L,S and adj from the pinned construction. Evaluate:
```js
const out=[];
for(const [P,Q] of [[L,S],[S,L]]){
 const cnt=[];
 for(let i=0;i<P.length;i++){
  const n=P.length,j=(i+1)%n,a=P[i],b=P[j];
  const dep=P.filter((x,h)=>{const z=(h-i+n)%n;return z>1&&z%2&&adj(a,x);}).length;
  const arr=P.filter((x,h)=>{const z=(j-h+n)%n;return z>1&&z%2&&adj(x,b);}).length;
  cnt.push(dep*arr+dep*Q.filter(x=>adj(b,x)).length+arr*Q.filter(x=>adj(a,x)).length);
 }
 out.push(Math.min(...cnt));
}
if(out.join()!=="2,9")throw Error(out);
```
This is a column-sweep criterion for the named basis. As in the [fresh bridge obstruction](https://github.com/eliottcassidy2000/math/blob/21446b4a7d4b07132381847a524697ed46116aba/research/project11-barbell-fresh-probe-bridge-obstruction.md), the incidence labels specify which endpoints can physically supply the algebraic row; a count alone does not recover those endpoints.
