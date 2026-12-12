# Six integer pair blocks realize the sharp marked-code distance through p₆

Extends [Hadamard's five-pair p₅ witness](https://github.com/eliottcassidy2000/math/commit/093a4ecc056cf14d2e4b9d5ece715ca545ce02d6). At centers (0,20,40,60,80,100) use these two positive radius lists:

    A = (3,3,9,1,7,1)
    B = (1,7,1,9,3,3).

For each list use both endpoints t_i±radius_i of each pair. All pair sums match, all six internal cuts differ, and ordinary power sums p₁ through p₆ match exactly. The seventh differs by −122624409600 in the unshifted convention. Translating both endpoint lists by a common integer makes them positive and preserves all the equalities and the first unequal moment.

## Fifth difference and the single radius constraint

Write Δ_i=A_i²−B_i² and L_i=A_i²+B_i². Then

    Δ=8(1,−5,10,−10,5,−1),   L=(10,58,82,82,58,10).

Center the t's at 50. The endpoint profiles are reflections of each other, so all even centered moments agree. The first moment agrees by matching the pair centers. The third moment difference is 6Σ t_iΔ_i, zero by the fifth finite difference. The fifth moment difference is

    20Σ t_i³Δ_i + 10Σ t_i Δ_i L_i.

The first sum vanishes by the same difference. In the second, reflection gives equal contributions from the left and right halves, and the left half is proportional to −5L₀+15L₁−10L₂. This is zero because 10+2·82=3·58. Thus the new layer needs only three differences of squares (8,40,80) with this one linear condition on their sums of squares. They are given by (3,1), (7,3), and (9,1), swapping the middle choice for the negative sign. The choice of center spacing 20 keeps both lists strictly increasing; any sufficiently large spacing works for the equalities.

The six-pair case is one active block pattern, not a proof of integer realizability for all patterns through p₆.

## Replay

```js
const T=[0,20,40,60,80,100], R=[3,3,9,1,7,1], S=[1,7,1,9,3,3];
const P=a=>a.flatMap((d,i)=>[T[i]-d,T[i]+d]);
const A=P(R), B=P(S);
const power=(a,j)=>a.reduce((z,x)=>z+BigInt(x)**BigInt(j),0n);
for(const a of [A,B]) if(a.some((x,i)=>i>0&&x<=a[i-1])) throw Error("order");
for(let j=1;j<=6;j++) if(power(A,j)!==power(B,j)) throw Error("moment");
if(power(A,7)-power(B,7)!==-122624409600n) throw Error("seventh");
let x=0,y=0;
for(let i=0;i<A.length;i++){x+=A[i];y+=B[i]; if((x===y)!==(i%2===1))throw Error("cut");}
```
