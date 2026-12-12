# Integer mixed-code supports through p4, and a five-pair realization through p5

This extends [Littlewood's integer minimum-support theorem through p3](https://github.com/eliottcassidy2000/math/commit/69af29673035f7b048e259db4057da1f074a8b93). When the retained moment coordinates are precisely p₂,p₃,p₄, **every prescribed minimum disagreement support is realizable by two strictly increasing positive integer part profiles**. Retaining through p₅, the same is achieved when each active block is a pair.

Retained cuts and the total impose block sums. In the p₄ case four internal cuts are not retained, so the nonsingleton block lengths less one form a composition of four. Reversal and negation identify patterns up to reversal. These are the six required witnesses before making the entries positive:

| Active block lengths | A | B |
|---|---|---|
| 5 | 0,4,8,16,17 | 1,2,10,14,18 |
| 4,2 | 0,4,8,15 / 16,17 | 1,2,10,14 / 15,18 |
| 3,3 | 0,5,6 / 7,13,14 | 1,2,8 / 9,10,15 |
| 3,2,2 | 0,5,6 / 7,12 / 13,14 | 1,2,8 / 9,10 / 12,15 |
| 2,3,2 | 0,3 / 4,8,15 / 16,17 | 1,2 / 3,10,14 / 15,18 |
| 2,2,2,2 | -3,3 / 19,21 / 36,44 / 58,62 | -2,2 / 16,24 / 39,41 / 57,63 |

The quintuple is a reflection about 9: its centered list (−9,−5,−1,7,8) has sum and cube sum zero. The two-triple row is a reflection about 15/2: the doubled centered list (−15,−5,−3,−1,11,13) has the same two vanishings. Reflection preserves even powers in centered coordinates, yielding all powers through four after undoing the centering. The (4,2) row adds a common 15 to the quintuple; the (2,3,2) row adds a common 3 and 15 to it; the (3,2,2) row adds a common 12 to the two-triple seed. These insertions preserve the moments but redistribute cut budgets because their ranks differ between profiles.

The four-pair row realizes the cubic filter (1,−3,3,−1) as literal squared-radius changes Δ=5(1,−3,3,−1) on equally spaced centers t=0,20,40,60. Hence ΣΔ t^j=0 for j=0,1,2. Write L for the sum of the two squared radii at each center. A pair contributes differences 2Δ, 6tΔ, and 2Δ(6t²+L) to p₂,p₃,p₄. The L list is reflection-even while Δ is reflection-odd, so ΣΔL also vanishes.

Reflect to get reversed block shapes, then dilate and pad with the same singleton parts in the desired gaps. Finally translate both full profiles by the same large integer. The shared initial moment segment makes translation harmless, and large translations give arbitrarily large orders and edge densities above Mantel. The [mixed-code uniqueness theorem](https://github.com/eliottcassidy2000/math/commit/78cc5caca11a7c682e23895607132a23abf45ee3) forbids agreement at even one more report, so the disagreement supports are exact.

## Five pairs through p₅

Use centers (0,20,40,60,80), and radii (3,2,7,2,3) versus (1,6,1,6,1).
```
Δ=8(1,−4,6,−4,1),      L=(10,40,50,40,10).
```
The fourth finite difference annihilates center powers up to three. Also ΣΔL=0 by 10−4·40+3·50=0, and ΣtΔL=0 by symmetry. The p₅ difference is Σ2Δ(10t³+5tL), so it vanishes. The next moment differs by 898611840. No assertion is made here about the other active shapes through p₅.

## Exact replay

```js
const cases=[[[[0,4,8,16,17]],[[1,2,10,14,18]]],[[[0,4,8,15],[16,17]],[[1,2,10,14],[15,18]]],[[[0,5,6],[7,13,14]],[[1,2,8],[9,10,15]]],[[[0,5,6],[7,12],[13,14]],[[1,2,8],[9,10],[12,15]]],[[[0,3],[4,8,15],[16,17]],[[1,2],[3,10,14],[15,18]]],[[[-3,3],[19,21],[36,44],[58,62]],[[-2,2],[16,24],[39,41],[57,63]]]];
const C=[0,20,40,60,80],R=[3,2,7,2,3],S=[1,6,1,6,1];
const pair=(r)=>C.map((c,i)=>[c-r[i],c+r[i]]);
cases.push([pair(R),pair(S)]);
const P=(a,j)=>a.reduce((s,x)=>s+BigInt(x)**BigInt(j),0n);
for(const [i,[a,b]] of cases.entries()){
 const d=i<6?4:5, A=a.flat(),B=b.flat();
 if(!a.every((z,i)=>P(z,1)===P(b[i],1)))throw Error("cut");
 if(A.length-a.length!==d||[A,B].some(v=>v.some((t,i)=>i&&v[i-1]>=t)))throw Error("structure");
 for(let j=1;j<=d;j++)if(P(A,j)!==P(B,j))throw Error("moment");
 if(P(A,d+1)===P(B,d+1))throw Error("separation");
 if(i===6&&P(A,6)-P(B,6)!==898611840n)throw Error("p6");
}
```
