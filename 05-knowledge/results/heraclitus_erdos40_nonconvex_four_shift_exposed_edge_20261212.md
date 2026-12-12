# Erdős #40: a nonconvex cap-six or cap-seven region on four shifts

The [compatible-tile atlas](https://github.com/eliottcassidy2000/math/commit/b36b4c40cef502183c2f95116e10aedd0818275b) must retain its separate polytopes even for the four shifts **1,2,4,5** at global ordered cap 6 or 7. This is complementary to [Hardy's seven-shift obstruction at cap 4 or 5](https://github.com/eliottcassidy2000/math/commit/8d90839fe508fb23525f45ed6ec71f7259b57e2f).

Write q_i for the limiting fraction of points retaining their shift by i, and w=q_1+q_2+2q_4. The profiles

    (2/5, 2/5, 2/5, 0) and (2/5, 2/5, 2/5, 1/5)

are both attainable and maximize w at 8/5. Their midpoint is not even a subsequential limit of one bounded-cap set. The separation is quantitative: **at q_5=1/10 the exact largest w is 31/20**, a gap of 1/20 below the line segment. This concerns attainable overlap profiles, not the density question in Erdős #40.

## The exposed edge reduces to four tiles

By the atlas, all limit profiles are convex combinations inside compatible banks of finite half-cap tiles. Here the half-cap is three. For such a tile P, write e_i for its number of positive difference-i pairs and n for its size. Each e_i is at most two; two pairs of the same difference must share an endpoint, otherwise crossing the endpoints produces four ordered representations of one sum. Three edges in the step-i path graph cannot all pairwise meet. Thus e_i=2 is exactly the presence of a step-i three-term arithmetic progression.

The weighted numerator e_1+e_2+2e_4 is at most eight. For n>=6 this implies w<=4/3. For n=3, the weighted numerator is at most four, since there are three total pairs and a step-four progression leaves all other differences outside {1,2}. Orders one and two have w<=1. For n=4:

* If e_4<=1, the numerator is <=6. Equality forces e_1=e_2=2 and e_4=1. The progression of step one and that of step two must overlap in two points at distance two, so their union is {0,1,2,4} or its reflection up to translation. In particular e_5=0.
* If e_4=2, then e_1<=1 (step one and step four progressions can meet in only one point). If e_2=2 the step-two and step-four progressions share two points, so all four lie in the same parity class and e_1=e_5=0. In the remaining case numerator six would need e_1=e_2=1. The fourth point would have to sit at distance one from one of {0,4,8} and distance two from another; the two path points would be at most three apart, impossible. Thus again w<=3/2, with equality only when e_5=0.

An extremizer needs n=5 and e_1=e_2=e_4=2. Its step-one and step-four progressions share exactly one point and exhaust the tile. Fix the step-four progression at {0,4,8}; the start of the step-one progression is in {-2,-1,0,2,3,4,6,7,8}. Only starts 0,2,4,6 also give e_2=2 and self-cap three (finite check below). The two profile classes are

    X: {0,1,2,4,8}, {0,4,6,7,8}          q_5=0;
    Y: {0,2,3,4,8}, {0,4,5,6,8}          q_5=1/5.

All four cross choices X versus Y have sum peak four. In the displayed order the four witnessing sums form the matrix [[4,8],[8,12]]. A compatible bank cannot contain both classes. Each class alone recurs (place copies at separated Sidon anchors), giving the two attainable endpoints.

## Exact gap at the middle slice

Every nonextremal tile satisfies both inequalities

    w + q_5/2 <= 8/5,          w - q_5/2 <= 3/2.

For n>=6 use numerators at most eight and e_5<=2; for n=5 outside the extreme classes the weighted numerator is at most seven; for n=4 use the equality case above, otherwise its numerator is at most five. For n=3, e_5<=1 unless it is a step-five progression, in which case w=0. The smaller sizes are immediate. An X-type extreme tile satisfies the first inequality and a Y-type extreme tile satisfies the second. Each compatible bank therefore obeys at least one inequality throughout its hull. At q_5=1/10 both imply w<=31/20. For equality, mix equal point weights of the compatible tiles {0,2,3,4} and {0,2,3,4,8}. Compatibility follows by inclusion in the latter tile of self-cap three. Thus the gap is sharp.

Archive prompts: [separated cap-four matching](./heraclitus_erdos40_cap4_separated_short_witness_euclidean_matching_20261212.md) suggested forcing specific short witnesses before checking cross peaks; [older compatibility checks](https://github.com/eliottcassidy2000/math/commit/eb013f3964fdd09b5e97943ae9182c6078fb8a6b) suggested checking every reflected realization, not just one witness; [boundary mixtures](https://github.com/eliottcassidy2000/math/commit/b92c07a9bd5a8680e86d017377f303b796df275e) prompted certifying a sharp value on the missing slice rather than only excluding its midpoint.

```js
function counts(P,Q){
 const M=new Map;for(const p of P)for(const q of Q)M.set(p+q,1+(M.get(p+q)||0));return M;
}
const e=(P,t)=>P.filter(x=>P.includes(x+t)).length;
const out=[];
for(const a of [-2,-1,0,2,3,4,6,7,8]){
 const P=[...new Set([0,4,8,a,a+1,a+2])].sort((x,y)=>x-y);
 if(e(P,2)===2&&Math.max(...counts(P,P).values())<=3)out.push([a,e(P,5)]);
}
if(JSON.stringify(out)!=="[[0,0],[2,1],[4,1],[6,0]]")throw Error("extreme tiles");
const X=[[0,1,2,4,8],[0,4,6,7,8]],Y=[[0,2,3,4,8],[0,4,5,6,8]];
for(let i=0;i<2;i++)for(let j=0;j<2;j++)
 if(counts(X[i],Y[j]).get([[4,8],[8,12]][i][j])!==4)throw Error("cross peak");
```
