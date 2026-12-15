# Exact L1 certificate for every native pair bank, and the distance-three decoder frontier

The [native cycle-bank coarea proof](https://github.com/eliottcassidy2000/math/blob/477740ad6e3736421564c76badf58ab4a94a2c2c/research/project04-native-cycle-bank-optimal-l1-fault-decoder.md) proves full fault radius by an undifferentiated total-weight bound. One can instead compute the exact necessary-and-sufficient criterion for any pair/singleton bank, then settle the distance-three decoder frontier including the [four-name rank penalty](https://github.com/eliottcassidy2000/math/blob/38712c57698c4da5bb3155894cf721006d0dc229/research/project04-native-l1-four-name-unique-optimal-address-obstruction.md).

## Exact amount the faults can remove

For a nonzero ternary signing, let n₁ and n₂ be the numbers of normalized returned addresses whose singleton value or pair sum has absolute weight one and two, and n=n₁+n₂. Let W_j be the sum of its j largest weights, padding with zeros. Exactly
```
W_j = min(j,n)+min(j,n₂).
```
The L1 threshold LP on [0,1]^g uniquely recovers every true binary vector under e lies and s flagged erasures if and only if every nonzero signing satisfies
```
n+n₂ > W_e + W_(e+s).
```
Choose the e largest weights as lies and the s next largest as erasures. This is the exact adversarial cost because a lie pays twice its weight and an erasure once. Sufficiency for all real perturbations follows by integrating common signed magnitude thresholds and then applying the triangle inequality on the retained reports, exactly as in the linked coarea argument. Necessity is direct: realize the offending signing as the difference of two binary profiles, erase the chosen addresses and set each forged report to the competing profile's count. The competitor then has no larger objective than the truth. Every forged count is legal under an actual whole histogram replacement, even in an alphabet containing only two depths.

For a bank with known Hamming distance at least h, requiring **the whole fault radius** 2e+s<h reduces to the single test
```
n ≥ h + min(n₂, h−1−n₂)     for each nonzero signing.
```
Indeed add erasures until 2e+s=h−1. Since n≥h, the charge from faults is h−1+min(e,n₂)+min(h−1−e,n₂). It is maximal at e=floor((h−1)/2), where the latter sum is min(2n₂,h−1). This proves the formula, not merely a sufficient 2h−1 or 2h weight bound. A bad signing is an exact finite failure certificate for the specified decoder, not an impossibility certificate for a nonlinear decoder.

Recovering all named depths remains polynomial on banks satisfying this test: any actual depth appears in at least one honest retained report because the single-name distance is at least h. Sort the distinct depths occurring in the reports, optimize at each threshold and assemble the profiles. There are at most twice as many candidates as addresses. Include the infinity label as the top threshold if the profiles admit it. This concerns reported histogram faults, not coefficient-level errors.

## Distance three: only one exceptional order costs extra rank

At h=3 the only forbidden case in a Hamming-distance-three bank is exactly three visible addresses, with weights (2,1,1). Consequently at the [minimum number of peak-two addresses](https://github.com/eliottcassidy2000/math/blob/32232493c706269b896bcf870bc6fd7d8d7ed504/research/project04-native-distance-three-peak-two-all-orders.md), every order g except 4 has a full-radius L1 bank of minimum total rank 3gd. At g=4 the sharp rank is 13d, not 12d, by the cited four-name result. Here are no hidden cut assumptions for the other orders:

- g=1,2 use the original singleton / single pair plus endpoint singletons banks. At g=2, when the pair has weight two, all four singletons detect as well.
- g=3 use K₃ with all singletons, and g=5 use K_(3,2) with singletons on the three-vertex side. For the latter, any nonempty proper support meeting that side has at least two pair crossings plus a singleton, and a support in the other side has at least three crossings. The full support has all three singletons. Thus at least three unit readings already survive.
- g=6,7,8,9 use the explicit small witnesses below, with no repeated normalized pair or singleton.
- At even g≥10 use the 3-edge-connected cubic graphs with three marked, edge-disjoint triangles from the [native odd-distance construction](https://github.com/eliottcassidy2000/math/blob/9e1f56dfab08ab1be730d05b321436271227f61d/research/project04-odd-native-newton-path-parity-augmentation.md). Proper supports have three unit crossings; full support has only double detections and at least three of them. At odd g≥11 subdivide an edge outside the marked triangles and give the new vertex its singleton. A support splitting the old vertices still has three crossings. If just the new vertex is active it is seen on three unit reads. If all old names but not the new one are active, the three old triangles are retained and give at least three double detections. Full support gets those same triangles and the singleton. These banks therefore meet both the Hamming and L1 budgets.

```js
const T=[
 [6,[0,1],["04","05","12","13","23","25","34","45"]],
 [7,[0],["05","06","13","14","16","23","24","25","36","45"]],
 [8,[0,1],["06","07","15","17","23","24","27","34","36","45","56"]],
 [9,[0],["07","08","16","17","18","24","25","28","34","35","36","47","56"]]
];
for(const [g,S,G0] of T){
 const G=G0.map(e=>[+e[0],+e[1]]);
 const expected={6:10,7:11,8:13,9:14}[g];
 if(S.length+G.length!==expected||new Set(G0).size!==G.length)throw Error('count');
 for(let i=0;i<g;i++)if(+S.includes(i)+G.filter(e=>e.includes(i)).length!==3)throw Error('incidence');
 for(let state=1;state<3**g;state++){
  let z=[],x=state;for(let i=0;i<g;i++,x=Math.floor(x/3))z.push([0,1,-1][x%3]);
  const n=S.filter(i=>z[i]).length+G.filter(([i,j])=>z[i]+z[j]!==0).length;
  const two=G.filter(([i,j])=>Math.abs(z[i]+z[j])===2).length;
  if(n<3||(n===3&&two===1))throw Error([g,z,n,two]);
 }
}
```

The useful translation is that signed weight, visible address count, and decoder radius are three distinct layers. A projected Hamming optimum cannot by itself certify the convex decoder; the ordered top-weight calculation is the missing exact test.
