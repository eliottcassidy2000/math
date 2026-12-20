# Leading-wall bounds from sibling tolls, not orange area

The two-staircase diagram separates large values geometrically but does not say which ones block propagation. Use the normalized half-gap triangle A(t,j)=Delta_abs^t h_j, h_j=(p_(j+2)−p_(j+1))/2 with p_0=2, so h_0=(5−3)/2. The original leading-one assertion is equivalent to A(t,0)≤1 at every depth: the entry directly to the right of the leading column in the original triangle is 2A(t,0), one row later. As long as the leading entry is 1, the next is |1−2A(t,0)|.

For each parent choose the edge to a child that has it as a parent, and charge the value of the *other* parent as the edge toll. The exact identity

    |a−b| = max(a−b,b−a)

means a target value is the maximum over all paths from the starting row of starting value minus sibling tolls. The winning path always follows a larger parent when read backward. A proven lower bound L(t,j) for each sibling therefore yields an upper bound on the target by the same max-plus recursion, replacing the edge toll by L. This is a path score, not total staircase area. A remote high value cannot propagate along a path whose required siblings already spend its starting budget.

## Finite certificate and the first orange-only obstruction

Use parity at the wall itself, never its magnitudes; away from the wall use the k-bin bound

    L_k(A) = (A mod 2) + 2 min(k, floor(A/2)).

Parity is the Rule 90 read. The k=1 choice additionally supplies only the orange flag A≥2. At k=2 and k=3 the extra reads simply ask at thresholds 4 and 6. Keep the initial half-gaps exact. On all 4,501 wall depths 0–4500 of the actual prime-gap prefix, the number of certified depths at k=0,1,2,3 was respectively 12, 1,808, 3,792, and **4,501**. The first unresolved orange-only depth is 508; threshold 4 first leaves a gap at 2339. The strongest tested run only used off-wall threshold flags and wall parity, not wall heights, in its certificates. The flags were computed from the finite actual prime data; there is no corresponding all-height flag bound here.

At depth 508 the k=1 bound is 2, while the actual value is zero. There are exactly 5,720 maximum-score paths. Among all sibling positions on these paths, exactly **one** off-wall position with an uncredited height remains: (depth 3, column 257), whose value is 6 and whose orange/parity toll was 2. Every one of the 5,720 paths pays that sibling. Restoring only the threshold-4 bit *at that named position* drops the bound to zero. This is a concrete reason to distinguish two orange cells with different integer heights. Knowing the orange flag there or increasing the area of a cover does not supply the missing toll.

The maximum-path count uses forward best scores U and number of ways to attain them, and backward best continuation V and its number of ways. An edge p→c with sibling s lies on a maximizing path iff U(p)−L(s)+V(c)=U(target). The product of the two counts gives the number of maximizing paths through that edge. A single cell can label two edges but a path uses only one edge at that depth, so its two edge counts can be added. At depth 508 all path scores are even (the lower tolls preserve parity), so cutting all score-2 paths really makes the upper bound zero, not just one.

The direct next test is to bound, by actual prime adjacency or other independent information, how much unpaid sibling toll remains on maximum paths after the orange cover is imposed. A finite run or an ensemble of admissible prime candidates does not supply that step.

## Compact replay of the four certification totals

```js
const n=4500,M=55000,z=new Uint8Array(M),P=[];
for(let j=2;j<M;j++)if(!z[j]){
 P.push(j);if(j*j<M)for(let i=j*j;i<M;i+=j)z[i]=1;
}
const seed=P.slice(2,n+3).map((q,j)=>(q-P[j+1])/2),A=Int32Array.from(seed);
const U=[0,1,2,3].map(()=>Int32Array.from(seed)),cnt=[0,0,0,0];
for(let t=0;t<seed.length;t++){
 for(let k=0;k<4;k++)cnt[k]+=U[k][0]<=1;
 for(let j=0;j+1<seed.length-t;j++){
  let a=A[j],b=A[j+1],p=a&1,q=b&1;
  for(let k=0;k<4;k++){
   let u=U[k];
   u[j]=Math.max(u[j]-q-2*Math.min(b>>1,k),u[j+1]-p-(j?2*Math.min(a>>1,k):0));
  }
  A[j]=Math.abs(a-b);
 }
}
if(cnt.join()!=="12,1808,3792,4501")throw Error(cnt);
```

## Longer one-hop calibration

The same computation, with enough starting gaps for depths 0–16000, gives:

| k | Certified depths | First unresolved | Largest wall envelope |
|---:|---:|---:|---:|
|2|11390|2339|7|
|3|15053|7333|5|
|4|15911|14913|3|
|5|16001|none|1|

Thus the 2/4/6 palette does **not** give a uniform one-hop certificate, even though it closes every wall read through depth 4500. At depth 7333 it gives 2 with actual value zero. Again the optimal-path DAG has just one omitted-height sibling, this time at (depth 1, column 3729) with value 12; every optimal path crosses it, and a single verified threshold-8 read there repairs that wall test. The first earlier repair at (3,257) only needs the five actual primes 1637,1657,1663,1667,1669: their half-gaps (10,3,2,1) fold to (7,1,1), then (6,0), then 6. This shows how a missing toll can be verified by a tiny marked prime pattern rather than additional area.

This is the one-hop calibration. The [two-hop envelope](https://github.com/eliottcassidy2000/math/blob/8664305fedef03e3e84a1780548627c701861089/research/cauchy-gilbreath-two-hop-envelope-prime-wall-20000.md) uses the additional reverse-triangle inequality and has a different certification range.
