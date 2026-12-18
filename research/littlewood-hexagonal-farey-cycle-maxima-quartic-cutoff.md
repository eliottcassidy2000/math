# A maximum-ray certificate excludes all noncentral cycles through norm 10,000,000

The [mod-3 hexagon scaffold](./hexagonal-farey-square-sum-hexagon-cycle-law.md) forces simple cycles to have length 2 mod 4 and found only the central hexagon in its six-cycle search through norm 4,096. This note rules out **every** additional cycle, regardless of length, through norm 10,000,000. The computation uses no enumeration of rays or cycles. It extends the [edge quartic](./cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md) to the question of whether two edges can enter the same lower-norm region from a single ray.

## Two strictly lower neighbors are governed by one two-variable quartic

Take primitive rays modulo sign; let Q(u,v)=u²+uv+v². Attach edges at absolute determinant 1 whose norm sum is a square. Equal adjacent norms A would force 4A²−S²=3, with S the doubled cross term. The factorization forces A=1, whose doubled norm 2 is not a square. Thus any vertex with maximal norm on a cycle has both neighbors strictly below it.

Fix the maximal ray r of norm A. All determinant-one neighbors are represented uniquely by u+n r, n∈ℤ, after orienting the determinant. Their norm equals A(n+S/(2A))²+3/(4A), by the determinant-3 Gram identity. The set of n giving norm below A has length strictly less than two, so contains at most two consecutive integers. If both occur, change one sign to write r=p+q with p and q forming a Farey basis. Write B,C for their norms, ordered B≤C<A by swapping the two parents if needed. Set x=k²=A+B and y=l²=A+C. Eliminating the doubled cross term S=A−B−C in 4BC−S²=3 gives

    5A²−2(x+y)A+(x−y)²+3=0,
    H² = 12 k² l² − 4 k⁴ − 4 l⁴ − 15,
    H = 5A−x−y > 0,
    A = (x+y+H)/5.

Here k,l are positive even and neither is divisible by 3 (primitive norms are odd; Q mod 3 is a square, and a determinant-one pair cannot have both entries on the norm-zero direction). The condition H>0 follows from x+y<4A. Conversely each solution with H>0 and integer A and 0<B≤C<A realizes an actual marked ray with both smaller neighbors, by reducing the positive determinant-3 Gram matrix with diagonal (2B,2C) as in the edge quartic proof. The exact procedure is an analogue of [Gaussian Farey triangle gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/078b33e1862c40fccaf4f055cb854fefd151a270/abstract-concepts/hardy-farey-gaussian-length-triangle-gluing.md), with two specified square-sum cuts replacing independent pair reads.

## Integer replay

For A≤10,000,000 both k,l≤4472. Also l<2k follows from H²>0. The intermediate integers below are within the exact binary64 integer range; the square check is integer multiplication of the rounded candidate root.

```js
const cap=10_000_000, lim=Math.floor(Math.sqrt(2*cap-1));
const squares=[], surviving=[];
for(let k=2;k<=lim;k+=2){
  if(k%3===0)continue;
  const x=k*k;
  for(let l=k;l<=Math.min(lim,2*k);l+=2){
    if(l%3===0)continue;
    const y=l*l, disc=12*x*y-4*x*x-4*y*y-15;
    if(disc<=0)continue;
    const H=Math.round(Math.sqrt(disc));
    if(H*H!==disc)continue;
    squares.push([k,l,H]);
    if((x+y+H)%5!==0)continue;
    const A=(x+y+H)/5,B=x-A,C=y-A;
    if(A<=cap&&0<B&&B<=C&&C<A)surviving.push([A,B,C]);
  }
}
if(JSON.stringify(squares)!=="[[2,2,7],[10,16,71],[2770,4456,3962951]]"||
   JSON.stringify(surviving)!=="[[3,1,1]]")throw Error("replay");
```

The two noncentral square-discriminant rows both fail integrality mod 5 on the required positive branch. Hence every cycle through the cap is supported on norms at most 3. Directly the three norm-1 rays and the three norm-3 rays support exactly the central hexagon; for example take rays of (1,0),(1,1),(0,1),(1,−2),(1,−1),(2,−1) in this order, ignoring simultaneous sign. This does not prove that the quartic has no further positive integral solutions at greater heights.
