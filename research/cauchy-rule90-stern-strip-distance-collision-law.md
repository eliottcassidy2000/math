# Exact collision laws for the Rule 90 Stern strip

Compare [Littlewood's Rule 150 report-address collision spectrum](https://github.com/eliottcassidy2000/math/blob/7a1bb0b1bda26bc0a03c32eb9c1b28965faf9f25/research/littlewood-rule150-report-address-collision-spectrum.md) with [the joint Rule 90 strip law](https://github.com/eliottcassidy2000/math/blob/e8c6efd438d35064170ffae810ace0f0543245d7/research/rule90-dyadic-strip-joint-sierpinski-measure.md). Draw two independent live cells uniformly in the dyadic strip of radius W=2^k of the public Rule 90 singleton, in one shell of lower endpoint P>W. The absolute-distance collision and time collision are **different**:

    Pr(same absolute distance) = 2 (A_k+1)/(3^k+1)^2,
    Pr(same time)              = (5^k+3)/(3^k+1)^2,

where A_0=1, A_1=3, and A_(k+2)=5 A_(k+1)−2 A_k. In particular their respective decay exponents per binary digit are log₂(18/(5+√17)) and log₂(9/5). The first is strictly larger; for k≥3 the finite distance collision is also smaller. These are exact projected finite-address collisions, not a claim about another automaton's center.

## Proof

Write the Stern pairs on a dyadic row as (x,y)=(a(n),a(n+1)), for 0≤n<W. Each gives the two next-row pairs (x,x+y), (x+y,y). With A_k=Σ(x²+y²) and B_k=Σxy, pair subdivision gives

    A_(k+1)=3A_k+4B_k, B_(k+1)=A_k+2B_k.

The characteristic polynomial is z²−5z+2. The endpoint a(W)=1 makes Σ_{d=1}^W a(d)²=(A_k+1)/2. Absolute-distance weights are 2a(d), normalized by 3^k+1. The time weights are 2^popcount(j)+1_{j=0}, whose squares sum to 5^k+3. For k=2, A_k=13 and 2(A_k+1)=28=5^k+3, so the strict finite comparison actually starts at k=3. It persists: B_k≤A_k/2 yields 2A_(k+1)+2≤5(2A_k+2)−8. The margin (5^k+3)−(2A_k+2) is 8 at k=3 and its next value is at least five times the old margin minus four.

More generally every integer moment r≥1 has a finite exact transfer: pull the homogeneous polynomial x^r+y^r back by the two pair maps and sum their pullbacks. Iteration followed by evaluation at (0,1) gives 2Σ a(d)^r−1. Time moments instead follow the binomial formula: Σ_j (2^popcount(j)+1_{j=0})^r=(1+2^r)^k+2^r−1. This provides the analogue of the renewal partition sums for integer orders without treating distinct words as live cells.

## Replay

```js
let W=1, A=1n,B=0n, S=[0n,1n];
for(let k=0;k<=16;k++){
 let c=0n,d=0n;
 for(let i=0;i<W;i++){c+=S[i]**2n+S[i+1]**2n; d+=S[i]*S[i+1];}
 if(c!==A||d!==B)throw Error(k);
 const R=Array(2*W+1);for(let i=0;i<W;i++){R[2*i]=S[i];R[2*i+1]=S[i]+S[i+1];}R[2*W]=1n;
 S=R; W*=2; [A,B]=[3n*A+4n*B,A+2n*B];
}
```
