# Randomized Gilbreath handoffs beat the deterministic exponent

In the fair-parity cap-two iid fold, fix divided-bit bias 0<q<1, q≠1/2. An ε handoff at a known cut assigns each attainable history a mixture of D common whole-future laws, uniformly within TV ε. The state may be chosen from the whole history at the cut. It does not have to update online or generate the entire unconditioned process.

**Result.** Let c=|1−2q|, b=2√c/(1+c), K=1+b and V=1+b². Uniformly in the cut,
```
 D = O_q((1+log(1/ε))^4 ε^(−α)),
 α = max{ 2/(3−log₂ V), 1/(2−log₂ K) } < 1.
```
At q=1/4, α<0.961. Together with the [Wyner lower bound](https://github.com/eliottcassidy2000/math/commit/33dd8733cf57bcc8e9de558085e97a7f566cfd4d), the current exponent interval at q=1/4 is approximately [0.610,0.961]. This gives a genuine randomized improvement over the Θ(1/ε) deterministic known-cut bound, not a matching rate.

## 1. Uniform finite channel synthesis by relative moments

Write p=min(q,1−q); complementing output bits handles q>1/2. Generate one uniform hidden bit U, then independently flip each copy with probability a=(1−√c)/2 to make X and Y. Their joint target law Q is a fair input through a BSC(p): 2a(1−a)=p. This is the binary split in [Wyner's common-information paper](https://doi.org/10.1109/TIT.1975.1055346). We use a finite relative-error estimate rather than only a vanishing-error synthesis theorem.

For each fixed x,y, the likelihood ratio R(U)=P(X=x,Y=y|U)/Q(x,y) has mean 1. If x≠y, R is identically 1. If x=y, it takes values 1+b and 1−b equally. Thus its maximum is K and second moment at most V. For j independent coordinates the ratios multiply, giving mean 1, maximum K^j and second moment ≤V^j.

Sample M uniform words U of length j. Average the M product laws of (X,Y) given those samples. Apply the bounded-variable Bernstein inequality at each atom with variance ≤V^j and centered upper absolute bound ≤K^j. A union bound over 4^j atom ratios gives one fixed bank with simultaneous relative error δ, for
```
 M ≤ O((j+1)(V^j δ^(−2) + K^j δ^(−1))) .
```
Take δ≤1/8. The mixture marginal at x is also within relative error δ, so its posterior selects the codeword with x-dependent weights and gives the correct conditional Y-law within TV ≤δ/(1−δ). Every resulting forecast component is simply the product law of Y given a codeword. This conditioning spends no new bank states and gives uniform, not merely average, control over x. The competing exact bank uses 2^j states.

## 2. Spend different accuracies at different gate lifetimes

At any fixed cut the [decoded live handoff](https://github.com/eliottcassidy2000/math/commit/1ab99d0cf03485bb18eaee25c9085c419e9a335f) before its first odd input is a shifted iid BSC word in known invertible coordinates, with a past-dependent input word. If J is the number of future even readings before the first odd input, P(J=j)=2^(−j−1). On that stratum, synthesize the j-word by its own bank, map it back via the known triangular transform, append the first 1 and independent fair bits. A component is labeled by (j, codeword). The history chooses its posterior mixture inside each j, and the j weights are the true geometric ones. Already-dead histories take one exact fair component.

Choose L=ceil(log₂(4/ε)), abandon J≥L (mass ≤ε/4), and use δ_j=min(1/8, ε·2^j/[8(L+1)]) at every earlier stratum. Weighted TV adds because the strata are disjoint. The summed error is less than ε; the j=0 term can be kept exact. For small ε, ε2^j≤4 for j<L, so the sum of bank sizes is bounded by a polynomial in L times
```
sum_{j<L} min(2^j, ε^(−2)·(V/4)^j + ε^(−1)·(K/2)^j).
```
Use min(A,B+C)≤min(A,B)+min(A,C). The increasing line 2^j crosses each decreasing term once. Their crossing heights are ε^(−2/(3−log₂V)) and ε^(−1/(2−log₂K)), respectively. This gives the stated bound and beats exponent one since K,V<2. The stage construction is what lets a high-index row spend larger conditional error. A uniform δ at every lifetime would not yield this improvement.

## Archive dictionary and checks

The [March tournament successive-refinement experiment](https://github.com/eliottcassidy2000/math/blob/f00109a389253c04976c0db69709ad6f949075e0/04-computation/successive_refinement_tournament.py) decomposes the Hamilton observable by degree and asks where extra bits buy refinement. Here the exact counterpart is not degree variance but the geometric weight of a disjoint first-1 stratum, and the bank is a normalized product mixture rather than a Walsh truncation. The [online deterministic threshold](https://github.com/eliottcassidy2000/math/commit/221cda6704dc444b3ca4ee96242f54ef934be433) is a different task: a handoff with freshly computed weights does not produce an online updater. None of the iid probabilities is assumed on prime cones.

Exact replay checks 20 one-letter ratio cases and 50 tensor moments in rational parameter charts. The existence proof for the sampled bank uses Bernstein; the integer replay checks its constants, not a finite random search.

```js
// Node.js. Integer numerators for the one-site posterior-product likelihood ratios.
let scalar=0, tensors=0;
for(const [a,d] of [[1,3],[1,4],[1,8],[2,7],[17,37]].map(r=>r.map(BigInt))){
 const b=d-a, equal=a*a+b*b, diff=2n*a*b;
 let Ktop=0n;
 for(const x of [0,1])for(const y of [0,1]){
  const den=x===y?equal:diff;
  const n=[0,1].map(u=>2n*(x===u?b:a)*(y===u?b:a));
  if(n[0]+n[1]!==2n*den)throw Error("mean");
  if(n[0]*n[0]+n[1]*n[1]!==2n*(den*den+(x===y?(b*b-a*a)**2n:0n)))throw Error("moment");
  for(const i of n)if(i*equal>2n*b*b*den)throw Error("max");
  if(x===y)Ktop=n[0]>Ktop?n[0]:Ktop;
  scalar++;
 }
 if(Ktop!==2n*b*b)throw Error("sharp maximum");
 for(let j=1;j<=10;j++){
  let total=0n;for(let u=0;u<1<<j;u++){
   let r=1n;for(let i=0;i<j;i++)r*=((u>>i)&1)?2n*a*a:2n*b*b;
   total+=r*r;
  }
  if(total!==(2n*(equal*equal+(b*b-a*a)**2n))**BigInt(j))throw Error("tensor moment");
  tensors++;
 }
}
console.log({scalar,tensors});
```
