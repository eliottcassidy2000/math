# Weighted code balls cut the nullity coefficient below one quarter

[The small-shortening circuit packing](https://github.com/eliottcassidy2000/abstract-structures/blob/b0459dad22013cdd9a3cca75b2f78b2e8bcaddf4/research/parity-holder-nullity-half-linear-circuit-packing.md) bounds the low-tilt exponent ratio d/beta by q/2+O(log q) at distinct-type nullity q. A weighted [Elias–Bassalygo](https://www.mathnet.ru/eng/ppi762) argument improves its limiting coefficient to **about 0.24125**. The weighted ball proof is given here, since the named column costs are essential and the ordinary Hamming bound cannot be used by dropping them.

Write T_q for the supremum of d/beta over binary dependency codes with simplified generator of nullity q and positive costs. Let h(y) denote binary entropy. Then

    sup_(0<y<1/2) y(1−h(y))/h(y)
       ≤ liminf_(q→∞) T_q/q ≤ limsup_(q→∞) T_q/q
       ≤ sup_(0<y<1/2) 2y(1−y)(1−h(y))/h(y).

The lower coefficient is approximately 0.12509 and the upper approximately 0.24125; the latter is strictly less than 1/4 by the rational check below. No existence of the limiting coefficient is asserted. The parameters compare the two exponents of a random-model certificate, not arithmetic cancellation.

## A ball for arbitrary weights

In any actual shortening C_S, let n=|S|, j=dim C_S, q'=n−j≤q, and W the sum of the named positive costs on S. Define delta=d/W using the global minimum nonzero word cost; pair distances in C_S are at least delta W. Let the weighted ball of radius tau W consist of cube points whose support cost is at most tau W.

For fixed 0<tau<1/2 and epsilon>0, set t=floor((1−epsilon)tau n). A uniform t-subset has mean cost tW/n≤(1−epsilon)tau W. By Markov at least an epsilon fraction of the binomial(n,t) subsets belong to the weighted ball. This lower bound is completely uniform in the weights.

Conversely if a translate of the ball contains M codewords, translate its center to zero and let p_i be their proportion of ones at coordinate i. The sum of unordered pair distances is M² Σ_i a_i p_i(1−p_i). Since Σ_i a_i p_i≤tau W, concavity gives an upper bound M²W tau(1−tau). Therefore if delta>2tau(1−tau) then M≤delta/[delta−2tau(1−tau)]. Averaging the ball over all translates, its mean occupancy is 2^(−q') times its size. Combining the bounded occupancy and the ball lower bound gives the weighted Elias comparison.

## Uniform asymptotic upper bound

If q'/n→x∈(0,1), pass to a subsequence where delta converges. Its limit is at most 1/2 by averaging all codeword weights. If the limit exceeded 2h^(-1)(x)(1−h^(-1)(x)), choose a fixed tau>h^(-1)(x) for which it still exceeds 2tau(1−tau), and then epsilon small enough that h((1−epsilon)tau)>x. The ball would have exponentially many vertices beyond 2^q', contradicting bounded occupancy. Thus d j/(W q') is asymptotically at most 2y(1−y)(1−h(y))/h(y), for y=h^(-1)(x).

The extreme rates do not hide a larger value. If q'/n→1 the ratio tends to zero since delta≤1. If q'/n→0 and the normalized ratio were bounded below, delta n would be at least a positive multiple of q'. For q' tending to infinity, set t=floor(delta n/8). At least half the t-subsets have cost ≤delta W/4. Translates of this ball contain at most one codeword by the triangle inequality, so binomial(n,t)/2≤2^q'. Since binomial(n,t)≥(n/t)^t, first t/n→0, then q'/t≥log₂(n/t)−1/t→∞, contrary to t bounded below proportionally to q'. Bounded q' gives an O(1) ratio by the elementary circuit packing. Finally maximize over S: d/beta=max_S d dim(C_S)/a(S), and q'≤q. This proves the asserted limsup.

## Lower bound from unweighted codes already simplified

For each fixed x∈(0,1), take q/n→x and a uniform random binary q×n parity-check matrix. For any fixed delta<h^(-1)(x), the first-moment bound over nonzero vectors below weight delta n excludes all such vectors in the kernel with probability tending to one. Independently by another union bound, no nonzero combination of check rows has weight zero, one, or two with probability tending to one, since each such combination is uniform on F₂^n and q<n by a linear margin. This gives full check rank and excludes zero or parallel columns from a kernel generator. With unit costs, d≥delta n−O(1) and the full code gives beta≤n/(n−q). Hence the lower coefficient is at least delta(1−x)/x. Let delta approach h^(-1)(x) and optimize.

## Rational bound of one quarter

It suffices to check h(y)>8y(1−y)/(1+8y(1−y)) on 0<y≤1/2. Below 1/256 use h(y)≥8y. Above 1/4, h(y)≥h(1/4)>3/4 while the rational expression is at most 2/3. On the remaining compact range, the replay lower-bounds h at the left endpoint of each 1/4096 interval via dyadic reduction and the first four positive atanh terms. It upper-bounds the rational expression at the right endpoint. All comparisons are strict. The continuous objective tends to zero at either endpoint, so its supremum is strictly below 1/4.

```js
const Q=4096n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const frac=(a,b=1n)=>{const g=gcd(a,b);return [a/g,b/g];};
const add=([a,b],[c,d])=>frac(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>frac(a*c,b*d);
function negLog2Lower(n) {
  let k=0n,m=n;
  while(2n*m<=Q){m*=2n;k++;}
  const num=Q-m,den=Q+m;
  let s=[0n,1n];
  for(let j=1n;j<=7n;j+=2n)s=add(s,frac(num**j,j*den**j));
  return add(frac(k),mul(frac(1000n,347n),s));
}
for(let a=Q/256n;a<Q/4n;a++){
  const [u,v]=add(mul(frac(a,Q),negLog2Lower(a)),mul(frac(Q-a,Q),negLog2Lower(Q-a)));
  const b=a+1n,R=8n*b*(Q-b);
  if(u*(Q*Q+R)<=v*R)throw Error(String(a));
}
console.log(Number(Q/4n-Q/256n));
```

## Archive bridges

- [Weighted six-runner finite horn](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/01-canon/theorems/THM-1121-r6-finite-horn-universal-weighted-atlas.md) uses a genuine weighted capacity constraint rather than counting all points equally. The ball estimate here also preserves unequal weights via an exact subset mean before passing to a count.
- [The rigid Mondrian certificate](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/research/mondrian-24-contact-rigidity-affine-ratios-and-the-eta-square-bridge.md) separates an affine comparison from verifying actual overlaps. Here the one-ball geometry, not its normalized weight alone, controls how many codeword translates can overlap.
- [Finite-bandwidth phase completion](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/slack_seminar_phase_capacitated_parallel_depth_20261209.md) keeps the actual capacities on every seam. Shortening likewise changes the effective number q' of constraints, so the proof must control all density regimes rather than optimize a global average.
