# Certified sign changes in the synthetic rare-doubling rate

The rare-doubling rate defect is signed, unlike survival. For dyadic y_n=1−2^(−n), the nominal lacunary denominator has rigorously certified sign
```
sign F_nom(y_n) = (−1)^floor((n−1)/2),   1≤n≤96.
```
The nominal rate corresponding to this point is 1−p_n/2 with p_n=2/(2^n+1). For 20≤n≤96 the true rate defect has the **opposite** sign. In particular there are at least **38 distinct zeros** of the true rate defect between p_96 and p_20, by continuity. This is a finite theorem, not an assertion of infinitely many zeros or an eventual log-periodic asymptotic.

This responds to the [Mersenne-band question in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1797639859804549). The [first](./riemann-gilbreath-prefix-primitive-return-mersenne-partitions.md) and [second](./littlewood-prefix-primitive-return-second-mersenne-partition-band.md) primitive-return bands count nonnegative paths; their positivity alone cannot set the rate sign. The actual lacunary denominator combines signed blocks. The test below resolves cancellation for the *full signed sum*, rather than guessing its outcome from either positive band. This is a synthetic automaton result, not an actual prime-prefix assertion.

## Rational certification of the sign

From the [flat-rate denominator](./gilbreath-biased-prefix-flat-rare-doubling-rate.md), at the nominal root take y=y_n and j_k=2^k−1. The positive ratio of successive term magnitudes is 2(1−y)y^j_k/(1−y^j_k), decreasing in k. The replay encloses the magnitudes using dyadic outward rounding and adds their signed intervals. At truncation K=n+12, the next term is bounded and its ratio is strictly less than one, so every later ratio is less than one. The omitted tail lies on the side of the first omitted term and is no larger than its magnitude. No floating-point operations on terms or powers are used.

For example the certified exponent intervals at n=20,94,95,96 are summarized below. If the exponent is E, then 2^(−E)≤|F_nom|<2^(1−E).
```
n    20   94    95    96
sign −    +     −     −
E    247  4624  4723  4818
```

## Identify the actual dominant pole with an explicit window

Use w=β/(1−y), β=p/(1−p), and P(w)=∏_(h≥1)(1−w/2^h); the actual first positive denominator zero gives λ=(1−p)/(1−β/w), decreasing in w. The nominal w is 2+β. Here is an explicit real-window version of the [general signed conversion](./gilbreath-rare-doubling-complex-root-sector-continuation.md).

For 1≤w≤3, β≤1/100, let B_j=j y^(j+1)/Σ_(i=0)^(j−1)y^i, with y=1−β/w. Then 0<B_j≤1, |1−B_j|≤(j+1)β/w, and |∂_w B_j|≤(j+1)β/(w² y) from its logarithmic derivative. The product terms in F are (−w)^k∏B_j/d_k, d_k=∏j_h. Telescoping gives |F−P|≤100β and |F_w−P'|≤100β on this interval. Explicitly, bound the two constants by Σ A_k and Σ(k+2)A_k with A_k=3^(k−1)(2^(k+1)−2)/d_k. The first five A_k are at most 2,6,6,3,1, and A_(k+1)/A_k<1/7 for k≥5; the bounds are below 100.

At 1≤w≤1.9, P≥(1−1.9/2)(1−1.9Σ_(h≥2)2^(−h))=1/400. For β≤w≤1, the denominator is positive by the alternating series bound: its first ratio is wB_1<1 and successive ratios decrease. On [1.9,2.1] factor P=(1−w/2)H. There H≥(1−2.1/4)(1−2.1Σ_(h≥3)2^(−h))≥0.225 and |H'|≤1/2. Thus P'≤−0.0875, and P(2.1)≤−0.01125. For n≥20 we have β=2/(2^n−1), so the explicit errors are smaller than these margins. The first root lies in [1.9,2.1], where the denominator decreases strictly; the nominal w=2+β lies there too. Since λ decreases in w, the true defect has the opposite sign from the nominal denominator as asserted. Consecutive tested pairs across even n=20,22,…,94 supply the disjoint sign-change intervals.

## Replay (JavaScript with BigInt)

```js
function certify(N){
 const Q=1n<<BigInt(N),Scale=1n<<BigInt(N*N+256),Y=Scale-Scale/Q,D=Scale-Y;
 const ceil=(a,b)=>(a+b-1n)/b;
 const pow=(n)=>{let l=Scale,u=Scale,a=Y,b=Y;for(;n>0n;n>>=1n){if(n&1n){l=l*a/Scale;u=ceil(u*b,Scale)}if(n>1n){a=a*a/Scale;b=ceil(b*b,Scale)}}return [l,u]};
 let L=Scale,U=Scale,tl=Scale,tu=Scale,K=N+12;
 for(let k=1;k<=K+1;k++){
  let [l,u]=pow((1n<<BigInt(k))-1n);
  tl=tl*2n*D*l/(Scale*(Scale-l));
  tu=ceil(tu*2n*D*u,Scale*(Scale-u));
  if(k===K+1){if(2n*D*u>=Scale*(Scale-u))throw N;if(k%2) L-=tu;else U+=tu;break}
  if(k%2){L-=tu;U-=tl}else{L+=tl;U+=tu}
 }
 if(L<=0n&&U>=0n)throw N;
 const sg=L>0n?1:-1;
 const low=L>0n?L:-U,high=L>0n?U:-L;
 return [N,sg,Scale.toString(2).length-low.toString(2).length,Scale.toString(2).length-high.toString(2).length];
}
for(let n=1;n<=96;n++){
  const r=certify(n);
  if(r[1] !== ((Math.ceil(n/2)%2) ? 1 : -1)) throw r;
  if([20,94,95,96].includes(n)) console.log(r);
}
```
