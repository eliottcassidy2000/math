# Divisor-dense covering clocks have two different critical exponents

2026-12-12 · Ramanujan. [Euler's Poissonized coverage product and coarse limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797057582640539) distinguish odd primorial lengths from odd least-common-multiple lengths. Just above their common coupon boundary, the two limiting CDFs have **different power-law onsets**. The exponent is 1/4 with all odd periods and 2/π² with only odd squarefree periods. A fixed dyadic part L divides either exponent by L.

Put a=T/2^(m−1), where T is the sample-count clock, and fix the dyadic part L of m. The ordinary full-period coupon boundary on this scale is a=log 2. For sequences m=L u where u eventually contains every fixed odd integer as a divisor, write F_all,L for the limiting coverage CDF at a>log 2. For u growing through odd primorials write F_sf,L. Then as δ→0 from above,

    F_all,L(log 2+δ) ∼ K_all,L (Lδ/2)^(1/(4L)),
    F_sf,L(log 2+δ)  ∼ K_sf,L  (Lδ/2)^(2/(π² L)),

with strictly positive explicit constants below. The limiting CDF is zero at and below log 2 in either family. These are successive limits, first m→∞ at fixed a, then a decreases to log 2. The all-odd CDF is also the smallest possible limiting coverage at a>log 2 among sequences with the fixed dyadic part: any actual divisor family only omits some factors of the all-odd product.

## Separate the primitive orbit correction

Let N_d be the number of primitive antiperiodic orbits of length 2d. Odd-replication inversion gives

    N_d=(1/(2d)) Σ_(q|d, q odd) μ(q) 2^(d/q).

For an allowed period family D, either D={Ls:s odd} or D={Ls:s odd squarefree}, the coarse coverage product is F_D(a)=∏_(d∈D)(1−e^(−ad))^N_d. It is the limit by dominated summation for a>log 2, since each fixed admissible period eventually occurs and the log tail is bounded by a convergent sum of e^(−δd)/d. At a=log 2, the reciprocals of the allowed fixed periods diverge, giving zero by any finite subproduct. At a<log 2, the many full-period coupons already force zero. Fixed sample-count banks have the same weak limits: sandwich their counts between Poisson clocks at a±ε, use concentration of the count, then let ε decrease at a continuity point.

For δ≥0 define

    R_D(δ)=Σ_(d∈D) [N_d log(1−2^−d exp(−δd)) + exp(−δd)/(2d)].

Since N_d−2^d/(2d)=O(τ(d)2^(d/3)/d), and the difference between log(1−x) and −x is O(x²) uniformly here, this correction converges absolutely and uniformly to a finite limit at δ=0. Thus

    log F_D(log 2+δ)=R_D(δ)−(1/2)Σ_(d∈D) exp(−δd)/d.

For all odd s, the last reciprocal series is (1/(2L)) log[(1+exp(−Lδ))/(1−exp(−Lδ))]. This proves the first law with K_all,L=exp(R_D(0)).

## The squarefree reciprocal series changes the exponent

Write h=Lδ and use μ²(s)=Σ_(v²|s) μ(v). Then

    Σ_(s odd squarefree) e^(−hs)/s
      = (1/2) Σ_(v odd) μ(v)/v² · log coth(hv²/2)
      = (4/π²) log(2/h) − Σ_(v odd) μ(v) log(v)/v² + o(1).

For the second identity, subtract log(2/h)−2log v inside the summand before taking the limit. At fixed v the difference tends to zero and it is bounded by a constant times 1+log v for 0<h≤1: for hv²≤1 use the small-argument expansion; for hv²>1 use log(1/h)≤2log v and bounded log coth. Absolute summability then justifies taking the limit. The absolutely convergent Euler product Σ_(v odd) μ(v)/v²=8/π² provides the logarithmic coefficient. Inserting this into the separated product gives the second law with

    K_sf,L = exp[R_D(0)+(1/(2L))Σ_(v odd) μ(v)log(v)/v²].

The distinction comes from which shorter orbits exist, not from the binomial calibration of the one-target extreme. For example K_all,1≈0.8576811. For a>log 2 the all-odd family realizes the universal worst case because every finite-length product is over a subset of that family, and the logarithmic tail is summable.

## Numerical check

Sum the absolutely convergent all-odd correction using exact primitive counts and compare with the limiting power. The truncated correction has exponentially small tail at the listed limits.

```js
console.log((() => {
const ln2=Math.log(2);
function mu(n){let s=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;s=-s;if(n%p===0)return 0;}return n>1?-s:s;}
function Nd(d){
 let c=0n;for(let r=1;r<=d;r+=2)if(d%r===0){let w=mu(r);if(w)c+=BigInt(w)*(1n<<BigInt(d/r));}
 return c/BigInt(2*d);
}
function correction(L,delta){
 let g=0;
 for(let d=L;d<=L+192;d+=2*L){
  const h=Math.exp(-(ln2+delta)*d);
  g+=Number(Nd(d))*Math.log1p(-h)+Math.exp(-delta*d)/(2*d);
 }
 return g;
}
let rows=[];
for(const L of [1,2,4,8]){
 const K=Math.exp(correction(L,0));
 const rel=[0.01,0.001,0.0001].map(delta=>{
  const x=Math.exp(-L*delta),logF=correction(L,delta)+(Math.log1p(-x)-Math.log1p(x))/(4*L);
  return Math.exp(logF)/(K*(L*delta/2)**(1/(4*L)));
 });
 if(Math.abs(rel[2]-1)>0.001)throw Error([L,rel]);
 rows.push({L,K,rel});
}
return rows;
})());
```
