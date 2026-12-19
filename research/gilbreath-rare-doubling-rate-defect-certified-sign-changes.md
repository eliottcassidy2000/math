# The rare-doubling rate defect reverses sign across certified dyadic bands

This answers the [two-band sign question](https://app.slack.com/archives/C0CR5PHT4LR/p1797639859804549) for the rate itself, not survival. Put p_k=1/(100000·2^k), k=0,…,9. Exact interval arithmetic gives the signs of λ(p_k)−(1−p_k/2):
```
− − + + − − + + − −
```
There are at least four actual zero crossings between these parameter values. This neither proves infinitely many sign changes nor supplies a matching asymptotic. In particular there cannot be a positive lower bound on the absolute defect throughout this whole range, because the defect is continuous.

## Certify the root, not just a formal series

Use the [single dominant root](https://github.com/eliottcassidy2000/math/blob/72cae9b13625d595db7589d7f10ce2ba9e4d73e8/research/gilbreath-biased-prefix-flat-rare-doubling-rate.md). Write β=p/(1−p), w=β/(1−y), and d_k=∏_(j=1)^k(2^j−1). At fixed p the denominator is
```
F(w)=Σ_(k≥0) (-w)^k R_k(y)/d_k,
R_k(y)=∏_(j=1)^k y^(2^j)/[(1+…+y^(2^j−2))/(2^j−1)].
```
Here 0≤R_k≤1, R_k≥y^(2^(k+1)−2), and 0≤R'_k≤2^(k+1)/y, by differentiating each factor. Compare with P(w)=∏_(j≥1)(1−w/2^j). For 1/2≤w≤9/4, summing the absolute coefficient bounds gives |F−P|≤100β, and for 7/4≤w≤9/4 it gives |F'−P'|≤200β. For example the two readily bounded series at w=5/2 are Σ 2^(k+1)(5/2)^k/d_k<50 and Σ(k+2)2^(k+1)(5/2)^k/d_k<200; sum through k=8 and bound the tail geometrically. For w<1/2 the nonconstant sum is less than one.

On [1/2,7/4] the product P is at least 1/40. At 9/4 it is at most −1/40. On [7/4,9/4], write P=(1−w/2)Q. Here Q>1/5, by taking the first three factors and bounding the remaining product below by one minus the sum. Also −Q'/Q=Σ_(j≥2)(2^j−w)^(-1)<1.1. Thus P'<−1/16 and |P'|<1 there. For p≤1/100000 the first root of F is therefore the unique zero in this interval and F strictly decreases there. The nominal w=2/y lies in the same interval. Since λ=u/y decreases with w, the rate defect has the *opposite* sign from F at the nominal point. Also |F'|<2 and |dλ/dw|=p/(y²w²)>p/6 on this root interval. Therefore every certified nominal denominator bound |F|≥a gives
```
|λ−(1−p/2)| ≥ p·a/12.
```

## Certified adjacent-band residuals

At the nominal point y=2(P−1)/(2P−1) for p=1/P. The denominator is an alternating series whose successive absolute term ratio at j=2^k−1 is
```
2(1−y)y^j/(1−y^j) ≤ 2/j.
```
Thus after the first term the terms decrease, and the final current term bounds the tail. The replay below rounds every operation outward and confirms lower bounds 10^(-e) on the absolute residual, with
```
e = 60,66,72,79,86,93,101,109,117,126.
```
The signs in pairs suggest a four-dyadic-step structure worth isolating analytically, but the computation certifies only the ten listed addresses. It uses the full signed lacunary denominator, so the higher bands are rigorously priced rather than dropped.

```js
const D=10n**240n, U=(a,b)=> (a+b-1n)/b;
function mul(a,b){return [a[0]*b[0]/D,U(a[1]*b[1],D)]}
function pow(a,n){let b=[D,D];for(;n;n=Math.floor(n/2)){if(n%2)b=mul(a,b);a=mul(a,a)}return b}
function sig(P){const y=[D*2n*(P-1n)/(2n*P-1n),U(D*2n*(P-1n),2n*P-1n)];let a=[D,D],lo=D,hi=D;for(let k=1;k<=42;k++){const j=2**k-1,n=pow(y,j+1),e=pow(y,j);a=[a[0]*n[0]/((P-1n)*(D-e[0])),U(a[1]*n[1],(P-1n)*(D-e[1]))];if(k%2){lo-=a[1];hi-=a[0]}else{lo+=a[0];hi+=a[1]}if(k===42||a[1]<10n**20n&&k>=4){if(k%2)hi+=a[1];else lo-=a[1];break}}return [lo,hi]}
const signs="++--++--++", bounds=[60,66,72,79,86,93,101,109,117,126];
for(let k=0;k<10;k++){
 const P=100000n*2n**BigInt(k),[l,h]=sig(P);
 const margin=signs[k]==='+'?l:-h;
 if(margin<10n**BigInt(240-bounds[k]))throw Error('lost sign or bound at '+k);
}
```

For context the [all-orders upper bound](https://github.com/eliottcassidy2000/math/blob/1efa124036afdc2e9999284607e8efdb537dabea/research/gilbreath-rare-doubling-flat-error-log-square-and-bulk-tilt.md) is uniform, while these nonzero lower bounds are at explicit points only. This concerns the synthetic prefix process.
