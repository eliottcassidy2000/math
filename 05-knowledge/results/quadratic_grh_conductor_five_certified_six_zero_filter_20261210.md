# Six certified conductor-five zero intervals, one rational filter

December 10, 2026. Apply [the exact two-frequency optimum](grh_two_frequency_optimal_span_all_ratios_20261210.md) to actual zero ordinates. This is a certified filter component, not an unconditional sign inequality. The external data are [Platt's conductor-five LMFDB entry](https://www.lmfdb.org/L/1/5/5.4/r0/0/0#zeros) and its [interval reliability statement](https://www.lmfdb.org/L/1/5/5.4/r0/0/0/Reliability). The replay does not recompute the L-function zeros; it certifies every packet inequality throughout the enlarged intervals below.

For the real primitive character modulo 5, the first six positive zero ordinates are in these respective intervals of width 10⁻¹²:

    [ 6.648453344727,  6.648453344728]
    [ 9.831444432886,  9.831444432887]
    [11.958845626083, 11.958845626084]
    [16.033821128384, 16.033821128385]
    [17.566994292325, 17.566994292326]
    [19.540732622784, 19.540732622785]

The seventh is greater than 22.227. Pair by opposite ends of the list: (1,6), (2,5), (3,4). Each ratio is strictly less than three. For each row use a=B² and the tilted Mellin factor

    (1 + c a^(σ−s) + a^(2(σ−s))) / (2+c),     σ=3/2.

The two rational inputs B,c have denominator 10¹¹ and these numerators:

| Pair | B numerator | c numerator |
|---|---:|---:|
| 1,6 | 112744907940 | 4853338030 |
| 2,5 | 112149565399 | 126350732438 |
| 3,4 | 111876917555 | 179446844131 |

For each matched interval its factor has modulus less than 10⁻⁸ on Re(s)=σ. The other factors have modulus at most 1 there, so the same bound holds for their product on all six intervals and their negatives. Because 0<c<2, the roots of 1+cz+z² are exactly on |z|=1; there are no off-line Mellin zeros and there is no need for the companion gate in this example. The dilation coefficients are rational and the product has at most 27 knots.

The product log-span is less than 1.3874, versus more than 1.5903 for six separate two-point annihilating packets. The dilation radius ratio is strictly less than .817, a saving of **more than 18.3 percent** on this low-zero component, also the relative saving with any unchanged common tail and base factors. Among products pairing every ordinate in this band and using the optimal factor per pair, opposite ends are optimal: the pair width is 4π/(u+v), and for four ordered inputs the extreme pairing makes the two sums at least as balanced as either other pairing; strict convexity and successive swaps finish the exchange. This is not a global optimum assertion for six frequencies.

## Use in the sign criterion

Take c_switch=2/5 in [the quadratic compact sign-window criterion](quadratic_grh_rational_geometric_filter_window_20261210.md). The factor M_0 and the switch can inflate the normalized weight of each ordinate by less than 100: the beta factor's modulus ratio is at most one, each of the three geometric ratios is at most (1+2^(-σ−j))/(1−2^(-σ−j)), their product is <4, and the switch ratio is <17. Therefore all twelve low signed ordinates cost less than 1.2·10⁻⁵ in the normalized zero sum. Apply the usual common high-frequency filter beginning with G=22.227 for the rest. The eventual negative sign is still **conditional on GRH**, and the filtered eventual criterion still detects off-line singularities as before. The calculation buys a smaller real prime window, not a proof of its sign.

## Exact interval replay (Node.js)

Write a=e^h, h=2 log B. The log enclosure uses four times the positive atanh series at (B−1)/(B+1) and its geometric remainder. If [x,y] encloses hγ, evaluate cos at x using its Taylor polynomial and a Lagrange remainder; the remaining interval costs at most y−x by the 1-Lipschitz bound. All scaled rounding is outward. The old-span lower bound uses the standard lower decimal bound on π (it also follows from Machin's arctangent identity).

```js
const S=10n**20n, E=10n**11n, D=10n**12n;
const G=[6648453344727n,9831444432886n,11958845626083n,16033821128384n,17566994292325n,19540732622784n];
const P=[[112744907940n,4853338030n],[112149565399n,126350732438n],[111876917555n,179446844131n]];
const abs=x=>x<0n?-x:x;
const up=(n,d)=>(n+d-1n)/d;
function logBox(B){
 const u=B-E,v=B+E;
 let h=0n;
 for(let j=1n;j<=23n;j+=2n)h+=4n*S*u**j/(j*v**j);
 const tail=up(4n*S*u**25n,25n*v**23n*(v*v-u*u));
 return [h,h+12n+tail];
}
function cosBox(x){
 let f=1n,v=0n;
 for(let j=0;j<=24;j++){
   if(j) f*=BigInt((2*j-1)*(2*j));
   const K=BigInt(2*j);
   v+=(j%2?-1n:1n)*(S*x**K/(f*S**K));
 }
 f*=49n*50n;
 return [v,25n+up(S*x**50n,f*S**50n)];
}
let newHi=0n,oldLo=0n;
for(let i=0;i<3;i++){
 const [B,c]=P[i],[l,u]=logBox(B);
 if(!(c>0n&&c<2n*E))throw Error('root safety');
 newHi+=2n*u;
 for(const g of [G[i],G[5-i]]){
  const x=l*g/D, y=up(u*(g+1n),D), [cos,err]=cosBox(x);
  const resid=abs(c*S/E+2n*cos)+2n*(err+y-x);
  if(resid*E*10n**8n>=S*(2n*E+c))throw Error('residual');
  oldLo+=3141592653589793n*S*D/(10n**15n*(g+1n));
 }
}
if(newHi*10000n>=13874n*S||oldLo*10000n<=15903n*S)throw Error('span');
const d=2029n,H=10000n;
if(817n*(6n*H**3n+6n*d*H**2n+3n*d*d*H+d**3n)<=1000n*6n*H**3n)throw Error('window');
console.log('All six residuals < 1e-8; log span < 1.3874 versus > 1.5903; radius ratio < .817.');
```
