# Harmonic common-prime bank constants through capacity 23

For the [stagewise Newton packet problem](https://github.com/eliottcassidy2000/math/blob/5aaa8232aecd80ce177ea2e22eaca7811ce07075/research/absolute-shtuka-common-puncture-bank-prime-packet-packing.md), let r be the number of free earlier slots (each chart has r+1 sites). For 1≤r≤23 the exact leading constant is H_r/r, with H_r=Σ_(j=1)^r 1/j. Thus the five-site constant is 25/48 and the six-site constant is 137/300. This is for the frozen Newton order, not an unrestricted many-order bank.

In units k/log k the size j<r packet supply is 1/(j(j+1)); size r has supply 1/r. Their total occupied volume is H_r. When r≥2, put floor(r/j) same-size packets j≥2 into each chart, and fill all remaining slots with singleton packets. The singleton demand is W_r=Σ_(j=2)^(r−1)(r mod j)/(floor(r/j) j(j+1)). The supply is 1/2. If W_r≤1/2, fill the remaining singleton-only charts at capacity too. This attains the volume lower bound. Integer rounding and the small-prime charts are lower order by the linked argument.

For r≤22 the homogeneous grouping suffices. At r=23 it first fails: W_23=7026720061/13385572200. Now pair every size-12 packet with a size-11 packet. There are enough size-11s because 1/132>1/156. Each such pair frees eleven and a half singleton slots relative to separate homogeneous charts (11 around a 12, and half per 11 since two 11s use 22 slots). The exact saving is consequently (11+1/2)/156=23/312. This exceeds W_23−1/2. Hence the failure of the homogeneous partition is not a failure of the volume bound.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function waste(r){
 let a=0n,b=1n;
 for(let j=2;j<r;j++){
   const d=BigInt(Math.floor(r/j)*j*(j+1)),n=BigInt(r%j);
   a=a*d+n*b;b*=d;const c=gcd(a,b);a/=c;b/=c;
 }
 return [a,b];
}
for(let r=2;r<=22;r++){const [a,b]=waste(r);if(2n*a>b)throw Error(r);}
const [a,b]=waste(23);
if(a!==7026720061n||b!==13385572200n||2n*a<=b||312n*a>179n*b)throw Error("23");
```

The r=23 complement 11+12 is the first point where this explicit packing requires a mixed chart. The marked analogy with the [physical pair bank](https://github.com/eliottcassidy2000/math/blob/b2fb7d6a78467d484bacca8a5e57b6b68eedfed1/research/absolute-shtuka-minimum-common-pair-chart-bank-matroid.md) is that the readout is one physical family of slots rather than independent primewise optima.
