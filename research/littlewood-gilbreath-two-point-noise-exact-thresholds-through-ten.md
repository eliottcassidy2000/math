# Sharp hot/cold separation through depth ten for two-point band noise

The [shared-middle bound](https://github.com/eliottcassidy2000/math/blob/9cc40a8c1b49cb83bb8511467be757013a3a7043/research/gilbreath-noisy-band-shared-middle-two-fold-sharp-depth-four.md) applies to arbitrary noise throughout each real band. Here restrict to the two endpoints of each band: the half-gap alphabet is B+{0,U,H,H+U}, with U>0. This includes every integer tape in bands of width one. In this subclass an exhaustive finite certificate lowers the exact universal sufficient spacing at each of depths five through ten. There is a same-output hot/cold collision at every new threshold.

## Separation certificate

Normalize by subtracting B and dividing by U, so write the symbols (0,1,h,h+1), h=H/U. Keep with every cell its binary XOR label b and write its value as b h + e. At the next fold, if the two labels agree the error becomes |e₂−e₁|. If they differ and the hot parent is numerically above the cold parent, the error becomes e_hot−e_cold. Thus the marked errors are independent of h as long as all previous rows are separated; they can be computed by placing h at 2^20 and checking the finite error bounds afterward.

For depth d, let C_d be the maximum cold output and L_d the largest amount by which a hot output falls below h in that stabilized computation. Counts are over all 4^(d+1) tapes:
```
depth d     1  2  3  4   5   6   7   8   9  10
cold C      1  1  2  3   4   5   7   9  12  17
hot loss L  1  2  3  5   7  10  14  20  27  36
sharp gap   2  3  5  8  11  15  21  29  39  53
older bound 2  3  5  8  12  18  27  40  59  87
```
This table certifies every h>C_d+L_d, not just the simulated h. Induct successively from elementary depth zero (threshold 1). For every h at least the displayed depth-d threshold, all earlier thresholds are strictly smaller. Thus every mixed comparison entering the dth row has its correct strict ordering and the marked error calculation is valid. At the threshold itself the maximizing cold tape and minimizing hot tape give the same integer value C_d, so no output-only classifier can always label correctly there. The sharpness concerns the universal sufficient spacing, not a claim that every smaller h admits a collision.

## Prime witness and finite replay

At depth five, consecutive primes 208927, 208931, 208933, 208961, 208963, 208991, 208993, 208997 give half-gaps (2,1,14,1,14,1,2). The bands are [1,2] and [13,14], so choose H=12 and U=1. This meets the exact threshold H>11 but not the older sufficient condition H>12. Both fifth differences are 12, and the two high gaps affect overlapping cones. A sieve through 3,000,000 verified consecutiveness. No comparable actual-prime witness is asserted at depths six through ten.

The following enumerates 5,592,400 tapes and independently checks the two optimizing witnesses at each claimed threshold.
```js
const L=[1,2,3,5,7,10,14,20,27,36], C=[1,1,2,3,4,5,7,9,12,17];
for(let d=1;d<=10;d++){
  const n=d+1,a=new Int32Array(n),H=1<<20;
  const run=(w,h)=>{
    for(let j=0;j<n;j++){
      const v=(w>>(2*j))&3;
      a[j]=(v&1)+h*(v>>1);
    }
    for(let k=d;k>0;k--)for(let j=0;j<k;j++)a[j]=Math.abs(a[j+1]-a[j]);
    return a[0];
  };
  let mask=0;for(let j=0;j<=d;j++)if((j&d)===j)mask^=1<<(2*j+1);
  let cold=-1,hot=Infinity,wc=0,wh=0;
  for(let w=0;w<4**n;w++){
    const f=run(w,H);
    let z=w&mask;z^=z>>>16;z^=z>>>8;z^=z>>>4;z^=z>>>2;z^=z>>>1;
    if(z&1){ if(f<hot){hot=f;wh=w;} }
    else if(f>cold){cold=f;wc=w;}
  }
  const minGap=L[d-1]+C[d-1];
  if(cold!==C[d-1]||hot!==H-L[d-1]||run(wc,minGap)!==cold||run(wh,minGap)!==cold)
    throw Error(d);
}
```
The first three new equality cases (alphabet indices 0,1,2,3) are:
- depth 5, H/U=11: cold 123330 and hot 301200, both output 4;
- depth 6, H/U=15: cold 3123000 and hot 0301200, both output 5;
- depth 7, H/U=21: cold 11233030 and hot 03123010, both output 7.

**Limit:** This is exact for endpoint noise. It does not assume or establish that extrema with arbitrary real noise lie at endpoints. It only improves when the hot label can be read, not when a corrected row or cumulative offset is periodic, and does not control the leading Gilbreath wall.
