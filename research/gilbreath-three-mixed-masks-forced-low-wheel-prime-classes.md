# The forced low-wheel divisor of the three-block (1,5,13) seam

The [short scan for the exact three-block optima](https://github.com/eliottcassidy2000/math/blob/c91f91358ca62bfa90de3fb7918ced2583b8a1d3/research/gilbreath-three-mixed-masks-sharp-width-1024.md) uses a low-wheel divisor Q(13). Here is its closed prime-class formula.

Let k=b/2, b dyadic and b≥64. The middle gap F is divisible by all primes p≤b+1. For p≠3 with p∤K, divide the offsets by K, so the model becomes F=0 and K=1. Then p belongs to Q(13) exactly when it is at most k+1, or it is in k+1<p≤b+1 and passes this table:

| p mod 9 | Wheel fills iff |
|---:|---|
| 1 | 5p≤9k+5 |
| 2 | 2p≤3k−2 |
| 4 | 2p<3k+17 |
| 5 | 2p≤3k+4 |
| 7 | 2p<3k+14 |
| 8 | 5p≤9k+4 |

Always omit 3. Below k+2 the third block's return 3 reaches every class (the same applies at p=2). The table holds even for composite modulus p prime to 3 in the stated comparison range.

Consequently, by the fixed-modulus [prime number theorem in progressions](https://personal.math.ubc.ca/~bennett/BeMaObRe-IJM-2018.pdf#page=3),
```
log Q(13) = (4/5 + o(1))b,
log(P/Q(13)) = (1/5 + o(1))b.
```
The two p≡±1 mod 9 classes are charged to 0.9b and the other four only to 0.75b. Thus the low-wheel bank leaves exponentially many scale choices before the higher wheels, even though the first admissible choice can be very near the edge of that bank. This does not prove any high-wheel survival outside the verified range.

## Proof of the table

Center at the middle block and divide residues by 3. The third block gives [0,k] together with [r,r+k−1] modulo p, where r=8/3 in [0,p−1]. The first block gives 0 and the points 3j,3j+s for 1≤j≤k, with s=−4/3 in [0,p−1]. In the range p≥k+2≥34, r=s+4 without wrap. Write A=3k−p and B=3k+s−p.

If p≡1 modulo 3, the only possible missing interval from the third block is [k+r,p−1]. The first block permanently supplies residues 0 and s modulo 3 there; it also supplies residue 2 up to A and residue s−1 up to B. These are the only possibilities: a second p-wrap in 3j or 3j+s would exceed the j≤k budget on this interval.
- p≡1 modulo 9 means s≡2. The last missing-class candidate is p−3 (residue 1), so this is covered if absent from the interval or at most B. For k≥32 the absence range is contained in the bound p−3≤B, which is 5p≤9k+5.
- p≡4 modulo 9 means s≡0. Residue 1 is never supplied, so p−3 must precede the interval, giving 2p<3k+17. In that range the transient residue 2 also reaches p−2 because 5p≤9k+2.
- p≡7 modulo 9 means s≡1. Residue 2 needs p−2 absent or at most A. The latter implies absence; the result is 2p<3k+14.

If p≡2 modulo 3, the only possible missing interval is [k+1,r−1]=[k+1,s+3]. On it the first block supplies permanent residue 0; residue 1 up to A; residue s+1 up to B; residue s+2 up to 3k+s−2p; and also the single endpoint s+3. These follow by testing 3j=x or 3j=x−s after adding the needed multiple of p.
- p≡2 modulo 9 gives s≡0. The last residue-2 candidate s+2, if present, is beyond its transient budget. Thus s+2≤k, or 2p≤3k−2. If the endpoint alone remains, it is supplied.
- p≡5 modulo 9 gives s≡2. The last other residue-2 point s must be absent; s≤k means 2p≤3k+4. In that range the residue-1 budget A covers s+2 if needed.
- p≡8 modulo 9 gives s≡1. The last other residue-1 point s must be absent or at most A, which reduces to 5p≤9k+4. The residue-2 budget B reaches s+1 since p≤2k+1.

## Replay

```js
function full(p,k){
 const b=2*k;let z=0,S=new Set([0]);
 for(let j=0;j<3*b;j++){
  const step=j<b?(j&1?-5:-4):j<2*b?0:(j&1?-5:8);
  z=(z+step+p)%p;S.add(z);
 }
 return S.size===p;
}
function test(p,k){
 switch(p%9){
 case 1:return 5*p<=9*k+5;
 case 2:return 2*p<=3*k-2;
 case 4:return 2*p<3*k+17;
 case 5:return 2*p<=3*k+4;
 case 7:return 2*p<3*k+14;
 case 8:return 5*p<=9*k+4;
 }
}
for(let k=32;k<=4096;k*=2)for(let p=k+2;p<=2*k+1;p++)if(p%3){
 if(full(p,k)!==test(p,k))throw Error([p,k]);
}
```
