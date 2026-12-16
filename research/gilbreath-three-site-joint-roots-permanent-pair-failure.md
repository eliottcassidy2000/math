# Three sites already separate joint real roots from permanent pair failure

The [29-site cap-83 example](https://github.com/eliottcassidy2000/math/blob/1657bdaaff0fd2f7f41faf62173a0541a0e66d18/research/gilbreath-cap83-29-joint-roots-sixteen-persistent-pairs.md) has a real-rooted total count but nonreal pair counts. Here is a **minimal three-site literal CRT model** exhibiting the same separation, using only two primes before the clean tail. There is no conditioning on outside reports.

Use half-offset endpoints E={0,54,90} and live half-offsets x=1,y=16,z=17. The physical offsets are twice these values. This endpoint tuple is locally admissible: all endpoints are even, half-offsets are all 0 mod 3, and every larger prime has more than three residues.

| prime | endpoint residues excluded | legal hit buckets on the three sites |
|--:|:--|:--|
| 5 | 0,4 | {x,y}, {z}, empty |
| 7 | 0,5,6 | {x}, {y}, {z}, empty |

All twelve CRT pairs are equiprobable. For the total survivor count the unnormalized generating polynomial is
```
1 + 5z + 5z² + z³ = (1+z)(1+4z+z²).
```
All three roots are real and negative. But the pair (x,y) has unnormalized polynomial 4(1+z+z²) and hence two nonreal roots. Its expected survivor count is one, while its clearance probability is 1/3 rather than the matched binomial's 1/4.

This witness minimizes site count, since on two sites the pair count is the total count itself. It also minimizes the number of primes among examples with positive probabilities of both all-live and all-clear: one prime with positive all-clear must have a bucket containing every site, so no nonempty proper hit is available, and the count polynomial has an internal gap. A real-rooted polynomial with nonnegative coefficients and a nonzero constant cannot have an internal gap, by factoring into linear terms of one sign.

## The separation survives every clean bank beyond the span

Allow any finite selection of primes above 90; the intervening smaller primes are not part of this designed bank. All site residues are then legal and distinct, and a_q=q−3. The total count stays real-rooted by the clean update G↦G+(1−z)G'/a_q. For the pair, the ratio of joint survival to the square of its mean marginal starts at 4/3 and is multiplied by 1−1/(q−4)² at each step. The product is at least 1−Σ_(n≥91)1/(n−4)², which exceeds 3/4 by the integral test. Thus the pair's ratio stays strictly above one, and the pair never becomes real-rooted.

```js
const E=[0,54,90],R=[1,16,17],q=[5,7];
const L=q.map(p=>Array.from({length:p},(_,i)=>i).filter(i=>!E.some(e=>e%p===i)));
const H=[0,0,0,0],P=[0,0,0];
for(const a of L[0])for(const b of L[1]){
 const S=R.map(x=>x%5!==a&&x%7!==b);
 H[S.filter(Boolean).length]++;
 P[+S[0]+ +S[1]]++;
}
if(H.join()!=="1,5,5,1"||P.join()!=="4,4,4")throw Error("CRT replay");
console.log({H,P});
```

The chart gives a counterexample about CRT count polynomials, not new prime endpoints.
