# First width re-entry for the infinite (3,7,31,q) trace-clock family

For q=2^d−1, d>1, gcd(d,30)=1, every four-factor primitive trace clock of periods 3,7,31,q first re-enters after P=651q at width 2P−1. This extends [Neményi's four fixed tuples](https://github.com/eliottcassidy2000/math/blob/037df2f8148fc4f21b6d6ea0cfbac0ecc28ff084/research/nemenyi-gilbreath-four-factor-trace-clock-reentry-moment-repair.md) to an unbounded fourth factor, independently of the primitive choices and phases.

Let Q=651 and M(L) be the moving-window sum of squares on the three-factor signed tape of period Q and total −1. For L=qa+b the four-factor moment is
```
M4(L)=(q+1)[(q−b)M(a)+b M(a+1)]−M(L).
```
Group ordered taps by residue modulo q in the indicator term of the fourth autocorrelation (q+1)1[q divides difference]−1. Class lengths are a and a+1. Multiplication by q preserves the base divisibility tests by 3,7,31, proving the identity. Put V(t)=M(t)−t²/Q. Complete periods of the base tape sum to −1, and summing its length-t windows gives −t, so M(L)=L²/Q+V(L mod Q).

By the [second-moment criterion](https://github.com/eliottcassidy2000/math/blob/844a25cebc52ee2f64e326c6d376ede6f2370bf4/research/euclid-gilbreath-all-two-factor-clocks-first-width-reentry.md), and the symmetry L↔P−L, it suffices to show E(L)=M4(L)−L(P−L+1)≥0 for 2≤L≤P/2. Equality excludes feasibility too: if all sums S_L≤1, equality forces all S_L to be either −L or 1. Both must occur (mean L/P), but neighboring sums differ by at most two. Width P+1 fails because a negative sign occurs; widths P and 2P−1 pass by signed total +1.

For a=0 the excess is L(L+Q−1)−M(L), increasing for L≥2 within any fixed residue class modulo Q. The fixed table for L=2,…,Q+1 has minimum zero just at 20 and 21. For a≥1 put u=b/q, y=a+u, A=1−1/Q and I=(1−u)M(a)+uM(a+1). Then
```
E(L)=q²[I+A y²−Q y]+q(I−y)−V(L mod Q).
```
The fixed integer table gives M(a)+A a²−Qa≥A for 1≤a≤326, all needed interpolation endpoints. Since the quadratic drops below its chord by A u(1−u), the square bracket is at least 3A/4. The same table gives M(a)≥a, hence I−y≥0. Finally Q max V=98,813,616, and 3(Q−1)q²>4·98,813,616 for q≥451. This proves strict positivity when a≥1 for all such q. The sole remaining compatible exponent is d=7 (q=127); its exact check gives the same minimum zero and the same two small equalities in the first half.

## Exact replay

```js
const Q=651, ds=[[1,-1],[3,4],[7,8],[31,32],[21,-32],
                 [93,-128],[217,-256],[651,1024]];
function M(L) {
 return ds.reduce((s,[n,w])=>{let a=Math.floor(L/n),b=L%n;
   return s+w*(n*a*a+(2*a+1)*b)},0);
}
let maxV=0,minF=Infinity,zeros=[];
for(let t=0;t<Q;t++) maxV=Math.max(maxV,Q*M(t)-t*t);
for(let a=1;a<=326;a++)minF=Math.min(minF,Q*M(a)+(Q-1)*a*a-Q*Q*a);
for(let L=2;L<=Q+1;L++){
 let e=L*(L+Q-1)-M(L);if(e<0)throw Error("short");if(e===0)zeros.push(L);
}
if(maxV!==98813616||minF!==650||String(zeros)!=="20,21")throw Error("table");
const q=127,P=q*Q;
zeros=[];
for(let L=2;2*L<=P;L++){
 let a=Math.floor(L/q),b=L%q,e=(q+1)*((q-b)*M(a)+b*M(a+1))-M(L)-L*(P-L+1);
 if(e<0)throw Error("q127");if(e===0)zeros.push(L);
}
if(String(zeros)!=="20,21")throw Error("q127 zeros");
```

The [CRT trace construction](https://github.com/eliottcassidy2000/math/blob/d4977fade5f4df8070567ec5618bfab79d39c8d1/research/cauchy-gilbreath-odd-sparse-crt-trace-cycles.md) supplies the base autocorrelation. The [marked arithmetic tensor](https://github.com/eliottcassidy2000/math/blob/f09153776de0e061a213953250e9bf752b50e83c/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md) motivates retaining the common residue index rather than splitting the taps independently. The [tap law](https://github.com/eliottcassidy2000/math/blob/26a206a25348efdd1ddb3fbdc3ad2a518e82a831/research/lagrange-gilbreath-trace-clock-tap-law-and-width-reentry.md) records phase survival at an individual boundary; the present interpolation instead excludes every phase jointly. The argument is reusable for other fixed odd-factor bases that pass their own table tests. None of it asserts prime-gap realization.

## An unbounded family even when the raw moment test fails

The same argument, with a run repair, also proves first re-entry at 2P−1 for **(7,31,127,2^d−1)** whenever **d≥17** and **gcd(d,105)=1**. Now Q=27,559, the three-factor degrees sum to 15, and the fixed base table gives
```
min_(1<=a<=13780) [Q M(a)+(Q−1)a²−Q²a] = 27,558
Q max V = 6,109,523,033,152
min_(2<=r<=Q+1) [r(r+Q−1)−M(r)] = −82,824.
```
Negative short-case excess occurs only at 794 widths, all between 134 and 927. These constants are obtained by the same eight-term divisor formula with factors [7,31,127]. Changing a short-case width by +Q increases its excess by more than 82,824 (indeed the contribution from the linear term alone is Q(Q−1)), so no other residue representatives fail. For r≥q the interpolation bound is strictly positive because q≥2^17−1>17,193, the threshold given by 3(Q−1)q²>4 Q max V.

It remains to exclude widths P+r and 2P−r for the short-case r with negative excess. Put D=d+15.

* If r≤D, choose the signs of the fourth clock on the first min(d,r) positions to agree **or** disagree with the base, as desired. Every nonzero binary word of length d is available as a consecutive state of a primitive binary trace clock of degree d. For either choice choose a base phase that makes the initial prescribed q-bit nonzero (both base signs occur); if fewer than d bits are prescribed, extend to a nonzero d-bit word. The agreeing window then has sum ≥2 min(d,r)−r, and the disagreeing window has sum ≤−(2 min(d,r)−r). This quantity is at least two, since r≥134, r≤d+15 and d≥17. Thus some length-r sum is negative, excluding P+r, and some is >1, excluding 2P−r.
* If r≥D+1, use the [forbidden negative run](https://github.com/eliottcassidy2000/math/blob/037df2f8148fc4f21b6d6ea0cfbac0ecc28ff084/research/nemenyi-gilbreath-four-factor-trace-clock-reentry-moment-repair.md). The entire four-factor recurrence has degree D and its recurrence polynomial takes value 1 at 1. The correction to the allowed moment at complementary length L is 2 floor(L/(D+1))(P−L). For L=r it is ≥P because r≤P/2; for L=P−r it is at least 2(D+1)floor(P/(2(D+1))) > P−2(D+1). Both are greater than 82,824 for d≥17. Thus the same negative excess fails both width tests.

This extends the difficult fixed tuple without requiring a false nonnegative-moment claim for all four-factor widths. The short window can be forced directly from a primitive state when its degree is large, and the recurrence forbids enough negatives when the window is longer.
