# One widened square realizes the exact absolute incidence budget at every prescribed distance

On the *centered widened family* (not one fixed gap-12 board), for each fixed target binary minimum distance d≥2 there are infinitely many roots on either rail with literal cells in a common square-root-sized square, cap 30, attaining
```
d=2:  11
even d≥4: ceil(37d/8)
odd d≥3:  ceil((37d+5)/8).
```
For any fixed positive aperture slack, the needed widening factor D=4^k can be chosen O(d²). This concerns the ten-input parity-incidence code (rows given by flip masks), not simultaneously observing ten histories in one table or a decoder for one hidden checkpoint order.

## Geometry makes the unlimited-mask optimum physical

At each integral phase, the possible nonempty flip masks are the successive prefixes of its active wrap indices sorted in decreasing order, due to nested strips. For the centered 30-wrap layout, the following exact census recovers all 30 nonzero masks used by the published abstract budgets, including the forced mask 584. No new masks appear after genuine widening: the [palette invariant and simultaneous square-root lift](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md) preserve the ordered raw information. For large roots, every bounded-cap read has either zero flip support or lies near one of these finitely many phases. Half-open endpoints create no additional support types.

```js
const T=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]], B=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
 const x=j*T[i][0]*242/T[i][1];if(x>=31*242)continue;
 const a=B.get(x)||[];a.push([j,i]);B.set(x,a);
}
const masks=new Set();
for(const a of B.values()){
 a.sort((x,y)=>y[0]-x[0]);let m=0;
 for(let j=0;j<a.length;j++){m|=1<<a[j][1];if(a[j+1]?.[0]!==a[j][0])masks.add(m);}
}
const want=[1,257,3,5,9,2,18,10,530,258,386,4,36,260,8,520,72,584,16,144,80,208,48,32,96,64,128,256,768,512];
if(masks.size!==30||want.some(m=>!masks.has(m)))throw Error("palette");
```

The [even-distance optimum](https://github.com/eliottcassidy2000/math/blob/2e5b9e1a2f2533caaf3d95391abd8d90251417e3/research/collatz-thirty-wrap-all-even-absolute-distance-budgets.md) and [odd parity surcharge](https://github.com/eliottcassidy2000/math/blob/99833cb142b2863c6d2b06982746f38b19a32079/research/collatz-thirty-wrap-odd-distance-parity-surcharge-and-sharp-forty-three.md) supply the code multisets and lower bounds on this precise alphabet, including arbitrarily repeated types. Fix one phase and interior offset subinterval per type. The simultaneous lift permits any fixed multiplicities, with independent physical cells for each occurrence. In particular every finite number h of [37-cell distance-eight increments](https://github.com/eliottcassidy2000/math/blob/803beae380de4c90457404e17989bf9c8524383f/research/collatz-thirty-wrap-absolute-literal-distance-eight-increment.md) is now physical at distance 8h and length 37h, with no rereads. Since every chosen phase is strictly below 31, choose the common aperture slack small enough that the entire square, not just the selected products, stays below 31 times the root order.

For a fixed choice of representative intervals and rational factor balance, the denominator q is fixed. The evenly sampled values (C−q²a²)/D have mesh O(D^(−1/2)) in all these fixed normalized intervals. Every interval supplies Ω(√D) distinct a's. The desired number of reports is O(d), so taking D a sufficiently large constant times d², rounded upward to a power of four, suffices. Neither the root progression nor the phase menu has to be redesigned with d. The actual widened root can grow arbitrarily, and as d grows the widening changes: this is not arbitrarily large distance on a single fixed root or fixed D.

## A necessary widening scale

At d≡0 mod8 the [signed cut certificate](https://github.com/eliottcassidy2000/math/blob/df3e6c7dad273d049e53f6d85cfee9536bba94c1/research/collatz-thirty-wrap-mask-584-forced-radius-cliff.md) forces exactly 3d/8 occurrences of mask 584 in any optimum-length bank. Its only phase is 216/11. The three active wrap indices there are 16,11,6 at sites 3,6,9; its interval is the innermost strip, of exactly 72D consecutive integer products. Even ignoring the square constraint, therefore d≤192D for optimal banks in those distance classes, for sufficiently large roots with separated phases. The old fixed-gap stock cliff becomes a widening-factor question: linear necessary, quadratic sufficient here.
