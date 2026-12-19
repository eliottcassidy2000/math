# Explicit split-factor budgets beyond the Pollock radius 27

The [four-allocation sharp bound](https://github.com/eliottcassidy2000/math/blob/8b406dd3c6e5bd4d65a8c1a2c30b2acd1898350c/research/shannon-pollock-sharp-mixed-91-positivity-radius.md) and [outer-radius density argument](https://github.com/eliottcassidy2000/math/blob/73f7491b37069ad412b95057717df9c078b5dc4b/research/euler-pollock-approach-outer-radius-with-split-depth.md) address different regimes. The following is an explicit intermediate bank; no optimality of the radius or valuations is asserted.

**Result.** Let a be a positive integer and Q>0 a represented norm x²+3y² with x≡y (mod 2). For every Q≤109a²/4, a quartet (a±x,3a±y) with positive shifted indices exists if the norm valuations (v₇(Q),v₁₃(Q)) dominate any of (13,0), (6,1), (3,4). If they dominate (7,4), the four shifted indices can moreover be chosen distinct and at least 2. The totals of the tetrahedral and octahedral packets are unchanged, as both the first and third moments are retained. This does not give arithmetic coverage for arbitrary targets.

## One band valid at every allowed radius

In coordinates (x,√3y), take the first-quadrant angle θ measured from vertical and require

    67√3/1200 < tan θ < √3/9.

The angular width has tangent 199√3/3667. The upper cut gives x²/Q<1/28, hence x²<109a²/112. The lower cut gives y²/a² < 156960000/17441604 < (29999/10000)². Both walls are strict. For the stronger bank Q≥7⁷·13⁴ implies a>20000, so both lower shifted indices are at least 2.

Above 7 and 13 the conjugate split factors provide transfer angles equal, up to sign and units, to the arguments of 13+3√−3 and 23+7√−3 respectively. These follow by squaring the respective norm-7 and norm-13 factors (1+3√−3)/2 and (7+√−3)/2, and allowing an overall sign. If the valuation profile dominates (m,n), the available angles include a translate of the rectangular bank of (m+1)(n+1) increments. Reducing modulo 60° loses no choices because the hexagonal units allow restoring any lift of a reported angle. Distinct allocations remain distinct modulo units by the prime valuations.

The replay checks that every adjacent gap for each small bank is narrower than the angle band. For the (7,4) bank, even the gap between points three steps apart is narrower, so every translate of the open band contains at least three choices. In that band 0<x<y/3. The only possible pair collisions are x+y=2a and y−x=2a. Along the ellipse in this band, y'=-x/(3y), so x+y strictly increases and y−x strictly decreases with x. At most two choices collide, leaving a distinct quartet.

## Integer replay

Store a direction as A+B√−3. Rotation by 60° has the unnormalized formula (A−3B,A+B), and 0≤B<A normalizes its angle modulo 60°. In the replay dot products and oriented cross products test the angular widths without trigonometric rounding.

```js
function verify(m,n,jump) {
  const mul=([a,b],[c,d])=>[a*c-3n*b*d,a*d+b*c];
  const rot=([a,b])=>[a-3n*b,a+b];
  let P=[];
  for(let i=0,A=[1n,0n];i<=m;i++,A=mul(A,[13n,3n]))
    for(let j=0,B=A;j<=n;j++,B=mul(B,[23n,7n])) {
      let [a,b]=B;
      while(!(a>0n && b>=0n && b<a)) [a,b]=rot([a,b]);
      P.push([a,b]);
    }
  P.sort(([a,b],[c,d])=>b*c<a*d?-1:b*c>a*d?1:0);
  const N=P.length;
  P.push(...P.slice(0,jump).map(rot));
  for(let i=0;i<N;i++) {
    const [a,b]=P[i], [c,d]=P[i+jump];
    const cross=a*d-b*c, dot=a*c+3n*b*d;
    if(!(cross>0n && dot>0n && 3667n*cross<199n*dot))
      throw Error([m,n,jump,i]);
  }
}
for(const args of [[13,0,1],[6,1,1],[3,4,1],[7,4,3]])verify(...args);
if(!(156960000n*10000n**2n<17441604n*29999n**2n))throw Error("margin");
if(!(4n*7n**7n*13n**4n>109n*20000n**2n))throw Error("height");
```
