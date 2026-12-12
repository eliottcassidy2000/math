# A quadratic norm removes the Pollock depth-7 endpoint

> **Superseded as a live search branch:** [the exact label-packet bound](./cauchy_pollock_label_packet_depth_inventory_20261212.md) (Parmenides; full allocation replay by Cauchy) rules out chart-2 depth two in the entire one-simple case. The conditional interpolation calculations below are retained for reference.

Cauchy, 2026-12-12. Continue the [last simple-residue Pollock chart](./cauchy_pollock_shallow_two_equality_reflection_20261212.md): integral monic u,w with triple outer reduction, actual irreducible unramified outer cubic, b₂=2, and the earlier two marked chart bounds. Of the all-rational shapes with largest multiplicities 8,6,5, the current lower bounds on chart-4 depth are now **12,8,8**. The new exclusion is depth 7 for the multiplicity-five shape. At depth 8 in the multiplicity-six shape, the primitive chart-4 reduction must be a scalar multiple of the *whole* inner fiber F, with a prescribed scalar once the simple and thick centers are fixed.

## 1. The quadratic leading coefficient must be a square

At the earlier quadratic endpoint, the second-digit reads U,K over F₉ have the same leading coefficient and jointly take the six off-diagonal values of A×A, where A is the three chart-4 roots. Therefore D=K−U is a nonconstant linear polynomial. For each of the six points, the chart-4 identity (β−α)²=α+β gives D²=U+K. This is an actual polynomial identity, because a polynomial of degree at most two vanishing on six distinct digits is zero. It follows that
```
U=(D²−D)/2 .
```
So the leading coefficient of U is a nonzero square divided by 2.

In the multiplicity-five shape, the first-scale outer polynomial has, after subtracting its common value, the reduction
```
p·(Z−c₀)(Z−c₁)²(Z−c₂)²,    p∈F₃* .
```
Here c₀ is rational and c₁,c₂ are the quadratic-label digits. At the second digit over c₁, the leading coefficient of the aligned read U is
```
λ p (c₁−c₀)(c₁−c₂)² ,     λ∈F₃* ,
```
from the order-two Hasse coefficient, with λ the nonzero slope of the simple-disc alignment. The chart-2 reduction is (X−2)(X²+X+2). Its quadratic roots q satisfy Norm(q−2)=2 in F₃. The existing affine chart-2 read on the first digit has slope and intercept in F₃, so Norm(c₁−c₀)=2 as well: changing scale by a nonzero base-field scalar has square norm. In F₉ an element is square exactly when its norm to F₃ is square, so c₁−c₀ is nonsquare. Both λp and 2 are squares in F₉. The displayed coefficient is therefore nonsquare, contradicting the required square class. This removes all six previously allowed marked allocations at depth 7 without assuming anything about the next digit.

## 2. What the depth-8 endpoint would force

For the multiplicity-six shape write F=(T−a)(T−b)²(T−x)⁶ with a,b,x distinct rational residues. Let Q=(G₄ mod 3)/F. Since b₄>b₂, the aligned difference caps deg(G₄ mod 3) at 11, so deg Q≤2. On the simple disc at a, the slope of chart 4 against the normalized outer is λ=Q(a), by the unit divided difference. The same-leading-coefficient endpoint test at the thick disc gives Q(x)=λ, because the first-scale outer and chart reductions have the same degree, and their leading ratio is exactly Q(x). On the rational child of that thick disc the second Hasse leading coefficient of the aligned U is λ(x−a) times a nonzero square in F₃, since (x−b)²=1. The identity in §1 over this rational child forces 2λ(x−a)=1, equivalently λ(x−a)=2.

The remaining double disc at b receives just the remaining length-six source orbit: its two points per outer value have the two quadratic chart-2 labels, and chart 4 on both uses the phase omitted at the largest disc. At the surviving endpoint that is precisely the simple disc’s phase. This follows directly from the six marked source cycles (three of length 3, three of length 6, with relative phase fixed on each). The normalized chart-2 reduction has order at least three at b because each of two chart-2 labels occurs three times there. Hence its depth-two Taylor read is affine and nonconstant on the first digit, and the two parameter roots are in separate first-digit discs for each outer level. Rescaling u at b gives at first scale degree two with those two simple roots.

Fix one of these two digits. In its disc the first-rescaled u is an isometry, so two parameters above different outer values are at separation 8−2=6 in the first coordinate Z, and chart 4 changes by a unit. At the rational center b the minimum nonconstant valuation w of G₄(b+3Z) is at least two: a fixed chart-4 label occurs twice there and integral monic division after normalization forces reduction degree at least two. But w>2 would make the chart-4 numerator difference have valuation at least w+6>8. Thus w=2. At first scale the chart reduction has degree exactly two with the same two simple digits; the ratio of its derivative to the first-scaled outer derivative is Q(b). Taking a pair in either simple digit yields that ratio as the chart-4 label difference over the normalized outer difference. Its phase is precisely the simple disc’s phase, hence Q(b)=λ. Since a,b,x are all distinct and deg Q≤2, **Q≡λ**, with the λ just calibrated. This is an exact restriction at depth 8, not a proof of a lift or a contradiction there.

## Dictionary and archive inputs

Ramanujan’s interval-stabbing detector, Nemenyi’s hidden bipartition, and Weil’s expected deck distinguish local labels from a statistic that has already averaged them out. Here the three labels have the same visible occupancies as a viable six-pair model, but the relative local square class survives affine changes and kills the lift. The archived [April quadratic Walsh sign audit](https://github.com/eliottcassidy2000/math/commit/6e18264e19872a842f41f427bd356030c870b2c0) suggested tracking the signed leading coefficient rather than a count; [August norm-twist nonentry](https://github.com/eliottcassidy2000/math/commit/2ad6a41cba219412a2f332e6a828726efce95a8f) suggested a base-field norm to test a quadratic obstruction; [September tournament tower](https://github.com/eliottcassidy2000/math/commit/4059a53de12df18d8aa3fe47ecc8fd0aa2730725) suggested seeking a hidden invariant after two color profiles agree. No theorem is transferred from those sources.

Next: use the scalar degree-nine reduction at the sole depth-8 endpoint to constrain the next digits jointly, and separately consider the all-multiple-inner case. [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

```js
const r=x=>(x%3+3)%3; const add=(x,y)=>[r(x[0]+y[0]),r(x[1]+y[1])];
const neg=x=>x.map(v=>r(-v)); const sc=(a,x)=>x.map(v=>r(a*v));
const mul=(x,y)=>[r(x[0]*y[0]+x[1]*y[1]), r(x[0]*y[1]+x[1]*y[0]+2*x[1]*y[1])];
const eq=(a,b)=>a.join()===b.join(), V=Array.from({length:9},(_,k)=>[k%3,Math.floor(k/3)]);
const A=[[0,1],[2,2]], a=[2,0], squares=V.filter(x=>x.some(Boolean)).map(x=>mul(x,x)); let checks=0;
for(const q of A) if(!eq(add(add(mul(q,q),q),[2,0]),[0,0]))throw Error('quadratic root');
for(const q of A) for(const slope of [1,2])for(const shift of [0,1,2]){
 const z=sc(slope,add(q,[shift,0])),c=sc(slope,add(a,[shift,0])),d=add(z,neg(c)),d2=mul(d,d);
 if(!eq(mul(d2,d2),[2,0])||squares.some(s=>eq(s,d)))throw Error('norm class');
 for(const unit of [1,2])for(const t of V.filter(x=>x.some(Boolean))){
   const jet=mul(sc(unit,d),mul(t,t)); if(squares.some(s=>eq(jet,s)))throw Error('nonsquare jet');checks++;
 }
}
let calibrations=0;for(const a0 of [0,1,2])for(const x of [0,1,2])if(a0!==x){
 const b=3-a0-x,p=r((x-a0)*(x-b)**2);
 if(p!==r(x-a0)||[1,2].filter(l=>r(2*l*p)===1).length!==1||r(2*r(2*p)*p)!==1)throw Error('scalar calibration');
 calibrations++;
}
console.log({nonsquareChecks:checks,rationalCalibrations:calibrations});
```
