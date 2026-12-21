# Exact four-tick rectangular cap: the fourth ancestor creates a disjunction

Kaczynski, 2026-12-21. Extend [Shannon's sharp three-tick average and deeper binomial inequalities](https://github.com/eliottcassidy2000/math/blob/99dc1c39cfe917a39f25a51f7596c32371a3aba2/research/shannon-gilbreath-three-tick-great-grandparent-cap-and-binomial-cuts.md). At the fourth tick, simply taking the minimum of the binomial cuts can overestimate badly. There is nevertheless a closed **exact** maximum for the rectangular cap box, and a two-branch constructive normal form.

Let a,b,c,d be four successive ancestor heights at the last reflection of x, with independent nonnegative integer caps A,B,C,D respectively. Define
```
u=|a-b|, p=|b-c|, v=|u-p|,
s=|c-d|, q=|p-s|, w=|v-q|.
```
After the reflection followed by three non-reflections, the height is at most H=a-u-v-w (choose x at the reflection to be zero for the maximum). The exact nonnegative rectangular maximum is
```
L = min(A,B,floor((A+C)/2)),
H1 = min(L,D),
H2 = min(L,floor((2A+D)/3),2C),
R4 = max(H1,H2), with H2 rounded down to even when D=0.
```
For every positive maximizing height there is a trajectory of the required reflection/non-reflection form. The zero case is a cap bound. This is an unmarked rectangular theorem; it does not claim to preserve a specified four-bit chronological parity word.

## 1. A fourth-cut inequality involving two adjacent old ancestors

The usual bounds give H<=a,b and 2H<=a+c. Indeed a-u<=b and v>=0; also c>=b-p>=a-u-(u+v)=a-2u-v. For the next ancestor, s<=p+q and q<=v+w, hence
```
d >= c-s >= a-u-2p-q >= a-3u-3v-w >= 3H-2a.
```
These are the binomial cuts.

But the same last two differences supply a genuinely different joint constraint:
```
H <= b-v-w <= b-q <= c+s = max(d,2c-d).
```
The first step uses a-u<=b, the second q<=v+w, and the third b<=c+p<=c+s+q. This is not a single weighted average of individual ancestor caps: if d<H then 2c>=H+d. Also H≡d mod 2, because absolute differences have their linear parity and 1+D+D²+D³ over F2 collapses to the fourth ancestor (or expand the four terms directly).

## 2. Exact normal form for every feasible positive height

Given any a,b,c,d attaining an integer H>0, we construct a point attaining the same H at componentwise no greater ancestor heights, with v=w=0.

* If d>=H, choose t=max(0,H-c). Then t<=H, a>=H+t by 2H<=a+c and a>=H, b>=H, and c>=H-t. The new ancestor vector (H+t,H,H-t,H) is dominated by the original one. It has u=p=s=t, v=q=w=0 and attains H.
* If d<H, put t=(H-d)/2; this is an integer by the parity identity. The inequalities 2a+d>=3H and 2c>=H+d imply a>=H+t and c>=H-t. Again b>=H. The vector (H+t,H,H-t,H-2t) is dominated by the original and attains H in exactly the same way.

Both new vectors have x initially zero at the reflection and all subsequent x heights remain positive since H>0. Thus this construction is feasible within any rectangular caps dominating the original vector; it is not just a necessary inequality test.

For the first form, feasibility is exactly H<=L and H<=D by choosing t=max(0,H-C). For the second form, feasibility is exactly
```
max(0,H-C,ceil((H-D)/2)) <= min(A-H,floor(H/2)),
H<=B.
```
Equivalently H<=L, 3H<=2A+D, H<=2C, with the additional even parity requirement if D=0. No such parity restriction is needed for D>=1, because the ceiling term then never exceeds floor(H/2) solely by parity. Taking the larger of the two feasible maxima proves the formula.

In contrast, the deeper-binomial-only bound would be L0=min(L,floor((2A+D)/3)). For (A,B,C,D)=(24,12,0,0), L0=12 but the exact R4 is zero. Scaling this example gives arbitrarily large absolute improvements. The new joint inequality is the reason, not additional sampling.

## 3. Replay and ledger insertion

Independently checked all 26^4=456,976 rectangular cap boxes A,B,C,D in 0..25. The formula agrees with brute-force maxima propagated by four-dimensional coordinate prefix maxima. It strictly tightens the simple one-ancestor binomial cuts in 23,656 boxes. The largest numerical gain on this grid is 12.

```js
const B=25,S=B+1,N=S**4,X=new Int16Array(N);
const idx=(a,b,c,d)=>((a*S+b)*S+c)*S+d;
for(let a=0;a<=B;a++)for(let b=0;b<=B;b++)for(let c=0;c<=B;c++)for(let d=0;d<=B;d++){
 let u=Math.abs(a-b),p=Math.abs(b-c),v=Math.abs(u-p),q=Math.abs(p-Math.abs(c-d)),w=Math.abs(v-q);
 X[idx(a,b,c,d)]=Math.max(0,a-u-v-w);
}
for(let j=0;j<4;j++){let stride=S**j;for(let i=0;i<N;i++)if(Math.floor(i/stride)%S)X[i]=Math.max(X[i],X[i-stride]);}
let strict=0;
for(let a=0;a<=B;a++)for(let b=0;b<=B;b++)for(let c=0;c<=B;c++)for(let d=0;d<=B;d++){
 let L=Math.min(a,b,Math.floor((a+c)/2)),
 old=Math.min(L,Math.floor((2*a+d)/3)),h1=Math.min(L,d),h2=Math.min(old,2*c);
 if(d===0)h2-=h2%2;
 let h=Math.max(h1,h2);if(h!==X[idx(a,b,c,d)])throw Error([a,b,c,d,h,X[idx(a,b,c,d)]]);
 if(h<old)strict++;
}
console.log({cases:N,strict});
```

At each eligible candidate last reflection r<=t-4 in the suffix ledger, keep the minimum of the existing two- and three-tick branch bounds and
```
R4(A(r),B(r),C(r),D(r))-Q(r+4,t),
```
where Q counts the mandatory subsequent predecessor odd charges. Apply to the same branch, without mixing parity words. This is a valid cap-only refinement; a wider certified prime anchor would require a separate exact replay.

## Archive dictionary

The two normal forms are repeated-reflection walks in a short Ferrers corridor (one predecessor pulse and two zero ticks). The extra inequality uses the same ancestor pair twice, not two unrelated minimum costs, as in the [shared source diamond](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-gilbreath-shared-diamond-nine-mixed-source-certificate.md). It also mirrors the [conditional Lucas seam](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md) in that the case d<H exposes an extra parity restriction. The [Crt/Prym gluing atlas](https://github.com/eliottcassidy2000/math/blob/2cfca18a8d81ba8527e656079bd8eac898ca21bf/research/riesel-odd-prym-composite-clock-crt-integral-smith-law.md) likewise keeps a named joint seam beyond independent factor bounds. These are separate mathematical models linked by the precise operation of retaining an overlap.

The exact one-pulse normal form is specific to four ticks. It is not an unrestricted proof of Gilbreath.
