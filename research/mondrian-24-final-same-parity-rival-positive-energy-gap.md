# The last same-parity Mondrian rival forces a large positive area error

Fix the published 24-tile contact diagram and outside rectangle. Use the **normalized** tile area A=4,435,200 (width times half-height). The last nontrivial mod-four word in the [high-bit lift census](https://github.com/eliottcassidy2000/math/blob/3b610fbb82b437f6f364c52d74f2e40b80babb18/research/ramanujan-mondrian-24-mod4-certification-by-lift-depth.md) differs from the published report on U={11,12,14,18}. Those are precisely the odd widths. In that word each of the four width residues shifts by 2 mod 4, and all half-height residues mod 4 are unchanged. There are two distinct geometric scales:

* **Without any area congruence**, the sharp maximum error for this exact competing word is 11,264 in full area, or 5,632 in normalized area. The layouts obtained by moving vertical cut 12,663 by ±2 both realize it.
* **With each normalized area required to match mod 1024**, any positive integer realization of the competing word has normalized maximum error at least **1,026,048** (over 23.1 percent of A), using the exact integer certificate below. A separate square-root proof gives 965,632 directly and applies without enumerating the local integer sets. This is a lower bound, not an attaining realization. It concerns the *same-parity* competitor rather than the other placement treated in the [earlier mod-1024 energy bound](https://github.com/eliottcassidy2000/math/blob/08fd24e51e7592f08ed319e350e69823c01bca8a/research/fermat-mondrian-24-mod1024-rival-positive-area-energy-gap.md).

## The small exact threshold

The lowest nonzero width change on a marked tile is two. Unchanged half-height residues require full-height changes divisible by eight. By the [two-axis cut–flow argument](https://github.com/eliottcassidy2000/math/blob/f6e0fda1a5a465a5af4665b9dad19901fa6174ad/research/mondrian-24-congruence-marked-area-threshold-and-axis-switch.md), a simultaneous same-sign width and height change has absolute full-area error at least min_i(2h_i+8w_i−16)=23824. Below this cap the width and height changes have disjoint tile supports. On every marked tile, therefore, the error is at least twice its published full height. The largest such height is 5632 at tile 14. The single vertical line 12663 meets exactly the four marked tiles, and translates by either sign of two without changing any horizontal contact. Both output layouts again have 24 nonsquare, pairwise noncongruent rectangles.

## Lifting the area moves the heights, not merely the widths

The four original full heights are (1536,4608,5632,2560). Their half-heights have valuation exactly 8 at 2; write a half-height as 256z. An odd width times its half-height has fixed normalized area mod 1024, so its corresponding competing half-height must also be 256 times an odd integer z'. With the width switched mod 4, the unit equation mod 4 forces z'≡−z mod 4. Hence the full-height shifts on the four tiles are all 1024 mod 2048. In particular their magnitudes are at least 1024, which is an entirely different scale from the two-unit width change geometrically allowed by the report alone.

For every tile set s_i=h'_i/h_i, r_i=w'_i/w_i and δ_i=r_i s_i−1. The fixed-boundary contact potential/flow identities give Σ s_i=24 and Σ (r_i−1)(s_i−1)=0. Define B=Σ(s_i−1)^2/s_i and ε=max |δ_i|. Pairing with (s−1)/s gives B=Σ δ_i(s_i−1)/s_i. Cauchy–Schwarz and Σ 1/s_i=24+B then give ε²≥B/(24+B).

Minimize B as a relaxation, keeping only positivity, Σ s_i=24, and the four required magnitude shifts. Pick one of the sixteen signs for those four shifts. At the minimum all four attain their endpoint bounds l_i=1±1024/h_i, while all twenty other ratios equal c=(24−Σ l_i)/20. To prove this, use g(s)=s+s^(−1)−2, whose derivative is strictly increasing on positive arguments. In every sign pattern c lies strictly below each plus endpoint and above each minus endpoint. On the four half-lines, the tangent inequality with common slope g'(c) is therefore valid at l_i, and for the other twenty it is valid at c. Sum and use conservation to cancel all the tangent terms. This proves the claimed constrained minimum without assuming those relaxed ratios are realizable in the contact graph.

The exact minimum B over the sixteen choices is 54656/107685, attained in the relaxation at signs (+,−,−,+). Consequently A sqrt(B/(24+B))>638000. Because each normalized area error is an integer multiple of 1024, the next feasible magnitude is at least 638976. This preliminary estimate is weaker than the square-root energy estimate below. It applies without the higher-bit no-solution certificate, since errors are allowed, but neither recovers exact equal areas nor proves sharpness in the congruence-constrained model.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const Q=(a,b=1)=>{a=BigInt(a);b=BigInt(b);const g=gcd(a,b);return b>=0n?[a/g,b/g]:[-a/g,-b/g];};
const add=([a,b],[c,d])=>Q(a*d+b*c,b*d), mul=([a,b],[c,d])=>Q(a*c,b*d);
const neg=([a,b])=>Q(-a,b), inv=([a,b])=>Q(b,a), lt=([a,b],[c,d])=>a*d<c*b;
const g=x=>add(add(x,inv(x)),Q(-2));
let best=Q(100),bits=-1;
for(let i=0;i<16;i++){
 const s=[1536,4608,5632,2560].map((h,k)=>Q(h+((i>>k&1)?1024:-1024),h));
 const c=mul(add(Q(24),neg(s.reduce(add,Q(0)))),Q(1,20));
 if(s.some((x,k)=>i>>k&1?!lt(c,x):!lt(x,c)))throw Error("tangent");
 const B=add(s.map(g).reduce(add,Q(0)),mul(Q(20),g(c)));
 if(lt(B,best)){best=B;bits=i;}
}
if(best.join()!=="54656,107685"||bits!==9||
 !lt(mul(Q(638000n**2n),add(Q(24),best)),mul(Q(4435200n**2n),best)))throw Error("energy");
```

This is the [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) distinction between observing a residue and imposing it as a requirement, made geometric: the same four small side-report errors can either be realized by one tiny cut change or force eight-bit-scale height movement, depending on the independent area congruence. Only these labeled contact graphs and this word are treated.


## Stronger bound: conserve the energy left on the twenty unmarked tiles

The [independent square-root energy test](https://github.com/eliottcassidy2000/math/blob/a0edc3b1396961574d14bcd313baf45853d350b9/research/mondrian-24-last-bit-rival-positive-energy-and-xor-complement.md) gives 935,936 by charging the four marked tiles. The other twenty also have to absorb the imbalance left by those four. This raises the lower bound without any more residue bits.

Write b_i=s_i and x_i=√(1+δ_i). From fixed-box cut–flow, Σb_i=Σx_i²=Σ(x_i²/b_i)=24, and hence

    G = Σ(x_i−1)² = Σ (b_i−x_i)²/b_i,       Σ x_i = 24−G/2.

Suppose every normalized relative area error is at most 87/400=0.2175. Then l=88459/100000≤x_i≤u=110341/100000 by squaring. By convexity, the chord of (√c−1)² on the allowed interval and Σx_i²=24 give G≤M=12[(l−1)²+(u−1)²]. Put R=24−Σ_U b_i>0 and T=Σ_U(b_i−x_i)−M/2. The sum of b_i−x_i on the complementary tiles is G/2−Σ_U(b_i−x_i). If T>0 its absolute value is at least T, so a second Cauchy–Schwarz bound gives

    G ≥ Φ = Σ_U (b_i−x_i)²/b_i + max(0,T)²/R.

The last term uses **actual conservation across the unmarked tiles**, not a sum of independent lower bounds on the four marked tiles. Work in each of the 16 sign sectors for the forced half-height shifts. The function Φ is convex: each summand is a quadratic perspective, as is the positive-part square in the residual term. At the candidate b_i=1±512/h_i for each normalized height h_i, take x_i=u on plus signs and x_i=l on minus signs. If the independently charged four terms there already exceed M, that sector is impossible by monotonicity regardless of the correction. Otherwise set z=max(0,T)/R. The partial derivatives of Φ at the candidate are

    ∂Φ/∂b_i = (1+z)² − (x_i/b_i)²,
    ∂Φ/∂x_i = 2(x_i/b_i−1−z).

In every remaining sign sector these signs point into the allowed domain: on plus indices they are nonnegative for b and nonpositive for x, with the signs reversed on minus indices. Thus convexity makes the candidate a global minimum within its sector. At this minimum Φ>M for every remaining sector. The exact rational certificate below checks the sign and value comparisons. Therefore some absolute normalized area error exceeds (87/400)A=964656. Rounding up to multiples of 1024 gives 965632; rounding to multiples of 8192 gives 966656. Neither rounded value is asserted attainable.

```js
// Reuse Q, add, neg, mul, inv, lt from the preceding block; place in the same scope.
const sub=(a,b)=>add(a,neg(b)), div=(a,b)=>mul(a,inv(b)), sq=x=>mul(x,x);
const sum=a=>a.reduce(add,Q(0)), pos=x=>lt(x,Q(0))?Q(0):x;
const one=Q(1), low=Q(88459,100000), high=Q(110341,100000), eps=Q(87,400);
if(lt(sub(one,eps),sq(low))||lt(sq(high),add(one,eps)))throw Error("root bracket");
const M=mul(Q(12),add(sq(sub(low,one)),sq(sub(high,one))));
for(let t=0;t<16;t++){
 const b=[768,2304,2816,1280].map((h,i)=>Q(h+((t>>i&1)?512:-512),h));
 const x=b.map((_,i)=>(t>>i&1)?high:low);
 const L=sum(b.map((v,i)=>div(sq(sub(v,x[i])),v)));
 if(lt(M,L))continue;
 const R=sub(Q(24),sum(b)),T=pos(sub(sum(b.map((v,i)=>sub(v,x[i]))),mul(Q(1,2),M))),z=div(T,R);
 for(let i=0;i<4;i++){
  const u=div(x[i],b[i]),h=add(one,z);
  if((t>>i&1)?lt(h,u):lt(u,h))throw Error("tangent direction");
 }
 if(!lt(M,add(L,div(sq(T),R))))throw Error("energy survives");
}
```


## Integer improvement at mod 1024: 1,026,048

The concurrent [separable integer certificate at mod 8192](https://github.com/eliottcassidy2000/math/blob/83a6b9d3c6ca73dc4ddbe545f61ca92df4ed1e9a/research/mondrian-24-last-mod4-rival-area-defect-separable-dual.md) gives the stronger bound 1,032,192 at that precision. Its method works even at the lower precision if the price is retuned. Write (w,h) for a published tile and (x,y) for its candidate, with heights normalized. At **mod 1024**, use the integer price

    500 xh + 507 yw − 507 xy.

The required total is 24·500A by the three conserved crossed-area totals, and the sum of independent tile minima under error cap 1,025,024 exceeds that by exactly **423,232**. Rounding to the next multiple of 1024 gives **1,026,048** (over 23.1% of A). At fixed y the feasible x form one arithmetic progression intersected with an interval: the period is 1024/gcd(y,1024) and is at least 4 whenever gcd(y,1024) divides A. The price is affine on that progression, so only its correct endpoint is needed. This is an uncalibrated upper relaxation of the local feasibility sets, not a construction attaining the resulting lower bound.

```js
const W=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960];
const H=[5775,3465,315,3150,350,2800,400,2400,576,2880,768,2304,1056,2816,2310,660,2640,1280,1650,2475,1980,880,825,495];
const A=4435200n,E=1025024n,U=new Set([11,12,14,18]);
const ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b;
const floor=(a,b)=>a>=0n?a/b:(a-b+1n)/b;
function inv(a,m){let v=1n;for(let q=2n;q<=m;q*=2n)if(a*v%q!==1n)v+=q/2n;return v;}
let total=0n;
for(let i=0;i<24;i++){
 const w=BigInt(W[i]),h=BigInt(H[i]),mark=(w+(U.has(i+1)?2n:0n))%4n;
 if(w*h!==A)throw Error("fixture");
 let best=null;
 for(let y=h%4n||4n;y<=6600n;y+=4n){
  const g=y&-y;if(A%g)continue;
  const p=1024n/g,k=(A/g*inv(y/g,p))%p;if(k%4n!==mark)continue;
  const lo=ceil(A-E,y),hi=floor(A+E,y),limit=hi<16128n?hi:16128n;
  const x0=k+p*ceil(lo-k,p),x1=k+p*floor(limit-k,p);if(x0>x1)continue;
  const slope=500n*h-507n*y,x=slope<0n?x1:x0,d=slope*x+507n*y*w;
  if(best===null||d<best)best=d;
 }
 if(best===null)throw Error("local piece impossible");
 total+=best;
}
if(total-24n*500n*A!==423232n||E+1024n!==1026048n)throw Error("dual price");
```
