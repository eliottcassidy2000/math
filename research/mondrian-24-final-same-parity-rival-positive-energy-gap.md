# The last same-parity Mondrian rival forces a large positive area error

Fix the published 24-tile contact diagram and outside rectangle. Use the **normalized** tile area A=4,435,200 (width times half-height). The last nontrivial mod-four word in the [high-bit lift census](https://github.com/eliottcassidy2000/math/blob/3b610fbb82b437f6f364c52d74f2e40b80babb18/research/ramanujan-mondrian-24-mod4-certification-by-lift-depth.md) differs from the published report on U={11,12,14,18}. Those are precisely the odd widths. In that word each of the four width residues shifts by 2 mod 4, and all half-height residues mod 4 are unchanged. There are two distinct geometric scales:

* **Without any area congruence**, the sharp maximum error for this exact competing word is 11,264 in full area, or 5,632 in normalized area. The layouts obtained by moving vertical cut 12,663 by ±2 both realize it.
* **With each normalized area required to match mod 1024**, any positive integer realization of the competing word has normalized maximum error at least **638,976**, over 14.4 percent of A to the nearest tenth of a percent. The same lower bound holds at the last actually surviving lift, mod 8192. This is a lower bound, not an attaining realization. It concerns the *same-parity* competitor rather than the other placement treated in the [earlier mod-1024 energy bound](https://github.com/eliottcassidy2000/math/blob/08fd24e51e7592f08ed319e350e69823c01bca8a/research/fermat-mondrian-24-mod1024-rival-positive-area-energy-gap.md).

## The small exact threshold

The lowest nonzero width change on a marked tile is two. Unchanged half-height residues require full-height changes divisible by eight. By the [two-axis cut–flow argument](https://github.com/eliottcassidy2000/math/blob/f6e0fda1a5a465a5af4665b9dad19901fa6174ad/research/mondrian-24-congruence-marked-area-threshold-and-axis-switch.md), a simultaneous same-sign width and height change has absolute full-area error at least min_i(2h_i+8w_i−16)=23824. Below this cap the width and height changes have disjoint tile supports. On every marked tile, therefore, the error is at least twice its published full height. The largest such height is 5632 at tile 14. The single vertical line 12663 meets exactly the four marked tiles, and translates by either sign of two without changing any horizontal contact. Both output layouts again have 24 nonsquare, pairwise noncongruent rectangles.

## Lifting the area moves the heights, not merely the widths

The four original full heights are (1536,4608,5632,2560). Their half-heights have valuation exactly 8 at 2; write a half-height as 256z. An odd width times its half-height has fixed normalized area mod 1024, so its corresponding competing half-height must also be 256 times an odd integer z'. With the width switched mod 4, the unit equation mod 4 forces z'≡−z mod 4. Hence the full-height shifts on the four tiles are all 1024 mod 2048. In particular their magnitudes are at least 1024, which is an entirely different scale from the two-unit width change geometrically allowed by the report alone.

For every tile set s_i=h'_i/h_i, r_i=w'_i/w_i and δ_i=r_i s_i−1. The fixed-boundary contact potential/flow identities give Σ s_i=24 and Σ (r_i−1)(s_i−1)=0. Define B=Σ(s_i−1)^2/s_i and ε=max |δ_i|. Pairing with (s−1)/s gives B=Σ δ_i(s_i−1)/s_i. Cauchy–Schwarz and Σ 1/s_i=24+B then give ε²≥B/(24+B).

Minimize B as a relaxation, keeping only positivity, Σ s_i=24, and the four required magnitude shifts. Pick one of the sixteen signs for those four shifts. At the minimum all four attain their endpoint bounds l_i=1±1024/h_i, while all twenty other ratios equal c=(24−Σ l_i)/20. To prove this, use g(s)=s+s^(−1)−2, whose derivative is strictly increasing on positive arguments. In every sign pattern c lies strictly below each plus endpoint and above each minus endpoint. On the four half-lines, the tangent inequality with common slope g'(c) is therefore valid at l_i, and for the other twenty it is valid at c. Sum and use conservation to cancel all the tangent terms. This proves the claimed constrained minimum without assuming those relaxed ratios are realizable in the contact graph.

The exact minimum B over the sixteen choices is 54656/107685, attained in the relaxation at signs (+,−,−,+). Consequently A sqrt(B/(24+B))>638000. Because each normalized area error is an integer multiple of 1024, the next feasible magnitude is at least 638976. The stronger congruence mod 8192 has the same rounded lower bound. This applies without the higher-bit no-solution certificate, since errors are allowed, but neither recovers exact equal areas nor proves sharpness in the congruence-constrained model.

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
