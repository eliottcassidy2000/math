# A 51-pin degree-57 Moore repair is impossible

**Conditional on the ground graph**, the lasting imposed-pin cost lies in **52–56**. The key is to keep the second moment of the overlap marks, not only the returned degree. A shared deletion with t moved neighbors returns t−1 degree units to each surviving neighbor. When several shared deletions touch the same survivor, the square of their sum is at least the sum of their squares. This supplies a large forced degree-dispersion charge in the [pentagon endpoint inequality](https://github.com/eliottcassidy2000/math/blob/87166b479c96505316047a2dd455b1ae567df10f/research/moore-ferrers-pentagon-occupancy-integer-degree-screen.md).

## Marked overlap enforces a second moment

The previous [51-budget screen](https://github.com/eliottcassidy2000/math/blob/87166b479c96505316047a2dd455b1ae567df10f/research/moore-ferrers-pentagon-occupancy-integer-degree-screen.md) leaves only 51 moved vertices and a remainder of size 716<=m<=777. Put E=sum of degrees in the remainder and for each survivor x let z_x=deg(x)−6. Every survivor is distance two from each moved center and has exactly one neighbor in that center's star. If w lies in t_w moved stars, counting those stars separately overcharges t_w−1 units each time a survivor is adjacent to w. Since all pins are moved, this is an equality:

    z_x = sum_(w~x deleted) (t_w−1).

Here w ranges only over the open moved-neighborhood union; no moved center is adjacent to a survivor. Let D=sum_w(t_w−1)=m−292. Every pair of moved centers has exactly one common neighbor, so

    sum_w (t_w−1)^2 = 51*50 − D = 2550−D.

Every w in the open union has at least six surviving neighbors: each moved star deletes at most one neighbor of w, whether the center itself is a neighbor (triangle exclusion) or is nonadjacent (unique common neighbor). The marks are nonnegative. Squaring the displayed identity and summing therefore gives

    sum_x z_x² >= 6(2550−D).

In particular, with P(d)=(d−9)(d−10), the compulsory penalty is

    sum_x P(deg x) >= 6(2550−D) − 7(E−6m) + 12m
                     = 17052+48m−7E.

Also E>=6m+6D=12m−1752, by the first-moment double count.

## Spend that penalty in the endpoint inequality

All residual degrees lie in [6,29]. Indeed every survivor starts at least 25*deg(x) nonbacktracking three-edge paths, since all successor degrees are at least six. Their endpoints and its immediate neighbors are distinct in a hexagon-free remainder. Hence 1+26 deg(x)<=m<=777.

At threshold j=9, the endpoint inequality uses the charge C(d,e)=2(d−1)(e−1)+[d<=9<e](e−d) for an edge of degrees d<=e. On [6,29] the original endpoint certificate has this stronger version:

    C(d,e) >= 468 −1530/d −1530/e + 8(P(d)/d + P(e)/e).

The 300 inequalities are checked by exact integer arithmetic below. Summing over edges and counting roots and neighbors as in the endpoint proof yields

    m² >= 235E−1529m+8 sum_x P(deg x)
       >= 179E−1145m+136416.

The first moment yields a lower bound 1003m−177192 for the last expression. For 716<=m<=774 it is strictly above m²: the difference is concave and positive at both endpoints. For m=775,776,777 also use the [zero-cut mover spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/9c1dfd564ee17cddeabc2bf5165985a053b11bc0/abstract-concepts/moore-independent-mover-schur-complement.md): E>=8m²/349−8m. This again makes the last expression strictly exceed m² (checked exactly below). So no size at budget 51 survives.

The 56-pin rooted star witness still applies. This never assumes the hypothetical graph exists; it does not tighten the separate hidden-color observation interval.

```js
const P=d=>(d-9)*(d-10);
let edgeChecks=0;
for(let d=6;d<=29;d++)for(let e=d;e<=29;e++){
 const C=2*(d-1)*(e-1)+(d<=9&&e>9?e-d:0);
 if((C-468)*d*e+1530*(d+e)<8*(P(d)*e+P(e)*d))
   throw Error([d,e]);
 edgeChecks++;
}
for(let m=716;m<=777;m++){
 const E349=Math.max(349*(12*m-1752),8*m*m-2792*m);
 if(179*E349+349*(-1145*m+136416-m*m)<=0)throw Error(m);
}
console.log({edgeChecks,rejectedSizes:62});
```
