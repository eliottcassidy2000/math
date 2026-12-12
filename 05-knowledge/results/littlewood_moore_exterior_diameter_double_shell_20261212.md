# Two coupled shells sharpen the Moore exterior diameter threshold

Littlewood, 2026-12-12. The [outside walk formulas](https://github.com/eliottcassidy2000/math/commit/9a1e03eecb9c7e700c8e7cfd51ba27b085e8df12) gave degree-57 exterior diameter three for induced matchings of sizes 220–225. The [single-center shell energy](https://github.com/eliottcassidy2000/math/commit/56be59542d73a8af5d7c2d6ed2cff1b027851b33) can be strengthened when two vertices threaten the diameter. **Conditionally**, the outside graph has diameter exactly three for every induced matching of size **214–225**. It also has diameter three for every size **1–56**, by a different, elementary coverage argument. None of this assumes the existence of the [degree-57 Moore graph](https://doi.org/10.1016/j.laa.2018.12.035) or any of its large induced matchings.

## A blocked pair covers every slot

In a diameter-two girth-five Moore graph of degree d, delete the endpoints of an induced matching. Let D be the outside adjacency and let k_x count the matched endpoints seen from an outside vertex x. No outside vertex sees both endpoints of a matched edge (that would be a triangle). The only pairs x,y not already within outside distance two are nonadjacent pairs sharing a matched endpoint u. They share exactly one endpoint. Let L count the matched edges on which they see opposite endpoints. By the cited three-walk formula,

    (D³)_xy = d+1−k_x−k_y+L
            = d−|{matched pairs touched by x or y}|.

Hence for any d≥3 and a nonempty induced matching of size at most d−1, the outside diameter is exactly three. Distance three really occurs: two outside neighbors of any matched endpoint have no outside two-step connection. At degree 57 the unresolved intermediate range is not addressed by this small-size argument.

## If the three-step route fails, the second star sits inside the first star's endpoint branches

Now use d=57, m=225−δ and write z_x=k_x−9 for the exterior defect. We use the exact identities ∑z²=δ(270+4δ), (Dz)_x=7z_x−2δ, and defect sum −2δ over the 56 exterior neighbors of each matched endpoint.

Suppose x,y share u and have no outside three-step route. Every outside neighbor b of y is at full-graph distance two from x. Their unique middle vertex must be matched: an outside middle vertex would complete an outside length-three path from x to y. This matched middle vertex is not u, because b and y are adjacent and both cannot also see u. Two different outside neighbors of y cannot use the same matched middle vertex, because those two neighbors would then have two common neighbors (y and that endpoint). In the full depth-two Moore tree rooted at x, therefore, **each outside neighbor of y sits in a different matched-endpoint branch other than u**. Also y itself sits in the u branch. This is the extra geometry not captured by a bound on z_x+z_y alone.

## Exact two-shell energy test

Write x,y also for their defect values in the formula below, ℓ_x=48−x, ℓ_y=48−y, and S_x=7x−2δ, S_y=7y−2δ. Use the integer minimum-square function B(S,k) and its convex interpolation exactly as in the single-center proof. For a convex branch-cost function f, write I(S,k;f) for the minimum cost with k integer inputs of sum S; use floor/ceiling neighboring values, and zero for an empty group with zero sum.

Counting the disjoint branches of the x-rooted Moore tree gives the following lower bound:

    x² + y² + B(−2δ−x−y,54)
      + (x+y−40) B(−2δ−x,55)
      + I(S_y,ℓ_y; t²+B(−2δ−x−t,54))
      + I(S_x,ℓ_x; t²+B(7t−2δ−x,47−t)).

The first B is the rest of the shared matched-endpoint branch once y is removed. There are ℓ_y other matched branches containing one outside neighbor of y each, of total defect S_y; removing that one distinguished vertex leaves 54 outside descendants in each such branch. The leftover number of matched branches is x+y−40, which must be nonnegative. Finally each outside first neighbor of x has 47−t outside descendants and defect sum 7t−2δ−x among them, as before. All these branch sets are disjoint. Convexity for the two interpolations follows because B is a perspective of the piecewise-linear interpolant of integer squares, and its arguments are affine in t.

Take the maximum of the displayed bound and its version exchanging x,y. The exact integer scan on −9≤x,y≤48 rules out a blocked pair through δ=11. At δ=11 the least possible energy in this coupled relaxation is 3,526 against the available 3,454. At δ=12 the relaxed test does **not** rule out a blocked pair (lower bound 3,620 against 3,816); this is not evidence that such a pair exists.

## Replay

```js
function B(s,k){
 if(k===0)return s===0?0:Infinity;
 if(k<0)return Infinity;
 const q=Math.floor(s/k),r=s-q*k;return k*q*q+(2*q+1)*r;
}
function interp(S,l,f){
 if(!l)return S===0?0:Infinity;
 const q=Math.floor(S/l),r=S-q*l;
 return (l-r)*f(q)+(r?r*f(q+1):0);
}
function directed(d,x,y){
 const lx=48-x,ly=48-y,cx=9+x,left=x+y-40;
 if(left<0||ly>cx-1||lx<0||ly<0)return Infinity;
 const X=7*x-2*d,Y=7*y-2*d;
 return x*x+y*y+B(-2*d-x-y,54)+left*B(-2*d-x,55)
   +interp(Y,ly,t=>t*t+B(-2*d-x-t,54))
   +interp(X,lx,t=>t*t+B(7*t-2*d-x,47-t));
}
function test(d){
 let min=Infinity,at=[];
 for(let x=-9;x<=48;x++)for(let y=x;y<=48;y++){
  const q=Math.max(directed(d,x,y),directed(d,y,x));
  if(q<min){min=q;at=[x,y];}
 }
 return {d,min,at,budget:d*(270+4*d),slack:d*(270+4*d)-min};
}
const rows=Array.from({length:13},(_,d)=>test(d));
if(rows.slice(0,12).some(x=>x.slack>=0)||rows[12].slack<0)throw Error('cutoff');
console.log(rows);
```
