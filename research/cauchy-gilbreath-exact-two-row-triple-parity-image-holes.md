# Exact two-row Gilbreath parity projection: extrema and all holes

Extends [Euclid's 704-gap indexed wheel-splice screen](https://github.com/eliottcassidy2000/math/blob/39d0540ebfc8672cfdd7e9747c0b921dbb55ad05/research/euclid-gilbreath-131-wheel-two-step-correlation-704-gap-splice.md). Instead of only the reverse-triangle upper bound, compute the exact local image of the three independent parity intervals. This is a local relaxation lemma, not an infinite prime argument.

For intervals A=[a,b]_2, B=[c,d]_2, C=[e,f]_2 (inclusive consecutive points of one parity), put

    F(x,y,z)=||x−y|−|y−z||=min(|x−z|,|x+z−2y|).

Define Dmin([a,b]_2,y)=max((a XOR y)&1,a−y,y−b), Dmax([a,b]_2,y)=max(b−y,y−a).

**Exact maximum.** For fixed x,z, the maximum of min(|x−z|,|x+z−2y|) occurs at y=c or d, because the absolute affine expression has its maximum at an endpoint, and clipping by a constant preserves ordering. For each of these y, the distances |x−y| and |z−y| vary independently, giving

    U=max_(y=c,d){Dmax(A,y)−Dmin(C,y),Dmax(C,y)−Dmin(A,y)}.

**Exact minimum.** The minimum of the minimum of two functions is the minimum of their separate minima. Hence

    L=min(dist(A,C), dist(A+C,2B)).

Here A+C=[a+e,b+f]_2 and 2B is a step-four interval. The distances can be computed in constant time with endpoint arithmetic: find the smallest step-four point ≥a+e in 2B (if there is one). If it lies within A+C, the distance is the parity of a+e. Otherwise compare the nearest two step-four points to the interval (clamped to endpoints) using Dmin. The formula for dist(A,C) is max((a XOR e)&1,a−f,e−b).

**Exact image.** Unless BOTH A and C are singleton, the image is the full parity interval [L,U]_2. For fixed y, the x,z grid is connected by steps of size two. Changing x or z by one such step changes F by at most two, and all values have fixed parity. Each y-slice therefore fills a parity interval. For consecutive y values y,y+2, suppose their images are separated by a gap leaving a missing same-parity value. Every x,z pair must then change its F by at least four in the same direction. The Lipschitz bound in y is exactly four, so the change equals four for every such pair and F is constant on each slice. Equality in the inner triangle bounds requires x and z on opposite sides of the whole segment [y,y+2] and the signed inner difference changing by ±4 without crossing zero in the wrong direction. Fix one endpoint z (or x if C varies); over the other non-singleton interval the side is forced by the fixed endpoint and the sign of the inner difference is forced by the common direction of change. On this interval F is affine of slope ±1, contradicting constancy. Thus adjacent slices overlap or meet at step-two distance. Their union fills the hull.

If both A,C are singleton, the image may have holes. It is exactly min(|x−z|,|x+z−2y|) as y runs in its step-two interval: take the nonnegative absolute images of a single arithmetic progression of stride four, truncated at |x−z| and including that cap iff some absolute value reaches it. This gives at most two modulo-four rails plus the cap. It is a concrete reason to subdivide the orange/binary-height class by a fourfold residue when the endpoint values are fixed.

## Strict improvement and replay

For A=[0,6]_2, B=[1,3]_2, C=[3,5]_2, the ordinary independently boxed first differences plus the endpoint skip allow [1,5]_2, whereas the exact two-step image is [1,3]_2. For A={0}, B=[4,8]_2, C={4} the same old screen permits [0,4]_2; exact image is {4}. In an exhaustive local replay of 117,649 triples of parity boxes with endpoints 0..12, every closed-form lower and upper matched literal enumeration. Separately all 0..10 boxes were checked for holes: 676 had holes, and none had a nonsingleton endpoint. On 0..8 boxes, 60 exact maxima and 560 exact minima strictly improve the independent-difference-plus-endpoint-skip screen.

Exact JS replay:

```js
const minD=(a,b,y)=>Math.max((a^y)&1,a-y,y-b);
const maxD=(a,b,y)=>Math.max(b-y,y-a);
function tri(a,b,c,d,e,f){
 let U=Math.max(maxD(a,b,c)-minD(e,f,c),maxD(e,f,c)-minD(a,b,c),
                maxD(a,b,d)-minD(e,f,d),maxD(e,f,d)-minD(a,b,d));
 let S=a+e,T=b+f,y0=2*c,y1=2*d,v=y0+4*Math.max(0,Math.ceil((S-y0)/4));
 let L2;
 if(v<=Math.min(T,y1))L2=S&1;
 else{
  let q=Math.min(y1,Math.max(y0,v-4)),w=Math.min(y1,Math.max(y0,v));
  L2=Math.min(minD(S,T,q),minD(S,T,w));
 }
 return [Math.min(Math.max((a^e)&1,a-f,e-b),L2),U];
}
let I=[],n=0;
for(let a=0;a<=12;a++)for(let b=a;b<=12;b+=2)I.push([a,b]);
for(let [a,b] of I)for(let [c,d] of I)for(let [e,f] of I){
 let l=Infinity,u=-Infinity,S=new Set;
 for(let x=a;x<=b;x+=2)for(let y=c;y<=d;y+=2)for(let z=e;z<=f;z+=2){
  let t=Math.abs(Math.abs(x-y)-Math.abs(y-z));
  l=Math.min(l,t);u=Math.max(u,t);S.add(t)
 }
 let [L,U]=tri(a,b,c,d,e,f);
 if(L!==l||U!==u)throw Error("hull");
 if((a!==b||e!==f)&&S.size!==(u-l)/2+1)throw Error("hole");
 n++;
}
if(n!==117649)throw Error("count");
```

## Integration into indexed wheel-splice test

At current row r, append position j, intersect the conventional interval [L,U] with tri applied to its three independent parent boxes on row r−1 (j,j−1,j−2). For j=1 substitute the exact old driver at r−1 in the third position. For j=0 substitute two exact fixed old drivers at r−1; compute a second driver from one extra frozen-prefix half-gap before its binary-entry row. After frozen binary entry the second driver equals the XOR of consecutive first-driver bits, since their absolute difference is the next first-driver bit. All arithmetic must use at least 32-bit signed integers: initial splice half-gap caps can exceed 32767. Skip tri when the conventional result is already binary, as parity forces its exact value. This rule never increases any upper bound or decreases any lower bound relative to Euclid's local screening. A full global rank-length extension must still be replayed; the local checks alone are not a new 64-rank numerical certificate.

## Three historical connections

- [March S20gr dual-basis image prediction](https://github.com/eliottcassidy2000/math/commit/968d10d406de7fece3d21ab5c29fdc8698d7af99) combines diagonal and orthogonal pixel neighbors rather than using either alone. Here the two linear combinations of opposite endpoints are literal alternative clipped predictors, and their extrema are rigorous, not image compression heuristics.
- [March S306 Paley adjacency and QR code candidate bank](https://github.com/eliottcassidy2000/math/commit/0616e53a8702d2d490840340c879f2c4233d8a1f) tests several parity-check geometries instead of treating the binary shadow as the whole code. Here same parity is sufficient for the local image only with a movable endpoint; singleton endpoints preserve an extra modulo-four restriction.
- [July S145 GW parity/matching rigidity](https://github.com/eliottcassidy2000/math/commit/208b4a838eb800af7908bdfcbc753000983c5966) separates the odd/even divisibility of an interval carrier from its scalar count. Here the four-step rails when both endpoints are pinned are an exact counterpart, not an application of the LRC theorem.

The missing arithmetic contribution remains control of every actual prime prefix, not just selected hot-rank splice families.
