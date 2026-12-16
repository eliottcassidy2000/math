# Exact first-source paired-read fault curve under a left-boundary budget

The [first-source blindness threshold](https://github.com/eliottcassidy2000/math/blob/99d6051e774404ea588ea35bb09f62ee084c6419/research/gilbreath-mixed-first-source-sharp-multimark-blindness.md) is the zero end of an exact curve. At dyadic width P>=8 put t=P/4−1. With q<=2t negative reference gates allowed on the left boundary, let q=2m+e, e in {0,1}, and s=t−m. The least possible number of distinct mixed experiments detecting a flip of source 1 is

* **s** among two-source earlier masks;
* **s(s+1−e)** among all earlier masks.

Both minima are attained by the same reference. These are distances for the named singleton difference, not global code distances. The [global single-sign distance calculation](https://github.com/eliottcassidy2000/math/blob/76e574453d3f3f18f050aa5757d4fffa9ef89495/research/ramanujan-gilbreath-mixed-reference-pair-error-distance.md) counts graph cuts instead.

## Reduction to suffix bits

An invisible earlier gate whose mask sees source 1 must start at i=1 and have odd height. An invisible later witness must also have index 1. At eligible later height w=2j+1, 1<=j<=2t, this gives exactly j choices of earlier odd height 1,3,...,2j−1, all with unit bridge. Of these, only height 1 gives a two-source mask. Unsigned activation is 1 for even j and 0 for odd j. Each useful negative boundary height is 2b+2, for 1<=b<=2t, and flips activation exactly on the prefix j<=b. Other boundary marks leave this coordinate unchanged. Thus the selected prefix endpoints generate a union of disjoint flipped intervals; an initial interval costs one endpoint and any other interval costs two.

## Optimize the two counts

For the unweighted objective a noninitial interval removes at most one net active position; an initial one removes none. Isolate the m largest even indices to attain the maximal removal m. If e=1, also flip the even-length initial interval ending immediately before those singletons (if s>0); this changes no count.

For the weighted objective an active j contributes j. The gain on a flipped interval [l,r] is the alternating sum with positive terms at even j. If r is odd the gain is negative, so discard such an interval. If r is even and l>1, the gain is at most r, attained by isolating r with two endpoints. Thus every noninitial interval can be replaced by a singleton, and the m largest even indices are the best such choices. If an initial interval ends at even r it gains r/2. With k noninitial singletons, the best total gain including an initial interval is sum of the k largest even indices plus t−k: after fixing k, choose the highest available even endpoint below them. More explicitly, if the prefix ends at 2a then a<=t−k and the top k singleton gains are an upper bound regardless of a. This bound is attained at a=t−k. Both optima increase with k. For even q=2m, the initial option can use at most m−1 singletons; replacing that initial interval by the next largest singleton is strictly better when m<=t. For odd q=2m+1, use the m singletons and the additional prefix to earn the extra t−m. Subtracting from the all-positive total t(t+1) gives the formula.

For example at P=32, q=3 leaves at least six two-source pair witnesses and 36 witnesses if all earlier masks are allowed. A one-sign reference does not reduce the two-source count but can reduce the larger total from t(t+1) to t². Complete blindness still needs 2t marks.

## All subset checks for t up to 7

```js
for(let t=1;t<=7;t++){
 const A=Array(2*t+1).fill(Infinity),B=[...A];
 for(let m=0;m<2**(2*t);m++){
  let q=0,f=0,n=0,w=0;
  for(let j=2*t;j>0;j--){
   const b=(m>>(j-1))&1;q+=b;f^=b;
   if(f^(1-j%2)){n++;w+=j;}
  }
  A[q]=Math.min(A[q],n);B[q]=Math.min(B[q],w);
 }
 for(let q=0;q<=2*t;q++){
  const s=t-(q>>1);
  if(A[q]!==s||B[q]!==s*(s+1-(q&1)))throw Error("curve");
 }
}
```

Distinct paired experiments may reuse gates. Their fault counts do not apply to a fault in a reused raw read. The references and edits here are frozen; no consecutive-prime assumption is used.
