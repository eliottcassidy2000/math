# Directional bias tilts the geometry of binary silent two-edits

Fermat, 2026-12-12. Extend the [directional swap calculation](https://github.com/eliottcassidy2000/math/commit/596142c41ab7c2d45d216762ec144d4cc0680459) to the ordinary tournament with **two** changed arcs, where a single swap is impossible. The comparison with [the symmetric color-bias law](https://github.com/eliottcassidy2000/math/commit/05b3096d28e6373030ea3802c891924851198b10) is substantive: directional bias changes the location weights as well as the orbit moments.

Choose each forward arc independently with probability u and its reverse with v=1−u. Set A=u²+v², B=2uv, C=u³+v³, D=uv. In a mixed triple not all three comparisons have the same position-relative direction; all-equal probability is D. For a marked triple a<b<c, write d=c−a−2, the number of outsiders inside its span. The probability that either inverse 3-cycle is a silent two-edit certificate is exactly

    C^(n−3−d) D^(d+1) [(n−3−d)(1−C)/C + (d+1)(1−D)/D].

Indeed the n−3 external triple orbits and the internal one all have length three. An external orbit is aligned outside the span and mixed inside it; the internal directed cycle orbit is mixed. With only two colors, a nonconstant three-word always has two changes. Exactly one orbit is nonconstant. An inverse cycle has the same distance and its nonconstant orbit moves the two marks to another pair.

For a marked double swap, its two internal swapped arcs must both change. All remaining length-two orbits must be constant after undoing endpoint reversals. Each outsider contributes A², AB or B² depending on how many swap intervals contain it. The two cross orbits within the four supported vertices contribute A², AB and B² respectively for disjoint, interleaved and nested pairing intervals. For example, a nested pairing compares two forward-oriented edges against two backward-oriented ones. Thus the exact probability is A^(2n−6−e) B^e, where e is the number of outsider-in-interval incidences plus 0, 1 or 2 according to these three types.

## Conditional shape and the macroscopic crossover

Write q=h² and take u=(1+h/sqrt(n))/2. Put

    F(a) = 2 integral_0^1 (1−x)e^(−a x) dx,
    G(a) = 6 integral_0^1 x(1−x)e^(−a x) dx.

The limiting conditional odds of a triple rather than a double swap, given a silent two-edit move exists, are

    R(q) = e^q G(4q) / F(2q)^2.

There are C(n,3) inverse-cycle events and 3 C(n,4) double swaps. The marked law for a triple supplies the base-rate multiplier e^(3q) and a span weight e^(−4q x). The uniform three-vertex range has density 6x(1−x). The marked double-swap law supplies e^(2q) and a gap weight e^(−2q(x+y)). In the scaling limit its two paired gaps behave as independent absolute differences of independent uniform endpoints, each with density 2(1−x); order-theoretic intersections of the pairs do not alter this limit, because the finite internal factor ratio tends to one. The unbiased total odds tend to one, leaving the formula. At h=1 the triangle probability is about 0.62526, not the 0.73106 obtained by retaining only the base rate. In the limit q→infinity of the weak-bias family, R(q)~(3/8)e^q.

To pass to unmarked outcomes, let mu=max(u,v). Distinct triple/double-swap equality partitions impose at least three independent comparisons per outsider outside their supports and their bounded exceptions. Their probability is O(poly(n) mu^(3n−O(1))) via an equality forest, regardless of the orientation gauges. Apart from the two kept types, nonzero two-edit candidates have support >=4, with deficit >=3n−O(1) up to support seven (at four the remaining type is the 4-cycle). For larger support use s(2n−s−2)/4 and concavity after bounding the number of permutations by n^s. Choosing the two disagreement sites costs only a polynomial. Since mu³<C uniformly on compact interior weight ranges, all overlaps and other carriers are negligible relative to the triple scale. Within one triple there are two masks; within one double swap just one. This separates geometry from overcounting certificates.

## Fixed nonzero directional bias

For fixed 0<u<1, u!=1/2, C>A²; explicitly with b=u−v the difference is b²(1−b²)/4. Thus triangles dominate exponentially, since even the sum over all double swaps is O(n^4 A^(2n−6)). Conditional on a triangle, the two successive gaps between its marked positions converge jointly to independent geometric variables on the nonnegative integers with parameter 1−D/C. For fixed inner gaps x,y there are n−2−x−y placements, while the marked factor changes geometrically by (D/C)^(x+y), and its remaining bracket is asymptotic to the outside factor on bounded gaps. A geometric envelope controls the tail. Weak bias is therefore a macroscopic tilt, whereas fixed bias puts the whole winning triple in a bounded interval. This is an ordered matrix/tournament comparison, not an absolute-shtuka statement.

## Exact replay
```js
const N=[4,5,6];let computations=0,cases=0;
for(const n of N) for(const uv of [[1,1],[3,2],[7,1]]){
 const [u,v]=uv.map(BigInt),W=u+v,A=u*u+v*v,B=2n*u*v,C=u**3n+v**3n,D=u*v*W;
 const es=[],idx=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=es.push([i,j])-1;
 const E=es.length,K=2**E,weights=Array.from({length:E+1},(_,s)=>u**BigInt(E-s)*v**BigInt(s));
 const mass=Array.from({length:K},(_,word)=>{let s=0;for(;word;word&=word-1)s++;return weights[s];});
 const test=(cy,expected)=>{
   const p=Array.from({length:n},(_,i)=>i);for(const cycle of cy)cycle.forEach((a,j)=>p[a]=cycle[(j+1)%cycle.length]);
   const img=es.map(([a,b])=>idx[p[a]][p[b]]),tw=es.map(([a,b])=>Number(p[a]>p[b]));
   let tot=0n;
   for(let word=0;word<K;word++){
    let d=0;for(let i=0;i<E&&d<=2;i++)d+=((word>>i)^(word>>img[i])^tw[i])&1;
    if(d===2)tot+=mass[word];computations++;
   }
   if(tot!==expected)throw Error('carrier '+cy);cases++;
 };
 const pow=(z,k)=>z**BigInt(k);
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  const mix=c-a-1,outer=n-2-mix;
  // Weighted numerator for exactly one exceptional orbit, each orbit has degree 3.
  let X=0n;
  if(outer)X+=BigInt(outer)*(W**3n-C)*pow(C,outer-1)*pow(D,mix);
  if(mix)X+=BigInt(mix)*(W**3n-D)*pow(C,outer)*pow(D,mix-1);
  test([[a,b,c]],X*pow(W,E-3*(n-2)));
 }
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)
 for(let j=0;j<3;j++){
  const S=[[[a,b],[c,d]],[[a,c],[b,d]],[[a,d],[b,c]]][j];
  let mixed=j; // internal factors B^j A^(2-j)
  for(let t=0;t<n;t++)if(![a,b,c,d].includes(t))
   for(const [x,y] of S)if(x<t&&t<y)mixed++;
  const L=2*n-6;
  test(S,pow(B,mixed)*pow(A,L-mixed)*pow(W,E-2*L));
 }
}
console.log({computations,cases});
```
