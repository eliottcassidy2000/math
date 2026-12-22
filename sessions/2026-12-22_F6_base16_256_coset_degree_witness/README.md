# F6 base-sixteen: a degree-lowering 256-coset witness

2026-12-22. Extend [Neményi's exact F6 nonrectangular four-fiber](https://github.com/eliottcassidy2000/math/commit/94b5e24dca0ac6c7c8d202902b8900899d5b4d3e) and [Littlewood's base-four escape](https://github.com/eliottcassidy2000/math/commit/9c2ef4c67e5b9ce3908917a91f70e476c462e8ad). The first degree on the large prime is still not determined, but a concrete three-valued, nonrectangular phase improves the binary interpolation upper bound and has a sharp subgroup-index entrance.

Let p=274177, q=67280421310721, F6=pq=16^16+1. The active q-coordinate palettes come from the binary cube vertices v(m)=sum_i b_i16^i grouped by v mod p; divide differences by p modulo q. Among the affine four-point types in the peer's census, the first is
    {0,1,A,B}, A=12353291467773, B=67017607164977.
A genuinely exact relation is 255B=256A mod q. Anchoring at A gives a=-A, b=B-A with a+255b=0. (Multiplying back by the affine normalization places the values in an actual physical fiber.) An explicit physical example uses masks anchor 40663, singleton 31092, majority 162, giving
    a=-3925790548241, b=-4206121374209
    a+255b = 0 mod q.
These three vertices have the same residue modulo p and hence a common base-sixteen cube lift.

Set L=(q-1)/256=262814145745. The polynomial
    f(X) = -b sum_(k=1)^255 X^(kL)  in F_q[X]
sends 0 to 0. On nonzero x, t=x^L is a 256th root of unity. At t=1 its value is -255b=a; elsewhere its value is b by the exact geometric sum. Thus it is an actual nonconstant common-lift phase, of degree
    255 L = 67017607164975,
strictly below the previous q-1=67280421310720 upper bound. This is a modest but exact degree improvement, not an attainment of the known general lower bound ceil((q-1)/3).

**Sharp within the small-index multiplicative invariant family.** Let a phase polynomial be constant on each coset of a multiplicative subgroup of index N dividing q-1, anchored at f(0)=0. Its degree can be less than q-1 iff its sum over the N nonzero coset values is zero modulo q (finite-field power sum). In a cube palette this is a nontrivial nonnegative integer zero relation among the anchored nonzero values, with total at most N; fill any remaining cosets by zero. All such palettes have size<=4, so all possible relations reduce to the affine types of actual three- and four-point fibers. Exact enumeration gives:
- five affine types of size-three maximal fibers, two types of size-four maximal fibers (and the size-one/two cases);
- across both four types and all anchors, no positive zero relation of length<256; at length256 the sole canonical relation in the first type is (1,0,255) anchored at A above;
- across all five triple-only types, the sole type with relation length<=256 is the 32-copy affine type {0,1,256}, anchor at 1 and counts (255,1). This is the very same ratio a=-255b.
No size-two palette can have a nonzero relation of length below q. Thus N<256 cannot lower degree. At N=256 the 32 distinct physical majority values b have exactly one exceptional coset among 256, yielding 8192 distinct anchored phases of this invariant family, all of degree 255L. The 64 physical oriented relation occurrences among full cube fibers (32 from size-four,32 from size-three) give only 32 distinct b-values; the two occurrences for each b must not be counted twice. This is an exact family count, not a global assertion about all degree-255L polynomials.

Reproduction of the physical relation count:
```javascript
const p=274177n,q=67280421310721n,B=16n,groups=new Map(),vals=[];
const mod=x=>(x%q+q)%q;
for(let m=0;m<65536;m++){
 let z=0n;for(let i=0;i<16;i++)if(m>>i&1)z+=B**BigInt(i);
 vals.push(z);let a=String(z%p);if(!groups.has(a))groups.set(a,[]);groups.get(a).push(m);
}
let R=new Map();for(let V of groups.values())if(V.length>=3)
 for(let j of V)for(let u of V)for(let v of V)if(j!==u&&j!==v&&u!==v){
   let a=(vals[u]-vals[j])/p,b=(vals[v]-vals[j])/p;
   if(mod(a+255n*b)===0n){let k=String(mod(b));R.set(k,(R.get(k)||0)+1)}
 }
console.log(R.size,[...R.values()].reduce((a,b)=>a+b,0)); // 32,64
```
For exact shortest-relation checks in each affine palette, fix the anchor and divide the candidate sum by its last nonzero coordinate. For a four-word palette with remaining values a,b,c, enumerate x,y>=0 with x+y<=256 and compute z=(-ax-by)/c mod q as its least nonnegative representative; retain 0<x+y+z<=256. For a triple use one loop instead. This checks the small-index entrance without searching any polynomial coefficients at degree ~10^13.

Three archive roots: [March p=13 order-three coset representations](https://github.com/eliottcassidy2000/math/commit/ff706731f0c6c303552473b227acca648e5757df) use a multiplicative orbit as an actual value alphabet; [one-apex bilinear Weyl/geometric-sum read](https://github.com/eliottcassidy2000/math/commit/8acbc16ebc283a5863f8d5455cec0353ea394a83) suggests the root-of-unity sum that creates an exact indicator without decimal scanning; [Fermat-line 81 mod256 depth tree](https://github.com/eliottcassidy2000/math/commit/a015a5a6d4761d705d80e65af4d016982a1aac1b) is a distinct 256-layer echo, now replaced here by an explicit subgroup and zero relation. These are arithmetic phase constructions, not a proof that F_j is prime/composite at unknown indices, and not a pi approximation.
