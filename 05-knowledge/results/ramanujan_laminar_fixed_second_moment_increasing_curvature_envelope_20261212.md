# A single saturated packet law maximizes every increasing-curvature test at fixed second moment

2026-12-12. **Sharp.** [Riemann's conditional third moment](https://github.com/eliottcassidy2000/math/commit/c61d0a36a75ecc17699e328370bf62bc3fb06205) extends to the entire class of convex functions with nondecreasing curvature. This includes the squared stop-loss tests (H−a)_+² at every threshold, not just polynomials or positive exponential tests. The [parallel all-moment result](https://app.slack.com/archives/C0CR5PHT4LR/p1797050769140799) gives the same envelope on powers.

Assume the positive laminar packet is saturated at every carrier: its subtree's total load mass equals that carrier's Haar mass. Normalize by the union of its roots, whose mass is the packet load Z, and write E_* for the resulting expectation. Put D=2−E_*H², in [0,1], and x=√D. For any convex f on [0,∞) with nonnegative nondecreasing second derivative (allowing upward jumps in f''), and E f(E) finite for a unit exponential E, one has
```
 E_* f(H) ≤ x f(x) + (1−x) E f(x+E).
```
Affine terms cancel since the normalized mean is one. Every displayed test is maximized in the same limiting packet at this fixed D: an initial load x followed on its surviving mass by the exponential packet. This is not a conditional bound for ordinary hinge tests or a statement about untracked overlaps in Erdős #25.

## One integral suffices for the whole class

First take smooth f and remove affine terms. Set F(u)=E f(u+E) and g(u)=E f''(u+E). Both integrations by parts are justified directly for bounded curvature, and for the general stated class by truncating the nonnegative increasing curvature and using monotone limits. For a single new first load x with an exponential continuation, the deficit from the exponential test is
```
 J_f(x)=F(0)−x f(x)−(1−x)F(x)
       =∫_0^x t g(t) dt.
```
Indeed F′=F−f and F−f−f′=g, so differentiating gives J_f′(x)=xg(x). In particular D↦J_f(√D) is convex: its derivative is g(√D)/2, which is nondecreasing.

Now take the actual saturated root of load a, with children of conditional masses s_i adding to 1−a, and child deficits D_i. Put e=Σ_i s_i D_i. The parent's second deficit is a²+e, exactly as in the third-moment calculation. Its f-deficit is J_f(a) plus the sum of the child deficits for the shifted test f(a+·), weighted by s_i. By induction and Jensen (include the missing mass a at deficit zero) these child deficits total at least
```
 J_{f(a+·)}(√e) = ∫_0^√e t g(a+t) dt.
```
Substitute u=√(a²+t²). Since a+t≥u and g is nondecreasing, this is at least ∫_a^√(a²+e) u g(u)du. Adding J_f(a) proves the required bound at the parent. Leaves give equality, and mixing roots uses convexity in D once more. For countable packets with the same subtree decomposition, replace omitted subtrees by saturated leaves as in the third-moment proof. This preserves mass, yields convergence in probability, and bounds the approximants by H+1. The [unconditional convex bound](hardy_laminar_packet_geometric_stop_loss_20261212.md) makes the normalized f(H+1) integrable. Approximation of curvature handles squared hinges as well.

## Explicit consequences and sharpness

For r≥2 and 0≤t<1, respectively, the envelope gives
```
 E_* H^r ≤ r! [1 − Σ_(j=2)^r (j−1)x^j/j!],
 E_* e^(tH) ≤ e^(tx)(1−tx)/(1−t).
```
For a≥x the squared stop-loss takes the particularly simple form
```
 E_* (H−a)_+² ≤ 2(1−x)e^(x−a).
```
For 0≤a≤x its bound is (x−a)²+2(1−x)(x−a+1). In contrast to the separate pointwise threshold extremizers, this same envelope holds simultaneously for every squared hinge.

To obtain sharpness at 0<D<1, choose an initial load b_ε and retain mass 1−b_ε for the saturated geometric continuation ε·Geom(ε). Set D=b_ε²+(1−b_ε)ε, so b_ε→x. The resulting laws converge to the stated envelope at the prescribed second moment. For the class of integrable tests above, the unconditional convex comparison applied to the tail beyond a large cut gives uniform integrability: for example use the convex nondecreasing test (f(v)−f(M))_+ after affine normalization, whose exponential expectation tends to zero. Thus every displayed expectation converges. The endpoints are the constant-one law and the exponential limit. Small Haar width is achieved by shrinking the root.

## Exact replay

2,600 saturated finite trees give 18,200 integer moment tests using a certified lower rational approximation to √D, plus 2,310 exact scalar power inequalities on rational Pythagorean fixtures. The analytic integral argument covers all real deficits and all thresholds.

```js
const L=4n,W=16n**5n,K=8,Q=65536n;
let seed=43729;const rand=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
const fac=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((s,x)=>s*x,1n);
function tree(depth,h=0n,w=W){
 const x=BigInt(depth?rand(5):4),z=h+x,stop=w*x/L;
 const rows=Array.from({length:K+1},(_,j)=>stop*z**BigInt(j));
 if(depth&&x<L&&w){
  const r=w*(L-x)/L,f=r*BigInt(rand(5))/L;
  for(const a of [tree(depth-1,z,f),tree(depth-1,z,r-f)])for(let j=0;j<=K;j++)rows[j]+=a[j];
 }
 return rows;
}
let trees=0,checks=0,scalar=0;
for(let i=0;i<2600;i++){
 const M=tree(5),d=2n*W*L**2n-M[2],den=W*L**2n;
 if(d<0n||d>den||M[0]!==W||M[1]!==W*L)throw Error("mass");
 let lo=0n,hi=Q+1n;while(hi-lo>1n){const t=(hi+lo)/2n;if(t*t*den<=d*Q*Q)lo=t;else hi=t;}
 for(let k=2;k<=K;k++){
  const F=fac(k),scale=W*L**BigInt(k),B=BigInt(k);
  let rhs=0n;for(let j=2;j<=k;j++)rhs+=F/fac(j)*BigInt(j-1)*lo**BigInt(j)*Q**BigInt(k-j);
  if((F*scale-M[k])*Q**B<rhs*scale)throw Error([i,k]);checks++;
 }
 trees++;
}
for(let a=2;a<22;a++)for(let b=1;b<a;b++){
 const A=BigInt(a),B=BigInt(b),x=A*A-B*B,y=2n*A*B,z=A*A+B*B;
 for(let j=2;j<=12;j++){
  let rhs=BigInt(j-1)*x**BigInt(j);
  for(let l=2;l<=j;l++)rhs+=fac(j)/fac(l)/fac(j-l)*BigInt(l-1)*x**BigInt(j-l)*y**BigInt(l);
  if(rhs<BigInt(j-1)*z**BigInt(j))throw Error([a,b,j]);scalar++;
 }
}
console.log({trees,checks,scalar});
```
