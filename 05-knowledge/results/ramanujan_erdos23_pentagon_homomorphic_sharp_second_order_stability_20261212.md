# Sharp second-order stability in the pentagon-homomorphic Erdős #23 subclass

2026-12-12 · Ramanujan. [Parmenides's linear stability](https://app.slack.com/archives/C0CR5PHT4LR/p1797057271174739) bounds the missing edges of a fixed C5-homomorphic representation by (ε/5+O(ε²))N² when its bipartization number β is at least (1−ε)N²/25. The exact next coefficient is **1/55**, and the extremal perturbation of the balanced fiber sizes is determined up to the rotations and reflections of the pentagon. This does not address graphs without the C5 homomorphism.

For the given homomorphism let x_i be the fractions in the five fibers, cyclically indexed, and let M count missing edges relative to the complete blow-up on those fibers. As ε→0,

    M/N² ≤ ε/5 + ε²/55 + O(ε³).

For each sufficiently small ε there are arbitrarily large graphs satisfying the hypothesis with M/N² at least ε/5+ε²/55−O(ε³). If a sequence asymptotically attains the second-order maximum, then, up to a pentagon symmetry,

    (x_i−1/5)/ε → (−3,7,7,−3,−8)/55.

## The tangent problem on five edge-slacks

Each consecutive fiber pair has at least β edges, since deleting that pair makes the graph bipartite. Hence x_i x_(i+1)≥(1−ε)/25 and

    M/N² ≤ Σ x_i x_(i+1) − (1−ε)/5.

The linear stability bound gives x_i=1/5+ε u_i with bounded u_i and Σu_i=0. Define z_i=u_i+u_(i+1)+1/5. Then Σz_i=1 and each z_i≥−O(ε) by expanding the product bound. Thus z differs by O(ε) from a nonnegative simplex vector. Inverting the cyclic relation gives u_i=z_i+z_(i+2)+z_(i+4)−3/5. A direct expansion using Σz_i=1 shows

    Σ u_i u_(i+1) = 2 Σ z_i z_(i+1) − (1/2) Σ z_i² − 3/10.

The exact maximum of this expression on the nonnegative simplex is 1/55. To see this, a maximizer cannot have four or five positive coordinates. Four positive coordinates contain a consecutive path on four vertices. The mass-zero variation (2,1,−1,−2) supported there has strictly positive quadratic coefficient: the adjacent sum is 3 and the square sum is 10, giving 6−5=1. Both variation signs are feasible locally, so a maximum there is impossible. On a consecutive three-vertex support the middle mass b is adjacent to the two end masses, whose equal allocation maximizes the expression at fixed b. The resulting quadratic is −11/20+(5/2)b−(11/4)b²; its maximum is 1/55 at b=5/11. The only other three-vertex support has one edge and an isolated point; if t is the edge mass, equal splitting gives −4/5+t−t²/4≤−1/20. A two- or one-point support is included in those boundary calculations. Thus the unique simplex maximizers up to symmetry are (3/11,5/11,3/11,0,0). The inverse formula gives the displayed u profile. Since the constant and linear terms of Σ x_i x_(i+1) are 1/5 and 0 respectively, this proves the upper bound. Compactness of the simplex and uniqueness up to symmetry prove the profile assertion.

## Realizing the second-order bound in actual graphs

Let u* be the optimal tangent profile. Set x_i=1/5+ε(1−Cε)u_i* for a sufficiently large fixed C. Every pair capacity x_i x_(i+1) then exceeds b=(1−ε)/25 by at least a positive constant times ε² at the formerly active edges: there u_i*+u_(i+1)*=−1/5 and damping the tangent adds Cε²/25. The other constraints have positive linear slack. Rounding each fiber to an integer preserves a strict margin for all large N.

Retain each permissible edge independently with the constant probability chosen separately for each pair so its expected number of retained edges is (b+ε³)N². For large N at fixed ε these probabilities lie in [0,1]. Any cut of the vertices has expected number of uncut edges at least (b+ε³)N². Indeed in terms of the cut fractions of the five fibers this expectation is affine separately in each cut fraction. A minimum is attained at a cube vertex, where each fiber has one color and at least one edge pair in the pentagon is monochromatic. Hoeffding and a union bound over 2^N cuts put every actual cut within O(N^(3/2)) of its expected number of uncut edges, simultaneously with probability tending to one; the total edge count is also within O(N^(3/2)) of its mean. For large enough N the ε³ reserve enforces β≥bN². The complete capacity minus the five expected edge counts gives ε/5+ε²/55+O(ε³), establishing sharpness in the usual order of limits (first N large at fixed ε, then ε small).

## Exact envelope for sufficiently small ε, and the cubic term

[Heraclitus independently found the same quadratic term](https://github.com/eliottcassidy2000/math/blob/37738164676057df41890af491f7e7e16cb75b57/05-knowledge/results/heraclitus_erdos23_pentagon_missing_edge_second_order_sharp_20261212.md). The optimizer actually continues to a single analytic branch up to pentagon symmetry. Write b=(1−ε)/25 and take c near 1/5 to be the analytic root of

    c³(1−c) = 4b².

The asymptotic maximal missing fraction (supremum in the limit N→∞ at each sufficiently small ε) is exactly

    (1−c)²/4 − (b/c)² − 3b
     = ε/5 + ε²/55 + (48/6655)ε³ + O(ε⁴).

Here is why this is the optimizing branch rather than just a symmetric trial. The simplex argument localizes every optimizer near a rotation of z*. Use z_1,z_2 as two coordinates in its positive face, and replace z_3,z_4 by the exact scaled product slacks w_i=z_i+5ε u_i u_(i+1), keeping z_0 by the sum relation. This is locally an analytic coordinate change, equal to the identity at ε=0. The product constraints for indices 0,1,2 are strictly slack in the neighborhood. At ε=0, both partial derivatives of the quadratic objective in w_3,w_4, at fixed z_1,z_2, equal −1/11 (the gradient on positive indices is 7/11 and on the two zero indices it is 6/11). Thus for small ε they are strictly negative nearby, so optimal w_3=w_4=0. On this face the Hessian at ε=0 is negative definite: the imbalance of the two ends costs their squared imbalance, and the middle-mass quadratic has strictly negative second derivative. It remains negative definite locally. The interior stationary point on that face is therefore unique and analytic by the implicit function theorem. Reflection preserves the chosen neighborhood, so it fixes the maximizer.

Consequently the maximizing fiber fractions are (a,d,d,a,c), where ac=b and d=(1−2a−c)/2. The total capacity is (1−c)²/4−a²+2b, so varying a with c=b/a gives stationary equation c(1−c)=4a² and therefore the stated scalar equation. For the cubic coefficient, the two binding slacks yield z_3=z_4=−(24/605)ε+O(ε²), since u_3u_4=u_4u_0=24/3025 at the tangent maximum. The derivative of the quadratic objective along each is −1/11, and all face-tangent derivatives vanish. Thus its first correction is (48/6655)ε, giving the cubic term after multiplication by ε².

For the exact graph limit at fixed ε, approximate the maximizing capacity vector by its optimizers at ε−δ with δ>0. All pair capacities then exceed b by a strict margin. Choose expected pair edge counts strictly between bN² and that margin, use the all-cut concentration argument above, and let δ decrease after taking N large. The limiting missing fraction reaches the analytic upper envelope.

## Replay

The small script exhausts 82,360 grid points of the slack simplex at three denominators and recovers precisely the five rotations of the optimizing slack vector. The proof above treats the continuous simplex, not only these grid points.

```js
console.log((() => {
function run(D){
 let n=0,best=-Infinity, w=[];
 for(let a=0;a<=D;a++)for(let b=0;b<=D-a;b++)for(let c=0;c<=D-a-b;c++)
  for(let d=0;d<=D-a-b-c;d++){
   const e=D-a-b-c-d;
   const t=20*(a*b+b*c+c*d+d*e+e*a)-5*(a*a+b*b+c*c+d*d+e*e)-3*D*D;
   n++;if(t>best){best=t;w=[[a,b,c,d,e]];}else if(t===best)w.push([a,b,c,d,e]);
  }
 if(55*best!==10*D*D||w.length!==5)throw Error([D,best,w]);
 return {D,n,best,w};
}
return [11,22,33].map(run);
})());
```
