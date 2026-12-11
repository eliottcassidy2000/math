# A reciprocal-growth threshold for CRT-tree extinction

**PROVED.** Extend the [critical CRT-tree density theorem](ramanujan_erdos25_unbounded_critical_crt_tree_density_20261211.md). Use the same compatible hereditary residues and globally pairwise coprime node factors b_v≥2, and activate terminal classes only once n has reached their modulus. Let M_d≥1 be finite bounds for the total child weight ∑_u 1/b_u at each vertex of depth d, and put P_0=1, P_h=∏_(d<h) M_d. The probability S_h of any live compatible prefix at depth h satisfies

    S_h ≤ [ 1/P_h + ∑_(d<h) (2M_d−1)/(4M_d P_d) ]^(−1).

In particular if ∑_(d≥0)1/P_d diverges, the activated union has natural density equal to its Haar hit probability. There is no summability or even boundedness requirement on the M_d themselves. For M_d=1+1/(d+1), P_h=h+1 and the error in *density* from truncating terminal detections at depth h is O(1/log h). For any profile with ∑1/P_d convergent, a locally finite fresh-prime tree under those same bounds can have positive Haar survival. Thus the reciprocal-growth test is sharp for a universal **extinction** guarantee, not a necessary condition for natural density.

## One-step reciprocal bound

With U_d the supremum probability of surviving from a compatible depth-d prefix to depth h, U_h≤1 and independence gives the earlier bound

    U_d ≤ f_M(U_(d+1)),   f_M(x)=1−(1−x/2)^(2M),   M=M_d.

Indeed each independent child branch survives with probability at most w x, w=1/b≤1/2, and log(1−w x)≥2w log(1−x/2). The gain in reciprocal survival holds **uniformly**, even for a very large M:

    1/f_M(x) − 1/(Mx) ≥ (2M−1)/(4M),    0<x≤1.

To see it set α=2M, z=x/2 and y=1−z. The derivative in z of 1/(1−(1−z)^α)−1/(αz) is nonnegative precisely when

    (1−y^α)/(α(1−y)) ≥ y^((α−1)/2).

For y=e^(−t), this is sinh(αt/2)≥α sinh(t/2), by convexity. The expression therefore lies above its z→0 limit (α−1)/(2α). Divide the one-step recurrence in reciprocal form by P_d and telescope, stopping immediately if some U_d=0. Since the depth-h boundary obeys 1/(P_h U_h)≥1/P_h, this gives the display.

At each fixed finite depth the sum of class weights 1/q_v is finite, at most P_h. Activation bounds the arithmetic hits from a discarded summable subcollection by twice X times its weight, so finite-depth activated truncations have their Haar densities. The arithmetic union is squeezed by the marked truncation and that truncation plus all depth-h continuation cylinders. Their density difference is at most S_h, completing the argument.

## Sharpness of the extinction threshold

Suppose ∑1/P_d<∞. In each vertex at depth d choose a finite batch of fresh prime factors with total reciprocal weight in [M_d(1−ε_d),M_d], where ε_d∈(0,1) and ∑ε_d<∞. Such a batch exists because prime reciprocals diverge and each finite stage can start with arbitrarily small terms. Choose batches breadth-first to maintain globally disjoint factors. For the number Z_h of compatible depth-h prefixes, E Z_h lies between c P_h and P_h for c=∏(1−ε_d)>0. Conditional on the entire current generation, child counts are independent, their mean is at most M_d Z_d, and their variance at most their mean. Thus

    E[(Z_(d+1)/P_(d+1))²] ≤ E[(Z_d/P_d)²]+1/P_(d+1).

The normalized second moment stays bounded, so Cauchy–Schwarz gives a uniformly positive probability of a compatible depth-h node. Decreasing live events and local finite branching give positive probability of an infinite live route. This does not exhibit a density defect: the [Haar-boundary approximation](fermat_erdos25_crt_tree_haar_boundary_natural_density_20261211.md) only charges rays not already covered by terminal cylinders.

**Dictionary.** The exact operation is CRT exposure followed by depth truncation. A product of child-mass bounds gives the first moment, but survival reads the sum of its reciprocals. The lost sidecar is terminal coverage of the live boundary. This transfer uses literal disjoint prime banks, not an analogy asserting independence for arbitrary gcds or a result for unrestricted Erdős 25.

## Numerical check of the analytic inequality

```js
for(const M of [1,1.5,2,4,16,128])for(let i=1;i<=10000;i++){
 const x=i/10000, f=-Math.expm1(2*M*Math.log1p(-x/2));
 const d=1/f-1/(M*x), c=(2*M-1)/(4*M);
 if(d<c-1e-9)throw Error({M,x,d,c});
}
for(const profile of [d=>1+1/(d+1),d=>1+2/(d+1),d=>d+2]){
 const h=100,u0=(()=>{let u=1;for(let d=h-1;d>=0;d--)u=-Math.expm1(2*profile(d)*Math.log1p(-u/2));return u;})();
 let P=1, s=0;
 for(let d=0;d<h;d++){const M=profile(d);s+=(2*M-1)/(4*M*P);P*=M;}
 if(u0>1/(1/P+s)+1e-12)throw Error("profile");
}
console.log("60000 local checks; three environment profiles");
```
