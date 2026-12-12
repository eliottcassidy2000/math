# Score-selected frozen banks fail uniformly even with growing flip tolerance

**Proved.** For lengths m with fixed dyadic part h, take K independent uniformly sampled completion roots, then freeze them. Let r=o(m) be a nonnegative integer flip tolerance, V_r=Σ_(j≤r) binom(m,j), and p=2m V_r/2^m. Suppose Kp→κ>0. A rectangle can choose a subset of indices from the frozen bank and ask that one shared uniform target be outside radius r of every selected root, in the twisted completion metric. For every α∈(0,1), there is an explicit bank-dependent subset, using asymptotically α of the indices, such that its true no-match probability converges in probability over the bank to
```
1−α+α exp(−κ).
```
The independent binomial phase proxy tends to exp(−κα), strictly smaller. This is a positive, asymptotically explicit failure for typical fixed banks at every sublinear tolerance. Unlike the [literal endpoint minimax obstruction](https://github.com/eliottcassidy2000/math/commit/ddf066233349057b8d645d59ed3d25b905aef52b), this is not an all-bank estimate. Unlike complete coverage of all orbits, this uses a single uniform target and bank-dependent selection.

## Select by an invariant score band

For a word x of m signs let S(x)=m^(−1/2) Σ_i x_i. A twisted rotation can change |S| in the raw antiperiodic gauge, so first change to an isometric gauge.

For an odd clock, multiply the antiperiodic word by the alternating word of half-period one before taking S. Twisted rotations then act in this chart as ordinary cyclic rotations, possibly followed by global negation. Consequently A_m={x: |S(x)|>z_α} is invariant under the full twisted action, where z_α is the absolute standard-normal α-tail quantile. Its uniform mass tends to α by the classical binomial central limit theorem. For general fixed h, write m=h u with u odd and change gauge by multiplying coordinate i by g_i=(−1)^floor(i/h). The ratio g_(i+t)/g_i depends only on i mod h, and g is antiperiodic across m. A twisted shift therefore permutes the h lanes indexed by i mod h, with an optional whole-lane sign flip. In this gauge use the norm of the h lane sums, each normalized by √u, and the α-tail quantile of the norm of h independent standard normals. The lanes are independent, so the band has mass tending to α. Select precisely the roots lying in A_m.

If X is uniform and Y is produced by flipping a uniform mask from the ball of radius r, the gauge change preserves Hamming distance and the flip distribution. Conditional on a k-coordinate mask, E(S(Y)−S(X))²=4k/m, because different signs are independent and centered. For h lanes the same computation gives E of the squared Euclidean difference between the normalized lane-sum vectors at most 4hr/m. The norm difference is bounded by their Euclidean difference. Thus the score difference tends to zero in probability, and the mass near the band boundary tends to zero as the boundary window shrinks. It follows that Pr(A_m(X)≠A_m(Y))=o(1). More generally this last property and invariance are all we need from the filter.

## Conditional intensity and concentration over the bank

Given target x, let h(x) be the uniform mass of its twisted r-neighborhood, and h_A(x) its intersection mass with A_m. Always h(x)≤p. For almost all x, distinct twisted shifts are more than 2r apart, giving h(x)=p. Indeed for every nontrivial signed coordinate permutation from a twisted shift except global negation, each term in the shift distance has expected value 1/2; changing a bit changes that distance by at most two. Bounded differences and a union bound over at most 2m shifts give distance greater than m/4 for all nonidentity shifts with probability 1−o(1). The global negation has distance m exactly. Since r=o(m), all the balls about those shifts are disjoint.

Average over x. A union bound over the 2m phases and invariance of A_m show that
```
E_x |h_A(x)/p − 1_(A_m)(x) h(x)/p|
    ≤ Pr(A_m(X)≠A_m(Y)) = o(1).
```
Each phase contributes the probability of drawing a root inside its radius-r ball on the wrong side of the band, and after shifting that phase back the conditional law is exactly uniform flip noise. Therefore h_A/p differs from 1_(A_m) by o(1) in L¹. Conditional on x, independent sampled roots give no-hit probability (1−h_A(x))^K. Since p→0, Kp→κ, and h_A≤p, this is e^(−κ h_A/p)+o(1) uniformly. Integrating gives 1−α+α e^(−κ)+o(1).

For a fixed bank the true no-hit probability is just the target measure of the complement of the selected neighborhoods. Resampling one root alters it by at most 2p, even if its selection status changes. The bounded-difference variance estimate is O(Kp²)=o(1), giving concentration around the annealed answer. The number of selected roots divided by K approaches α by the binomial law of large numbers. For each selected index the independent proxy has hit probability 1−(1−V_r/2^m)^(2m)=p+O(p²), so its no-hit probability approaches exp(−κα).

## A closed lower bound

The gap 1−α+αe^(−κ)−e^(−κα) is the strict convexity gap of the exponential. Its maximum over α is attained at
```
α* = log(κ/(1−e^(−κ)))/κ.
```
At κ=1 this is about 0.459 of the bank and gives a gap about 0.078. This witness is a score filter, not a near-period collision: even if every individual typical orbit has all its balls disjoint, selection changes where its match probability lives. The proof does not settle arbitrary bank design with tolerance or a positive fraction of bits flipped.

## Older cues

- [Score-based tournament residuals](https://github.com/eliottcassidy2000/math/commit/c49f25f11b2fe4bb9f9cc32096eb0b1ed35877ad): a label selected by a score can retain a very different conditional law from a label picked by index.
- [Fano Hamming repair](https://github.com/eliottcassidy2000/math/commit/c6d70ea0f8362bcdf171097a3c1e37ad5dfc08a5): a change of chart should preserve the actual bit edit. Multiplication by a fixed alternating sign word here is an isometry.
- [Context-dependent oracle codec](https://github.com/eliottcassidy2000/math/commit/45c906494153c34e440aae67b91118469fb9d949): conditioning on a region before mixing exposes effects invisible to a global average. Here the conditional intensity is 0 or κ instead of the averaged κα.

## Replay (JavaScript)
```js
const pc=x=>{let p=0;for(;x;x&=x-1)p++;return p;};
let masks=0,pairs=0;
for(let m=1;m<=10;m++)for(let v=0;v<1<<m;v++){
 const k=pc(v);let q=0;
 for(let x=0;x<1<<m;x++){
  const d=2*(pc(x^v)-pc(x));q+=d*d;pairs++;
 }
 if(q!==4*k*(1<<m))throw Error([m,v,q]);masks++;
}
function gap(k,a){return 1-a+a*Math.exp(-k)-Math.exp(-a*k);}
const rows=[0.1,0.5,1,2,4,8].map(k=>{
 const a=Math.log(k/(-Math.expm1(-k)))/k,g=gap(k,a);
 for(let i=0;i<=10000;i++)if(g+1e-13<gap(k,i/10000))throw Error([k,a,i]);
 return [k,a,g];
});
return {masks,pairs,rows};
```
