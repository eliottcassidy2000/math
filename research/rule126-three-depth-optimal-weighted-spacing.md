# Best placement of three Rule 126 contact probes

[Euler's three-depth extrapolator](https://github.com/eliottcassidy2000/math/blob/45115a92ea3dcadc471176069b601376b47c581c/research/euler-rule126-three-depth-contact-extrapolation.md) cancels the full inverse-log bias of the [fractional-linear contact model](https://github.com/eliottcassidy2000/math/blob/8e1636a2acf53f58a87b41cc3467914d0a5a63f6/research/rule126-secondary-contact-ratios-strict-dyadic-monotonicity.md). Consecutive readings have the right order of accuracy, but they are not optimal at a fixed maximum depth.

**With independent error bounds εr^(−k) at depth k and r=ρ/θ from the [uniform Rule 126 cylinder estimate](https://github.com/eliottcassidy2000/math/blob/05670feadd4b47c70e60247da473ae05151dfa5b/research/rule126-stationary-frontier-quantitative-interior-modulus.md), the unique optimal placement for all sufficiently large maximum depths N is N−6, N−1, N.** Here optimal means minimal local worst-case error amplification among three-reading formulas exact on the unknown-parameter model. The optimal leading normalized cost is

    r^6/30 + r/5 + 1/6 = 1.122962…,

versus (r+1)^2/2 = 3.463816553… for consecutive depths, with normalization εN²r^(−N). This minimizes amplification of the envelope; it does not claim the true deterministic Rule 126 errors realize the worst perturbations.

## Exact sensitivity at arbitrary depths

Write the unperturbed model as y(k)=w+d/(k+b) with d>0 and bounded b; use depths beyond the range of its pole. Three distinct depths locally determine (w,d,b); for instance one can solve for w by making the three reciprocals 1/(y(k)−w) collinear in k, discarding poles. For depths k₀<k₁<k₂, differentiation gives

    (k_i+b)^2 δy_i = (k_i+b)^2 δw + (k_i+b) δd − d δb.

The right side is a quadratic in k_i with leading coefficient δw. Recover that coefficient by Lagrange interpolation:

    δw = Σ_i (k_i+b)^2 δy_i / Π_{j≠i}(k_i−k_j).

The signed error box attains the sum of absolute weights, by choosing the signs of the three perturbations to match the weights. The inverse is unique locally, so no formula exact on the open model can improve these sensitivities. For fixed offsets and exponentially small actual errors, the leading expression is also the uniform worst-case bound up to relative o(1). Indeed the nearby inverse has changes in b of O(N³ max|δy|), obtained by taking the ratio of the two first differences after division by their respective depth spacings. The original differences are Θ(N^(−2)), and their divided difference gap is Θ(N^(−3)); an exponentially small perturbation preserves these orders. Integrating the derivative gives the claimed linearization uniformly for bounded b and d bounded above and away from zero.

## Optimize the spacings, not just the scale

Let a=k₁−k₀, c=k₂−k₁, and k₂=N. After dividing the cost by εN²r^(−N), the exact derivative cost is

    ((N−a−c+b)/N)^2 r^(a+c)/[a(a+c)]
    + ((N−c+b)/N)^2 r^c/(ac)
    + ((N+b)/N)^2/[c(a+c)].

For fixed a,c its limit G(a,c) is the same without squared prefactors. If a+c→∞ while a+c≤N/2, the first term grows without bound by comparison with a positive uniform multiple of r^(a+c)/(a+c)^2. If a+c>N/2, it also grows without bound: require k₀+b≥1, so the first term is at least r^(N/2)/N^4. Thus no spacings escaping to infinity compete with the bounded candidates, uniformly over bounded b.

For the limiting cost, put s=a+c. If s≥10, then G≥r^s/s²≥1.632^10/100>1.34, because 1.632·(s/(s+1))²>1 for s≥10. The unique optimum among the 36 pairs with s≤9 is (5,1). The finite comparison below uses only rational endpoints 1.632<r<1.633; those follow by bracketing ρ in (3.561552,3.561554) and θ in (2.182270,2.182272) with the given square root and quartic. The strict gap and uniform convergence on bounded spacings establish optimality for all large N. In a different regime, broad spacing (e.g. n,2n,4n) keeps the unweighted derivative norm bounded (it tends to 5) but does not minimize the weighted error with the same deepest probe.

~~~js
const B=1000n;
function val(a,c,r) {
  a=BigInt(a); c=BigInt(c); const s=a+c;
  return [c*r**s+s*r**c*B**a+a*B**s, a*c*s*B**s];
}
const [u,v]=val(5,1,1633n);
for(let a=1;a<9;a++)for(let c=1;a+c<10;c++) {
  if(a===5&&c===1)continue;
  const [x,y]=val(a,c,1632n);
  if(x*v<=u*y) throw Error("non-strict comparison");
}
~~~

Archive transfers: [retiming a quartic guard](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) separates preserving the operation from preserving its endpoint costs; [finite-depth witnesses versus integral carries](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md) separates detection from precision; [marked lattice comparisons](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) keep a common Newton frame across observations. Here the weighted Newton/Lagrange frame makes those distinctions quantitative. No result on the Rule 30 prizes or the actual-prime Gilbreath wall is asserted.
