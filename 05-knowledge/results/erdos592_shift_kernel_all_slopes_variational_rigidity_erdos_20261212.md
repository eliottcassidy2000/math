# All slopes of the shift-cone kernel: direct rigidity without a Ferrers chart

**PROVED:** For every 0<λ<1, the minimizers of two-step omission mass minus λ times single-spoke omission mass, among arbitrary measurable [0,1]-valued directional kernels, are precisely strict total orders on equally weighted parts, with the part count selected by explicit rational thresholds. The proof supplies a direct variational alternative to the exact-equality part of [Euclid's Ferrers rigidity at λ=11/18](https://github.com/eliottcassidy2000/math/blob/eab04023028814a0685fb775024771af67db9217/05-knowledge/results/euclid_erdos592_arbitrary_iid_rigidity_stability_20261212.md). It does not give an effective stability modulus or a new numerical bound on Darby's full graph.

This makes one load-bearing input to the [nested #592 overlap obstruction](erdos592_darby_nested_shift_cones_strict_capacity_drop_erdos_20261212.md) independently checkable: even a conditional kernel carrying additional hidden tags cannot use simultaneous opposite omissions at a minimizing seed. The proof extends the earlier [finite first-variation reduction](erdos592_shift_cone_exact_unrestricted_capacity_28_over_43_erdos_20261212.md) from an infimum comparison to a claim about each original minimizer.

## 1. Tie blocks cannot hide a mutual pair

For W on [0,1]² put a(x)=∫W(y,x)dy (incoming), b(x)=∫W(x,y)dy (outgoing), m=∫W, and c=∫ab. Let W minimize c−λm. The first variation at (x,y) is a(x)+b(y)−λ, so almost everywhere

    W(x,y)>0  ⇒ a(x)+b(y)≤λ;
    W(x,y)<1  ⇒ a(x)+b(y)≥λ.

This follows by perturbing on a measurable subset where the sign has a fixed gap and the entry has slack. The remaining quadratic term is O(perturbation²). Fubini lets us compare good rows and columns outside null sets. If a(x)<a(y), then row x dominates row y a.e., hence b(x)≥b(y). Likewise b(x)<b(y) implies a(x)≥a(y).

If both W(x,y) and W(y,x) are positive and a(x)<a(y), then a(y)+b(x)≤λ. For each good z with a(z)<a(y) the first-variation sign forces W(z,y)=1. For each remaining z we have b(z)≤b(x) and a(x)<a(y), so W(x,z)=1. The two integrals give a(y)+b(x)≥1, impossible. With equal incoming degrees but unequal outgoing degrees the same argument is dual: for b(z)<b(x) force W(x,z)=1, and for b(z)≥b(x)>b(y) use a(z)≤a(y) and force W(z,y)=1. If both degrees match with a+b<λ, split by a(z)≤a versus a(z)>a; the same signs again force a+b≥1. Therefore almost every mutual pair is within one common degree level (a,b) with a+b=λ.

If mutual pairs have positive measure they occur with positive mass within a positive-measure level set B: only atoms of the pushforward degree distribution can contribute to equality of two independent degree pairs. Since the diagonal in [0,1]² is null, choose disjoint measurable S,T⊂B with ∫_(S×T)W>0 (for example refine dyadic intervals until some off-diagonal cell has positive mass). Remove all W on S×T. The linear change vanishes on this tie block, and the quadratic term is exactly zero because outgoing mass decreases only on S and incoming mass decreases only on disjoint T. This produces another global minimizer W′.

Choose y∈S with b′(y)<b and z∈T with a′(z)<a from positive-measure sets of affected rows and columns. Their other degrees are unchanged: a′(y)=a, b′(z)=b. By the first variation at W′, W′(z,x)=1 whenever the old b(x)≤b, and W′(x,y)=1 whenever the old a(x)≤a. These two classes cover almost every x, by the old opposite monotonicity. Therefore the two unchanged degrees satisfy a′(y)+b′(z)≥1, contrary to a+b=λ. Hence the original minimizing W has oriented support almost everywhere. This excludes mutual pairs, even in exact tie blocks, rather than replacing W by another optimizer.

## 2. Rational switch points and exact equality

For oriented support, U=W+Wᵀ is an undirected graphon with edge density 2m≤1. Its triangle density t satisfies c≥t/6: every sampled triangle contributes at least one of the six directed two-step orders; extra paths only increase c. Let f(m)=g₃(2m)/6, where [Razborov's exact triangle-density theorem](https://doi.org/10.1017/S0963548308009085) supplies the lower boundary. Ordered complete multipartite kernels attain c=f(m). On the interval with k equal larger masses p and one residual q=1−kp, it gives f′(m)=1−p−q; this strictly decreases as m increases for k≥2. Thus f−λm is strictly concave between successive multipartite corners, and its minima occur at corners. The initial piece 0≤m≤1/4 is flat for f and λ>0 selects its right endpoint. The limiting endpoint m=1/2 is not minimal when λ<1, because the consecutive secant slopes increase to 1.

The kth uniform corner and adjacent switch are

    m_k=(k−1)/(2k),    c_k=(k−1)(k−2)/(6k²),
    λ_k=(c_(k+1)−c_k)/(m_(k+1)−m_k)
        =1−(2/3)(1/k+1/(k+1)),       k≥1.

Hence λ_(k−1)<λ<λ_k selects exactly k≥2; at λ=λ_k the only candidates are k and k+1, with no interior continuum of minimizing kernels. In particular λ_2=4/9 and λ_3=11/18. Randomizing globally between adjacent minimizing kernels creates a line segment of achievable moments, not new minimizing deterministic kernels in its interior.

At a Turán corner the undirected support U is the balanced complete k-partite graphon, by a direct Goodman identity. Write d=∫U, d(x)=∫U(x,y)dy, and I=∫U(x,y)(1−U(x,z))(1−U(y,z)). Expansion gives t=2∫d(x)²−d+I≥2d²−d. At the uniform corner d=1−1/k and t=(k−1)(k−2)/k²=2d²−d. Thus U is regular of degree 1−1/k and I=0, so induced one-edge triples have zero density. For a.e. pair with 0<U(x,y)<1, zero one-edge triple probability would force U(x,z)=U(y,z)=1 for a.e. z (expand the three nonnegative terms), contradicting regularity. Thus U is binary. The no-edge relation is then transitive a.e. by the same triple condition; its nonneighbor sections are either equal or disjoint modulo null sets. Each has mass 1/k, so choosing representatives on remaining positive-measure sets gives the balanced k parts. This argument identifies the original graphon, not only a sequence of compressed kernels.

Finally equality in c≥t/6 forbids directed two-step paths with both endpoints in the same part and forbids directed triangles. Given a vertex x in one part and another part Q, the incoming and outgoing masses to Q have product zero, while their sum is |Q|. Each x therefore points to all of Q or receives from all of Q, a.e.; applying this from both parts forces a single orientation on the entire cross rectangle. The tournament of parts has no directed triangle and so is transitive. These and only these kernels attain the stated minima. There is no soft randomness at a minimizing pair after conditioning on its tags.

## Scope

At λ=11/18 the only seed kernels have three or four equal ordered parts, recovering exactly the conditional rigidity used by the nested Darby proof. Other slopes give an explicit local phase diagram, not a way to make the optimal ordered parts agree across an ordinal family. The open #592 partition relation is untouched.

## Exact switch replay

The identities below check the first 100 switch points using integer arithmetic only. Zero score difference across adjacent corners is exact, not a floating comparison.

~~~js
function point(k){return {cn:(k-1n)*(k-2n),cd:6n*k*k,mn:k-1n,md:2n*k};}
let prior=[0n,1n];
for(let k=1n;k<=100n;k++){
  const a=point(k),b=point(k+1n);
  const P=3n*k*(k+1n)-2n*(2n*k+1n),Q=3n*k*(k+1n);
  const cn=b.cn*a.cd-a.cn*b.cd, cd=a.cd*b.cd;
  const mn=b.mn*a.md-a.mn*b.md, md=a.md*b.md;
  if(P*mn*cd!==Q*cn*md||P>=Q)throw Error(String(k));
  if(k>1n&&P*prior[1]<=Q*prior[0])throw Error("slope order");
  prior=[P,Q];
}
~~~
