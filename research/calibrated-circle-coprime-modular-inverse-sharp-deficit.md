# A sharp coprime ceiling deficit from a modular inverse

Suppose the circle has circumference 2a, there are N anchors, and k=l+1 required agreements, where 1≤l<N, gcd(N,l)=1, and N+l is odd. Use the [calibrated objective](https://github.com/eliottcassidy2000/math/blob/527bca2550e9a3d14da04b7e0b2950d85a59da38/research/tournament-clock-calibrated-noise-extra-references.md). Write

    g0 = a l/N,    r = (N-l+1)/2,
    1 ≤ q < N,    q l ≡ r (mod N).

Every layout has g ≤ g*=g0−a/[N(2q+1)]. If 2q<N this is the exact supremum. In that range distinct anchors attain g* iff N is a sum of integers each equal to 2q or 2q+1. If 2q>N, equality in the upper bound is impossible even on the compactified named-gap simplex. The borderline 2q=N forces l=1, the known deleted-vertex case.

## Span transfer

For clockwise j-gap span S_j(i), a bank of quality g=g0−η has S_l(i)=2g+z_i, z_i≥0, with total Z=2Nη. If j≡s l mod N, 0≤s<N, concatenate s l-spans in steps of l and remove whole turns. This gives

    S_j(i)=2aj/N−2sη+ sum_(b=0..s−1) z_(i+b l).

In particular all S_r are at least a−g0+a/N−2qη. If η<a/[N(2q+1)], this is strictly larger than a−g. The l anchors at clockwise indices r through N−r from any anchor then all lie in its open antipodal radius g, using the backward r-gap bound for the other end. This is forbidden.

At η*=a/[N(2q+1)], the same l anchors would all be interior whenever both S_r(i) and S_r(i−r) exceed their minimum a−g*. Therefore at least one of their q-term z-windows must be empty for every i. In the cyclic order given by step l, these are adjacent windows of length q. The support of z thus has all successive spacings at least 2q in this cyclic order, interpreting a singleton as spacing N; if 2q>N, even a singleton cannot pass, since the two windows can both contain it.

## Sufficiency and distinctness when 2q<N

The inverse h of l modulo N is h=2q+1 (the case 2q+1=N cannot have ql≡r). The modular index s for span r−1 is N−q−1. Its upper bound from the same formula is S_(r−1)(i)≤a−g*, identically, because its z-sum is at most Z. So only indices r through N−r can lie in the open window, and the empty-window condition excludes at least one. This proves sufficiency.

It remains to check existence of honest nonnegative gaps for the selected z and strict positivity for distinct anchors. The map from gap x to S_l is invertible on the fixed-sum affine plane because gcd(N,l)=1. A single spike z_u=Z yields a block of h gap indices consecutive in step-l order, with value Z, and zero elsewhere. To see this, use x_(i+l)−x_i=z_(i+1)−z_i: the two jumps enclose a block of length h, and hZ=2a. A general z is a convex combination of the corresponding single-spike patterns. All resulting gaps are automatically nonnegative, and strictly positive exactly when the translated blocks of length h cover the full step-l clock. Translates have fixed offset from the spike sites. Thus consecutive spikes must be at most h apart, as well as at least 2q apart, which is exactly the stated sum criterion.

One spike always supplies a nonnegative named-gap bank. Mix its gaps with tiny uniform mass to get a legal distinct layout arbitrarily close: all named-distance order statistics and arc spans are continuous on the nonnegative gap simplex, even when some points coincide. This establishes the supremum when no covering exists. This extends the [gcd ceiling obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/737ef50e48dff592df7d428345278d3323eb160f/abstract-concepts/calibrated-circle-short-arc-ceiling-gcd-attainment.md) into a quantitative law, not just a compactness gap.

## Price the minimum physical separation without changing the exact optimum

In the attained 2q<N regime put h=2q+1 and J=ceil(N/h). Among banks with g=g*, the largest possible minimum **physical** gap is exactly 2a/(hJ). Any support covering the gap clock has j≥J spikes. Every spike has a private gap coordinate: its length-h block can overlap a neighbor by at most one gap on each end, because support spacings are ≥h−1, and h≥3. Thus if spike weights sum to one, the minimum physical gap is exactly (2a/h) times the smallest weight, since each coordinate is covered and every weight occurs alone somewhere. It is at most 2a/(h j)≤2a/(hJ). If attainment was feasible at all, then J(h−1)≤N≤Jh, since J is the smallest integer that can have Jh≥N. Choose J legal spacings and uniform weights, attaining the bound. For example (N,k)=(8,6) keeps g*=3a/5 all the way up to minimum gap a/5. This does not price the next regime above that separation.
