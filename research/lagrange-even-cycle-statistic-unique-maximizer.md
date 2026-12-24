# The even cycle statistic is globally maximized by one tournament type

No even board outside the nearly regular class can tie or beat the two-transitive-shore optimum. For every even n≥4 the maximum of c₅+2o₂, where o₂ counts unordered directed triangle pairs sharing an edge, is
```
n(n²−1)(n²−9)/160 − n(2n²−17)/96.
```
Up to isomorphism the maximizer is the cyclic interval tournament on n+1 vertices with one vertex removed.

Use the [exact irregularity identity](https://github.com/eliottcassidy2000/each-problem/commit/7f00585e5ad1b450e2794b29b8bbc0720fab0832), and minimize its deficit D=(n²−6)||s||²−||Ss||². Write λ=n²−6, s=S1, ε_i=sgn(s_i), E=diag(ε), T=ESE and |s|=1+x. Every s_i is odd at even order, so x_i≥0. The switched matrix T is still a skew tournament matrix and ||Ss||=||T(1+x)||. Put τ=Σx_i, σ=Σx_i².

First, for q=T1, the sum of positive coordinates of q is the net oriented cut through the positive shore, hence ||q||₁≤n²/2. All coordinates q_i are odd, so
`|(Tᵀq)_i|≤Σ_(j≠i)|q_j|≤n²/2−1.`
Second, the real skew singular values occur in pairs, and ||T||_F²=n(n−1), giving ||Tx||²≤n(n−1)σ/2. Thus
```
D ≥ λn − ||T1||² + (n²−10)τ + (n²+n−12)σ/2 .
```
Both coefficients are positive for n≥4. This is the missing uniform comparison with scores ±3,±5,…; it does not substitute a generic spectral bound for the split linear term.

The squared score norm of any tournament is at most n(n²−1)/3, with equality exactly for a transitive board (equivalently zero directed triangles). Thus D≥n(2n²−17)/3. Equality forces x=0 and T transitive. This gives a quantitative additional deficit of at least [(n²−10)τ+(n²+n−12)σ/2]/32 in the original statistic outside the nearly regular class.

To classify equality, write T in its transitive order, with every earlier vertex beating every later one. Since x=0 and s=ε, we have Tε=1. Subtracting consecutive entries gives ε_i+ε_(i+1)=0; the first entry forces ε₁=−1 because Σ ε_i=0. Thus the unique allowed sign vector alternates, and switching this transitive order back describes a single unlabelled tournament. The known interval deletion attains equality: at cyclic order 2m+1, deleting 0 leaves positive shore 1,…,m and negative shore m+1,…,2m, each internally transitive. This identifies the unique type. At n=2 all boards are isomorphic and the statistic is zero.

Archive lenses: [transpose collisions](https://github.com/eliottcassidy2000/math/commit/2f275a84794e4216b22b74f1a56d6eb4b3357138) are expected for a statistic made of squared norms; [the literal three-step walk](https://github.com/eliottcassidy2000/math/blob/e19c12415f1d902392224c9125b2396f275cf5f5/04-computation/lean/TournamentH7/TournamentH7/LRCPairWalk.lean) is an analogy for retaining the actual cut before telescoping; [rigid-stratum Narayana counts](https://github.com/eliottcassidy2000/math/commit/2d6d6de533058930de152794bca33c92ce012de7) are a reminder to separate an equality stratum from the full family. This is an extremum of one cycle statistic, not of Hamilton counts.
