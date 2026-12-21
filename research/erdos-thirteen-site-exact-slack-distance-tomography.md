# Slack distances read the entire 13-site optimal cut bank

**Proved.** At 13 sites the [optimal real face](https://github.com/eliottcassidy2000/math/blob/5e43dadc0d6948c4ac3cbfe83df1790c316fa04c/research/erdos-two-pair-bank-rigidity-transition-at-thirteen.md) has dimension 208, but there is no nonzero trade on it preserving all labeled distances. A single labeled comparison of two completely disjoint matchings reads one complementary five-set sum of the harmonic cubic. Exactly 208 suitably selected such comparisons recover the bank, and fewer real-valued comparisons do not. This is the small-size contrast with the [512-cut fully invisible trade at 24](https://github.com/eliottcassidy2000/math/blob/dc4abf6b8b41ad8369225913e9cdaae1ae5dde73/research/heraclitus-hidden-pairs-sharp-128-and-512-cut-trades.md).

Write the difference u from the symmetric bank of the same total mass in its exact harmonic form

```
u(S)=(-1)^|S| ((13−2|S|)^2−9) f(S),
f(S)=Σ_{T⊂S, |T|=3} a_T, with Σ_{T⊃P}a_T=0 for each pair P.
```

Let χ_i=(-1)^1[i∈S]. The contraction condition means f has only Walsh weight three, and its Walsh coefficient at T is −a_T/8: expand each site indicator as (1−χ_i)/2 and sum over triples, using the contraction also on smaller faces. Thus the weight-five coefficient at I of ((Σχ_i)^2−9)f is −f(I)/4. After multiplying by full parity, its weight-eight coefficient on U=I^c is the same. Passing from the normalized Walsh coefficient to the sum over the quotient cube of cuts multiplies by 2^12. The distance indicator for a disjoint comparison on U has coefficient −1/8 on χ_U and only terms of weight at most six besides that. All the lower terms give zero against u. Hence the change in this distance is exactly **128 f(I)**. It depends on the eight named sites, not how their four edges are paired.

The inclusion map taking triple arrays to their sums on five-sets is injective over Q. For example it is U_4 U_3 /2 for consecutive subset-raising maps; each U_j is injective because D_(j+1)U_j−U_(j−1)D_j=(13−2j)I and D is adjoint to U. Consequently these distances recover all 208 harmonic coordinates. Choose 208 independent rows from the inclusion map restricted to that harmonic space for sufficiency. For necessity, the symmetric bank is relatively interior in its full optimal face, so fewer linear reads leave a nonzero direction even for any adaptive scheme on that transcript.

## Explicit formula for every minimum integer bank

In the [minimum-length design coordinates](https://github.com/eliottcassidy2000/math/blob/ccd14669120f2103883081ee6ba0eb9caaf04c73/research/erdos-thirteen-site-hidden-pairs-exact-integer-bank.md) write its triple multiplicities as 2+5X_T, where every pair has X-sum four. Then f(T)=1/22−X_T/8 and f(I)=(40/11−X(I))/8 on a five-set I, where X(I) is the sum of X_T inside I. The symmetric full-disjoint reference distance for length 12,064 is 49,696/11 (insert its three uniform multiplicities 42/11, 56/11, 47/11 in the union-of-components count). The labeled distance on U is therefore exactly

```
4576 − 16 X(I),     I=U^c.
```

In particular the distance check in the [design dictionary](https://github.com/eliottcassidy2000/math/blob/98ba12b63aef7b18ad81b2fac58eb1a96f99295b/research/lagrange-hidden-pairs-thirteen-all-minimum-banks-design-dictionary.md) has a direct bound: the five quartet totals inside I count each triple twice, so 2X(I)≤5·4 and every such distance is at least 4,416, strictly above 3,024. This requires no enumeration of eight-sets and no assumption that the triple design splits into Steiner systems. The distinct but nonbinding distance values are a complete observation bank at thirteen, not at twenty-four.
