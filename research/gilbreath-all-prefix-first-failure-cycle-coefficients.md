# Every newly exposed prefix length has an exact leading failure coefficient

Extend [Euler's two-site correction](https://github.com/eliottcassidy2000/math/blob/6fc1314d0b306e71839cd03748a2596a9f966a50/research/euler-gilbreath-two-site-first-failure-asymptotics.md) and the [sharp prefix radii](https://github.com/eliottcassidy2000/math/blob/870216c7f3cfd903c41ef5138b609d48a86b9132/research/gilbreath-transitional-ground-sharp-prefix-radii-and-count-compiler.md). Fix odd u=T−1≥3, deficit δ≥1, and a length L≥1. There are M neutral marks, independently uniform δ omissions per ordinary row, and a uniform b=M+1−u−δ of 2M ground contacts. Let Q_L be the probability of any failed isolating cut when each one-ended prefix is capped at length L; Q_0=0. Testing prefixes independently is equivalent to testing two-ended isolating cuts with that cap, since their contributions add.

Let H_L,G_L count ordinary and ground ends of gaps of length at least L. Define
```
E=(u−2)L+1,
P_L(z)=sum_(i=0)^min(L,δ) binom(L,i) (δ)_i z^i.
```
Then, uniformly over cyclic layouts as M grows,
```
Q_L−Q_(L−1) =
  [z^E]( H_L P_L(z)^(u−1) + G_L P_L(z)^u )
       / (4^L L M^E)
  + O_(u,δ,L)(M^(−E−1)).
```
In the isolating-cut regime, summing the increments to the earlier radius yields the entire rejection probability. This is a hierarchy of truncated-probability differences: at a given absolute order one must still include subleading terms from earlier lengths.

## Why the coefficient factors

Fix one end. For an ordinary endpoint v, a neutral increment is u−1−λ_without_v−e_v+m, with e_v the kept indicator in row v and m the number of ground lifts. At ground it is u−λ−m, with λ the total number of omitted ordinary contacts. Failure requires at least E row-site omissions. At exactly E an ordinary event must keep row v and buy zero ground contacts at every site. A ground event must buy both ground contacts at every site. In either case all L increments have sum −1. No other pattern reaches this small an omission count.

If one specified row omits i particular contacts and keeps the rest of the L listed contacts, it has probability (δ)_i (M−δ)_(L−i)/(M)_L = (δ)_i M^(−i)(1+O(1/M)). Keep the ordinary row v, when present, as a factor 1+O(1/M). The fixed two-ground-bit pattern has probability 4^(−L)(1+O(1/M)) either way. Summing over omission choices in each row, before any prefix constraint, therefore gives the coefficient of P_L^(u−1) or P_L^u with that ground factor.

Now rotate the **columns**, preserving the named omission rows. Among the L rotations of any integer increment word of total −1, exactly one has nonnegative proper prefix sums: begin at the first minimum of the partial sums indexed 0 through L−1. Before wraparound, later sums are at least that minimum. After wraparound, earlier sums are strictly greater and hence still nonnegative after losing one. Conversely those two conditions force the first minimum. Since integer sum −1 precludes a proper period, every rotation orbit has size L. The omission weight is rotation invariant. This proves the divisor L without assuming the ground increments are bounded below by −1.

## Why overlaps do not change this coefficient

If an ordinary end has a minimum-omission event, its ordinary contact is present and both ground contacts are absent on the whole support. Every other transition therefore sees a nonnegative increment at every site of that support. If the event is instead at ground, both ground contacts are present, so all ordinary increments there are nonnegative. Any competing end which fails, whether at a shorter length or the same length, must thus use a missing-contact flag outside the support: without an outside omission, every outside increment is also nonnegative. At the identical gap end no shorter prefix fails by construction. The number of tested ends and lengths is bounded and each extra specified omission costs O(1/M); nonminimal events cost that extra power as well. This gives the stated increment, even on layouts where the two inspections overlap physically.

## A new coefficient at four transitions and deficit two

For u=3, δ=2, L=3, P_3(z)=1+6z+6z². At E=4, the coefficients of its square and cube are 36 and 756. The first newly exposed third-site contribution is consequently
```
Q_3−Q_2 = (3 H_3 + 63 G_3)/(16 M^4) + O(M^−5).
```
Literal enumeration of the row-site masks with proper-prefix checks gives weighted counts 12 and 252 before the factor 1/64. At L=2 the general formula specializes to Euler's coefficient. In particular an ordinary third site and a ground third site do not price the same: the ground effect here is twenty-one times as large.

Three archive transfers: the [fixed Ferrers carry sidecar](https://github.com/eliottcassidy2000/math/commit/8854717873e7020ff82e7be09f114ca0ab2304f1) keeps the named carries before compressing; the [Hoffman–Singleton omitted matching label](https://github.com/eliottcassidy2000/math/commit/2f2870dfebb282b6a409571724a6677075da77f6) suggests counting on the marked omission register before dividing by symmetry; [two-root precision and the dyadic stall](https://github.com/eliottcassidy2000/math/commit/753116cc9d98c3e91f71a750f44c8306f3da4e9d) distinguishes an additional nominal depth from a genuinely new resolving class. Latent interval banks only.
