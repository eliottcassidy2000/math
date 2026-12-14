# Shadow-charged two-contact bound for marked centers

**Restricted Erdős #151 theorem.** Let G have maximum degree d>=3, and v a degree-d center. The isolated vertices I of N(v) are its neighbors through free edges (edges in no triangle). Put k=|I|, m=d-k, and take only outsiders U_0 seeing none of I. Let

    delta = m mod 2,
    D = m(d-2)-delta,
    t = 2|U_0| - D.

A safe (d+1)-set exists at the following sufficient thresholds, without restricting marks elsewhere:

| isolated sites k | sufficient t |
|---:|---:|
| 0 | 6 |
| 1 | 5 |
| 2 | 3 |
| 3 or 4 | 2 |
| at least 5 | 1 |

At degree nine and order 40 this permits three free neighbors with shadow up to **eight** outsiders, or two with shadow up to **four**, independently of other marks. Four free neighbors may have shadow up to 12. This is stronger in those cases than the [earlier shadow filters](https://github.com/eliottcassidy2000/math/commit/a30ffeeb498491c9bd23c0f829512ef568fc0e63), not a replacement for their different hypotheses in the one-leaf case.

## The marked sites stay put

Keep I in every exchange. Put T=N(v)-I; T has no isolate in its own link (or is empty). Every outsider being counted has all its contacts in T, and each site of T sees v and at least one link neighbor. Their aggregate exterior supply is at most D, by 2e(T)>=2 ceil(m/2). If failure persists, none of U_0 has zero contacts, and any with one has a free contact. The one-contact outsiders are simple mates at w distinct parents in T: two at the same parent can replace it, nonadjacent because of those free edges. This gives w>=t, and at most w-t outsiders in U_0 have at least three contacts. Therefore at least |U_0|+t-2w have exactly two contacts.

Run the [all-two-contact swap](https://github.com/eliottcassidy2000/math/commit/21ac6008c7335220c75159946f144d2636a5d1cb) inside T and U_0. Nothing new touches I. Exact pairs with a simple parent cannot repeat. The simple support graph H is triangle-free and K_(2,3)-free, because supports force the mate-to-mate edges and wedges force exclusive crossed blockers, even when representatives sharing a parent are adjacent.

Let c count exact two-contact outsiders crossing simple to nonsimple parents, and b those with both nonsimple. Then c<=w(m-w) by uniqueness, and c+2b<=(m-w)(d-2) by exterior incidence. Subtracting gives the lower bound E on simple support edges:

    E >= |U_0| + t - 2w - (m-w)(d-2+w)/2
      = [w² + (k-6)w + 3t - delta]/2.

In particular the difference from Mantel is at least

    [w² + (2k-12)w + 6t - 2delta]/4.

For k=1,t>=5 this numerator is at least (w-5)²+3. For k=2 the parity of m equals d's, hence D is even and t>=3 implies t>=4; the numerator is at least (w-4)²+6. For k>=3,t>=2 it is at least (w-3)²+1. For k>=5,t>=1 it is at least (w-1)²+3. These all give a strict contradiction to Mantel. At k=0,t=6, use [the four-vertex-margin case](https://github.com/eliottcassidy2000/math/commit/352b6c1fa9a0bf9cdeb6b8e66b3955387bede055): w>=6 and integer rounding leaves only a complete bipartite equality chart which contains K_(2,3). In the case m=0, any counted outsider already extends the safe neighborhood, consistent with the formula.

These are sufficient shadow tests only. The proof keeps the isolated neighbors fixed, so it does not address large shadows where a successful exchange may have to remove some of them.
