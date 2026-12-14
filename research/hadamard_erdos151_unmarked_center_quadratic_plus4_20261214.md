# Erdős #151: one unmarked center suffices four vertices above the quadratic boundary

**Restricted theorem.** For every maximum degree d>=6, a graph of order at least floor(d²/2)+4 has a safe (d+1)-set if some degree-d vertex is unmarked. All other degree-d vertices may touch free edges. Free means lying in no triangle; unmarked means incident with no free edge; safe means containing no ambient maximal clique of order at least two. This trades four extra vertices for dropping *all* restrictions on which neighbors are touched, as compared with the [near-half result at the exact boundary](https://github.com/eliottcassidy2000/math/commit/5d01f5a31e9bbf3b9b92a0285bfabf9205354980).

Retain the unmarked degree-d center v, its neighborhood S, and enough other vertices to reach n=floor(d²/2)+4. The center stays unmarked since a witness triangle for any of its edges lies in N[v]. Safety in this induced graph lifts to the original. Let u=n-d-1. Every link site sees v and a link neighbor. Put delta=d mod 2. The exterior contact supply from S is at most D=d(d-2)-delta, since the link has at least ceil(d/2) edges.

Under failure, every outsider requires at least two S-contacts, except the w simple mates: a simple mate has exactly one contact, necessarily free, and its parent cannot have another simple mate (replace that parent by both). Thus w>=2u-D=6, and at most w-6 outsiders can have at least three contacts. There are at least u+6-2w outsiders with exactly two contacts.

Use the [full two-contact support chart](https://github.com/eliottcassidy2000/math/commit/21ac6008c7335220c75159946f144d2636a5d1cb). An exact contact pair with at least one simple parent can occur for at most one outsider: the two outsiders and a simple mate could otherwise replace the pair. The support graph on the w simple parents is triangle-free and K_(2,3)-free. The wedge argument needs neither of the representative's contacts to be free: an edge between two representatives sharing a parent is never free, and the four newcomers can span at most a four-cycle, not a triangle.

Let c count exact two-contact outsiders using one simple and one nonsimple parent, and b count those using two nonsimple parents. Uniqueness gives c<=w(d-w). Nonsimple parents spend at most d-2 exterior slots each, so c+2b<=(d-w)(d-2). Hence b+c<=(d-w)(d-2+w)/2. The number m of simple supports therefore satisfies

    m >= u+6-2w-(d-w)(d-2+w)/2
      = (w²-6w+18-delta)/2
      = w²/4 + (w-6)²/4 - delta/2.

For w>=8 the lower bound is strictly above Mantel's bound. For w=6 or 7 it gives at least floor(w²/4) edges after integer rounding. At equality Mantel gives K_(3,3) or K_(3,4), both forbidden by the wedge obstruction. This proves the result.

The cancellation is exact: count cross supports on both shores without duplicates, then charge same-side contacts twice before projecting. The remaining threshold depends on w alone. At order floor(d²/2)+3 the same calculation gives (w²-6w+12-delta)/2 instead. Combined with the simple-support codegree bound, that restricts a possible untouched-center counterexample to four through seven simple mates. This is not a proof at the exact quadratic boundary.
