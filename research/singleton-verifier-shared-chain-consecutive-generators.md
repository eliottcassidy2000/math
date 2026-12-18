# One Fibonacci chain gives two consecutive exact-level generators

The [one-copy Fibonacci chain](https://github.com/eliottcassidy2000/math/blob/b299d2ca160fb0640dbcc76dd84e7a0882580f6a/research/littlewood-alternating-fibonacci-verifier-compressed-transient.md) realizes an exact-level period F_n on n+1 probes. Joining two separate chains is unnecessary. With only two more probes and one unpaired support, the *same* chain realizes the monoid ⟨F_n,F_n+1⟩ (here the second generator is the integer F_n plus one). At slope two and least eventual period one, permanent zero defect first occurs at F_n(F_n−1) on P=n+3 probes, asymptotic to φ^(2P−6)/5. The entire support list is linear in P.

## A shared integral slack

Keep the alternating two-chamber chain, its balancing probe, and its complementary exchanges. Name the chamber holding the first chain probe A, and call the other one B. With first weight t, the original chain and the balancing probe can fill both chambers to q t, where q=F_n. Add one probe u to A and one probe v to B. Enlarge the baseline chamber support and every complementary exchange to the new chambers, but do not add a new probe to either side of an old exchange equation. This preserves all old recurrence equations, and the balancing probe is left free until the chamber sums are equated.

Add the exchange (B minus v) union {u}, together with its complement, forcing u and v to have the same weight s at exact cost. Finally add the single **unpaired** support

    (B minus v) union {first chain probe}.

Do not take its complement. At cost 2k the chamber totals are each k. The new inequality is exactly k−s+t≥k, or s≤t. Because the added probes agree, the old balancing equation is unchanged: the old weights in each chamber still sum to qt. Hence exact integral cost is possible precisely when

    k = qt+s,    t,s integers,    0≤s≤t.

Conversely, each such pair produces a cover of cost 2k by using the old chain scaled by t and the two new weights s. The chamber supports force cost at least twice demand, and over the reals one can take t=k/q and s=0, so the fractional slope really is two. No unpaired constraint is needed to enforce strict positivity.

Writing qt+s=q(t−s)+(q+1)s identifies the exact-level monoid. It has least eventual period one. In residue r mod q (0≤r<q), its first exact level is r(q+1), so the last missing level is q(q−1)−1. At n=6 this gives q=8, 9 probes and stabilization at 56. At n=10 the same proof gives q=55, 13 probes and stabilization at 2,970. The old construction needed a separate block for each generator; here the two rays share all the chain weights and differ only in whether the paired slack is full.

This is a lower construction for the worst transient size of general repeatable singleton verifiers, not a matching upper bound or a realization by fixed Rule 30 offsets.
