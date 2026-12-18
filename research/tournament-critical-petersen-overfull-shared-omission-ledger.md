# The unrestricted far-overfull Petersen cutoff is 3q

The [two-lane envelope](./tournament-critical-petersen-overfull-sharp-two-lane-envelope.md) prices repeated-site reports and old-site capacities separately. They can instead be charged in the **same omission ledger**. The exact unrestricted excess therefore holds for all b,c≤q as soon as **a≥3q**:

    q(b+c)(a−q)+bc·2q.

The existing half-cap result at lower a is unchanged. This is an optimal value theorem in the stated range, not a claim that 3q is the true universal threshold.

## A combined count, without adding two competing lower bounds

Retain the [full-model reduction](./tournament-critical-petersen-overfull-half-cap-full-model.md): reset all AA flips, which loses at least 2q retained old-third reports per reset and creates at most b+c≤2q retained outside-A repeated-site reports per reset. A-only triangles become inactive. No need to reset BB or CC.

Fix a B label u. Write x for its canonical AB arcs, y=a−x for flipped AB, and f,r for its flipped and unflipped BC incidences. In particular f+r≤q. The previous lane argument already pays the endpoint losses if x≥r. It remains to consider x<r.

Use one pool of:
1. the q(x+f) active reports at AB-completing old sites, through a canonical AB pair or flipped BC pair;
2. the 2qy active old-third reports at the two other completing sets through flipped AB pairs (ignore any flipped BC reports there);
3. the xy repeated-A reports through one canonical and one flipped AB pair.

If t of the repeated-A reports are omitted, they use t of the total qx omission slots on the canonical AB pairs. Thus the first pool has at most qx−t+qf omissions. The second has no more than 2q² omissions, by the caps at u's pairs with its 2q old vertices. Adding back the t omissions in the third pool cancels exactly. The combined pool therefore retains at least

    2qy+xy−2q².

Subtract the baseline q(a+f−q) for this lane and the quota 2qr for losses on its unflipped BC incidences. The result is at least

    xy + q(a−2x−3q+f) ≥ x(q−x)+qf ≥ 0,

where the last two inequalities use a≥3q and x<r≤q. Unlike the separate estimates, this does not treat repeated-site omissions and old-site omissions as independent resources.

Use the symmetric count on each C lane. The pools are disjoint by singleton and old-site names; in particular the B lane counts flipped BC only at AB-completing sites, and the C lane only at AC-completing sites. An unflipped BC pair pays for its surviving ABC transversals together with its q old BC-completing reports. Endpoint quota 2q per changed incidence is enough: only min(a,2q)=2q is needed for that pair, and the lost transversals from either endpoint are capped by 2q. In the easier x≥r case one uses just the exact endpoint loss min(y,2q) per incidence, as in the linked earlier proof. Flipped BC pairs already contributed q in each lane baseline. Summing proves the lower bound. Euler's canonical-large-arc construction flipping the entire BC shore attains it.

At the level of one difficult lane the combined test cannot uniformly move below 3q: x=f=0,r=q makes the displayed sufficient inequality tight at a=3q. Any further gain in that direction needs constraints shared across lanes, rather than a better rounding of the same ledger.
