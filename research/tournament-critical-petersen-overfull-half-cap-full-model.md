# Full Petersen overflow up to half-cap on each small shore

Extend [the unrestricted two-singleton result](./tournament-critical-petersen-overfull-two-singletons-full-model.md) and [Euler's prescribed-large-arc result](./tournament-critical-petersen-overfull-face-sparse-shores.md). On a genuine projective face with occupancies

    a≥q,   0≤b,c≤q/2,

allow arbitrary new-new arcs and an arbitrary admissible omission bank. The exact excess above the one-apex baseline is still

    q(b+c)(a−q) + bc min(a,2q).

Thus the 2q threshold remains exact even when both smaller shores grow to half the cap and no newly generated arc is pinned beforehand.

## Reset AA; no need to pin BB or CC

Reset all flipped pairs of the large shore A to canonical. A reset pair eliminates its 3q old-third active reports, at least 2q of them retained; distinct reset pairs account for distinct reports. All A-only triangles become inactive. At most b+c all-new reports can become active for each reset pair, by choosing the third label outside A. Keep all such newly active reports rather than omit them. This improves cost strictly since b+c≤q<2q. Therefore AA may be assumed canonical. The lower proof does not require any restriction on arcs within B or C.

## Loss paid per lane

Fix a new B label u. Write x_0 and x_1 for the canonical and flipped AB counts at u, with x_0+x_1=a. Write f for the number of flipped BC pairs incident with u, and r=c−f for the unflipped BC degree. Use the B-at-AB-completing-old-site pool and the old-third plus repeated-A pool through the flipped AB pairs, as in the singleton proof. Their required retained counts sum to at least

    q(a+f−q) + P,
    P=x_0 x_1 + q max(0,q−f−x_0).

Indeed each AB-completing old vertex sees x_0+f active reports through u. Each flipped AB pair sees 2q old-third active reports outside the AB-completing old sites plus x_0 repeated-A reports; the latter reports have a unique flipped AB edge and are counted once. Distinct B labels have disjoint pools except for possible BC old reports, but each BC report here is named by its unique B. The analogous C pools are also disjoint: flipped BC old reports through the other lane use the disjoint AC-completing set, and no other old or repeated-site report belongs to both lanes.

Put T=min(a,2q). Crucially P≥r·min(x_1,T). If x_0≥r this follows from the product alone. Otherwise put m=min(x_1,T)≤2q. Then

    q−f−x_0 ≥ 2r−2x_0   since f+2r≤2c≤q,
    P ≥ x_0 m + 2q(r−x_0) ≥ r m.

The C lane has the identical inequality using b≤q/2. This is the exact place where the half-cap assumption is used.

For each unflipped BC pair, the q old-third reports at BC-completing sites and its surviving canonical ABC transversals form a separate pool. At least a−x_1(B)−x_1(C) of the transversals remain active, so that pair forces at least

    T−min(x_1(B),T)−min(x_1(C),T)

reports from its pool (a negative bound is harmless). Indeed the number lost from the target T is at most the sum of those two capped counts. The penalties P from both endpoint lanes cover all these reductions, counting precisely one charge per unflipped adjacent pair in each lane. Summing the baseline lane costs gives q(b+c)(a−q)+2q per flipped BC pair. Because 2q≥T, the two pools together yield at least the displayed formula.

The existing construction uses canonical AB and AC arcs, and flips the whole BC block if a>2q; its cap-respecting banks attain the bound. Hence the full model agrees with that restricted optimum throughout the half-cap rectangle.


## All smaller-shore sizes when a≥5q−2

The same full-model optimum also holds for **0≤b,c≤q and a≥5q−2**. In resetting AA, the possible new all-new reports number at most b+c≤2q, so cost cannot increase (strictness is unnecessary). Keep the same witness pools, with one alternative bound for each B/C lane.

If x_0≥r or x_1≤q, the original P covers its endpoint charges without any half-cap assumption. In the second case this is because q−f≥r, so for x_0<r one has P≥x_0 x_1+q(r−x_0)≥r x_1. For the remaining case x_0<r and x_1>q, price the flipped AB triangles by **old–B capacities**, rather than by AB capacities and repeated-A reports. At each old vertex outside P_AB there are x_1 active flipped AB incidences, of which at least x_1−q remain. Ignore flipped BC reports outside P_AB, so the named B and C pools stay disjoint even when their estimates are chosen independently. At P_AB keep the earlier x_0+f count. This gives a total lane lower bound of
     
    2q(x_1−q) + q max(0,x_0+f−q).
     
After subtracting q(a+f−q), its available excess is at least q(a−2x_0−q−f). Because x_0≤r−1 and f+r≤q,
     
    q+2x_0+f+2r ≤ q+4r+f−2 ≤ 5q−2 ≤ a.
     
Thus the available excess ≥2qr covers all capped endpoint losses. Retain the larger of the two lane estimates, not their sum. The rest of the argument and the construction are unchanged. This closes the far-overfull regime even with arbitrary small-shore arc patterns; the intermediate range outside the half-cap rectangle is not claimed.
