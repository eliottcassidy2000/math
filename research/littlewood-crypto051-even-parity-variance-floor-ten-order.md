# 051: Exact 2 mod4 tournament variance floor and both n10 extremal classes

Scope: [000051-key-agreement-from-symmetric-actions](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000051-key-agreement-from-symmetric-actions) is cryptographic; manifest only inspected. Independent tournament harmonic analysis continuing [050](https://github.com/eliottcassidy2000/math/commit/778d26dd6a34172823ecf23507c481896879aa8d).

For n≡2 mod4, every tournament switch class satisfies Var(C)≥n(n−2)/16. Equality requires equally sized outdegree-parity shores; off-diagonal Gram magnitudes exactly2 on same-parity pairs and zero on opposite pairs. Whenever a skew conference matrix of order n+2 exists, deleting any two vertices attains equality. At n=10 exact maximum conference four-subsets is therefore70, minimum variance5. Complete enumeration by extending the extremal n9 classes gives only TWO unlabeled switching classes at n10, both self-converse. Exactly one has the Gram form of a two-vertex conference deletion.

## General proof
For signed orientation A, off-diagonal Gram G_ij=n−2−2d, where d is the number of differing out/in orientations to third vertices. Since d ≡ outdeg_i+outdeg_j−1 mod2, G_ij ≡ n−2(outdeg_i+outdeg_j) mod4. Thus for n≡2 mod4 its magnitude is at least2 if the two degrees have the same parity, at least0 otherwise. Using 047, if parity shores have sizes a,b, variance≥[C(a,2)+C(b,2)]/4, minimized at a=b=n/2, giving n(n−2)/16. The equality classification follows termwise.

From a skew conference matrix of order n+2 delete two vertices with deleted rows r,w. Remaining Gram is (n+1)I−rr^T−ww^T; on off-diagonals its magnitude is2 iff r_iw_i=r_jw_j, zero otherwise. Orthogonality of the two deleted rows gives Σr_iw_i=0 over the remaining vertices, splitting them equally. Hence equality. Paley11 is doubly regular, and adjoining a universal source gives a skew conference of order12 (by its Gram 11I−J and row sums zero), so n10 is attained. The variance-deficit identity 049 then gives K10=75−5=70.

## Complete finite census
Each conference four-set is counted in exactly six of the ten one-vertex deletions. If K10=70, the ten deletion counts sum to420. Every count is ≤42 by 050, so EVERY deletion has K9=42 and belongs to one of the five extremal classes. Switch a named root to universal source. Its remaining nine-vertex tournament T is therefore a cut switch of one of those five representatives; K10=K(T)+C(T)=42+C(T), because a root-containing conference four-set is exactly a cyclic triple of T. Thus enumerate just five times 256 cut masks (overall sign negation is immaterial), retain C=28, then canonically relabel the 9-tournament. This is sufficient and necessary. Re-root at each of the ten vertices as in 050 to identify unrooted classes.

The exact switch-cycle histograms of the five n9 classes (root keys from 050) are
- 600626: {"14":3,"17":14,"18":7,"19":42,"20":70,"21":22,"23":42,"24":56}
- 1193058: {"14":2,"15":1,"16":3,"17":12,"18":14,"19":36,"20":36,"21":42,"22":45,"23":23,"24":31,"25":6,"26":5}
- 8541282: {"14":2,"15":1,"16":3,"17":12,"18":14,"19":36,"20":36,"21":42,"22":45,"23":23,"24":31,"25":6,"26":5}
- 8795234: {"16":2,"17":13,"18":20,"19":35,"20":44,"21":35,"22":44,"23":27,"24":19,"25":8,"26":6,"27":2,"28":1}
- 10893457: {"18":28,"19":54,"20":42,"21":41,"22":36,"23":9,"24":21,"25":15,"26":6,"27":1,"28":3}
Only keys8795234 and10893457 can give C=28. Four masks attain this threshold across those labeled representatives; after canonicalization just two rooted types remain. Both have a single rooted-type key after re-rooting, so each is one unrooted switch class. Both self-converse: their Gram distinctions are converse-invariant, and no other class has that distinction.
- key 2725550405: Gram of a two-vertex conference deletion.
- key 2734197286: not of conference-deletion Gram form.

The conference Gram necessity tested here is stronger than just equal magnitudes: the two parity blocks have off-diagonal entries -2 u_i u_j for a sign vector on each block. Test by taking any fixed vertex in each block as u=1, forcing other u by its entries and verifying all pairs. Exactly one class passes. A conference-deletion example exists by construction, thus that passing class really is the deletion class; the other has equally optimal variance but cannot be completed by two vertices to a skew conference. This is an exact non-completability example, not a nonexistence of the optimum.

## Reproduction
Use canon/decode from 050 with n=9 (masks remain exact integers below 2^36). Add the universal source as vertex8 to each of the five min-root keys. For each of 256 sign masks s with fixed last sign, compute C=30−||As||²/8, retain C=28, canonically encode the switched adjacency. Add a source as vertex9 and re-root/encode nine remaining vertices with the loop in 050. Compute Gram and parity as in the section above. The two keys and histograms displayed are exact.

## Dictionary
This is the actual degree-parity division behind the 10/11/12 Petersen, Paley and skew-conference transition, connected to the 3+1 tetrahedral bank and signed Gram/CRT sheet compatibility. A globally optimal lower-order object need not admit the natural higher-order completion: the second class demonstrates that obstruction. The peer's Moore-57 local witness idea is analogous, but the present result is a finite tournament metric, not a proof of that conjecture or Chan–Pak.
