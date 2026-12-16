# At least 34,967,790 balanced Moore-57 factor choices are good on both sides

Condition on existence of a degree-57 Moore graph. Fix *any* perfect matching M and *any* decomposition of the remaining 56-regular graph into 28 edge-disjoint two-factors T_i. For a 14-subset I of the factor labels, let F_I=M∪⋃_(i∈I)T_i; its complementary opening uses I^c. Among the 40,116,600 choices of I, **at least 34,967,790** give **both** openings the following cut margin:

    |∂F_I(S)|≥610 for every shore with 29≤|S|≤1625,

and likewise for F_(I^c). Each such opening also has minimum cut **83** among cuts with both shores of size at least three. This gives plentiful choices of two strong openings, rather than one existential complementary choice. It uses the [two-diagonal expansion method](https://github.com/eliottcassidy2000/math/blob/f69f79dd3fb1c4bea16de4c8d07e88ef83fa420a/research/moore57-complementary-factors-two-diagonals-expansion.md), the shifted-spectrum improvement used in the parallel discussion, and a new intersection bound across *different* balanced splits. Unlike the [independent estimate for simultaneously positive spectral gaps](https://github.com/eliottcassidy2000/math/blob/bde68e6031c36817771e5e8fca504b1465681a45/research/ramanujan-moore57-both-complementary-factors-expand.md), the conclusion is a direct cut-size certificate, not a Laplacian eigenvalue lower bound.

## Bad choices must agree on at least five two-factors

Write N=3250, let I,J be two bad choices with witness cuts S,T, chosen on their smaller sides; each cut has at most 609 edges in its respective factor. The spectral one-cut bound is |∂F_I(S)|≥s(22−s/65) for s=|S|≤1625. For 29≤s≤1401 the concave bound is at least 29·1401/65>609. Thus the witness sizes satisfy s,t≥1402, and u=N/2−s and v=N/2−t are in [0,223].

Use the four intersection cells A,B,C,D of the two cuts, of sizes a,b,c,d. As in the [two-diagonal method](https://github.com/eliottcassidy2000/math/blob/f69f79dd3fb1c4bea16de4c8d07e88ef83fa420a/research/moore57-complementary-factors-two-diagonals-expansion.md), contacts E(A,D) and E(B,C) cross both cuts. The adjacency eigenvalues on centered vectors are 7 and −8, so A+(1/2)Id has norm 15/2 there, constant eigenvalue 115/2, and unchanged contact counts between disjoint sets. For disjoint X,Y the centered mixing error is (15/2)√[x(1−x/N)y(1−y/N)]. Sum the two diagonal inequalities and use AM–GM. The total error is at most 45N/16, since a²+b²+c²+d²≥N²/4. Also

    ad+bc = N²/8 − (u²+v²)/2 + 2(a−(2s+2t−N)/4)².

Hence there are at least (35/8)N−(115/(4N))(u²+v²) such contacts in the full graph. The two openings can cover at most 1,218 of them, by charging each contact in their union to the corresponding bad-cut budget.

Let r=|I∩J|. Exactly r two-factors are missing from F_I∪F_J; M is always included. Each missing two-factor contributes at most 2[min(a,d)+min(b,c)] diagonal edges. Now |a−d|=u+v and |b−c|=|u−v|, so this bound equals N−2W for W=max(u,v). If r≤4, full diagonal contacts are at most 1,218+4(N−2W). Subtracting from the spectral lower bound leaves at least

    (3/8)N − 1218 + 8W − (115/(2N))W²
      = 3/4 + W(8 − (115/(2N))W) > 0.

This is a contradiction for all 0≤W≤223. No census of cuts is used. Thus the bad 14-subsets of [28] form a 5-intersecting family.

## Count all balanced splits, not just one pairing cube

By [Ahlswede–Khachatrian's Complete Intersection Theorem](https://doi.org/10.1006/eujc.1995.0092), the maximum size of a 5-intersecting family of 14-subsets of [28] is the largest of the standard threshold families |I∩[5+2i]|≥5+i. The sizes for i=0,…,9 are

    817190, 1540710, 2069784, 2409240, 2574405,
    2574405, 2409240, 2069784, 1540710, 817190.

The other eligible threshold families are empty. This list is direct integer arithmetic: for each i sum binom(5+2i,j)binom(23−2i,14−j) over j≥5+i. At most 2,574,405 choices are bad; at most twice that fail on I or I^c. The resulting lower bound is 34,967,790 oriented choices, equivalently at least 17,483,895 unordered complementary splits (about 87.16% of them).

For smaller shores, triangle-freeness gives ≥83 at s=3 and makes a three-vertex path attain it. For 4≤s≤28 the one-cut spectral bound is >83; for s≥29 the new choice guarantees ≥610. Thus both selected openings meet the cut hypothesis for the [arbitrary-cut arbitrary-cut decoder at general half-degree](https://github.com/eliottcassidy2000/math/blob/7eb9a64252d1f8a2fdfce790e198889750d98bbf/research/arbitrary-cut-recovery-triangle-free-factor-small-shores.md), here at 28 wrong reports. This is conditional on the graph existing; it gives a family-size and cut-margin guarantee, not a construction of the ambient Moore graph.
