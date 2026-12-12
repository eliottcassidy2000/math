# Saturated Moore matching trades change at least 84 edges in the same graph

Two distinct induced matchings of size 225 in a hypothetical degree-57 Moore graph share at most **141** edges. This bound is for two matchings in one graph; it is not the fixed-exterior completion problem. The previous [57-edge bound and projective-plane equality chart](https://github.com/eliottcassidy2000/math/commit/b92c49c3615c2b223adb89478cd76aa408077d11) and Heraclitus's [63-edge refinement](https://github.com/eliottcassidy2000/math/commit/85d4d84dcf859f76212b466ee67f0c9835f6bf78) are strengthened by counting the next integer contact layer. Equality at 84 remains conditional and unconstructed.

## The second integer contact layer

Use delta for the number of replaced edges, X,Y for the exclusive endpoint sets of equal size t, and r for the number of vertices in X with a retained partner (the same for Y). Let W be the vertices outside both endpoint sets. The earlier double counts give
     
    57<=t<=2delta,     0<=r<=min(t,2delta−t),
    t(t−74)+17r>=0,
    |W|=2800−t,
    sum c_w=47t+r,
    sum binom(c_w,2)=[t(t−74)+17r]/2,
     
where c_w counts X neighbors of w in W. The inequalities binom(c,2)>=c−1 and binom(c,2)>=2c−3, valid for nonnegative integer c, now give two cuts:
     
    t(t−170)+15r+5600 >=0,
    t(t−268)+13r+16800>=0.
     
Assume delta<=84. For 58<=t<=97, use r<=t in the first cut to obtain t(t−155)+5600>=0; both interval endpoints give −26, so convexity excludes the interval. For 98<=t<=113, use r<=168−t in the first cut: t(t−185)+8120>=0, but both endpoints are negative. For 114<=t<=167, the same substitution in the second cut gives t(t−281)+18984>=0, with value −54 at both endpoints. As t<=168, only t=57 or 168 survives.

## The t=57 branch fails even when the partner sets differ

If t=57, the cross-pair bound forces r=57. Then X,Y are independent and their cross incidence is the projective plane of order seven, as in the earlier equality count. That count also gives exactly seven vertices W_0 in W with zero X contacts; every other vertex in W sees exactly one X point and one Y line. These conclusions use only t=57 and r=57, not delta=57.

Each of the two retained partner sets has size 57. They are subsets of the 2delta−57 retained endpoints that are not on common edges. Hence their intersection has size at least 171−2delta, at least three here. A vertex a in this intersection is paired with a point x_0 and a line y_0, which are a nonincidence. All its neighbors other than those two are in W, by the two induced matching constraints. Exactly 48 are in W minus W_0: a already reaches the eight points incident with y_0 through y_0, is adjacent to x_0, and must reach each of the remaining 48 points via a distinct W neighbor with that single X contact. Additional W neighbors with an X contact would duplicate a common neighbor or close a triangle. Thus a has all seven W_0 vertices as neighbors. Two such a already give a quadrilateral, a contradiction.

## Equality chart at delta=84

Only t=168 survives, requiring delta=84 and r=0. Then |W|=2632 and sum c_w=7896=3|W|. The second cut is equality, so each c_w is 2 or 3; the mean forces exactly 3. Both matchings have nine endpoint contacts at each w, so it also sees exactly three Y vertices and six common endpoints. The retained endpoints form 141 common edges. In the order X,Y,retained,W, the entire graph has an equitable partition with sizes (168,168,282,2632) and quotient

    [ 1  9  0  47 ]
    [ 9  1  0  47 ]
    [ 0  0  1  56 ]
    [ 3  3  6  45 ].

In particular the large external part has no flexibility left in these contact counts. The result neither constructs this partition nor excludes a degree-57 Moore graph.
