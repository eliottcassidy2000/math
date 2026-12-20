# Only three marked profiles can approach the five-site nonreflection edge

Use the notation of the [sharp capacity theorem](https://github.com/eliottcassidy2000/math/blob/c8021dac8a59eab19b83ed69f2b6be10ce9c752b/research/pascal-five-site-composite-sharp-capacity-threshold.md): q=2h+1, a non-reflected tie has word (a,−b,c,−d,e) with a+c+e=b+d=s>h. Suppose h→∞ and s/h→4/3. Up to reversal, every limiting profile is one of the following. The bounded odd digit is specified as an **integer**, not just a coordinate whose ratio to h vanishes.

| Bounded odd digit | Required integer value | Limiting normalized word |
| --- | --- | --- |
| Center c | 2 | (u,−1/3,0,−1,4/3−u), 1/3≤u≤1 |
| Endpoint a, positive | 1 | (0,−1/3,1/3,−1,1) |
| Endpoint a, negative | −1 | (0,−1,1,−1/3,1/3) |

These are necessary profiles, not a claim that every listed profile is attained. The two endpoint cases have the same zero after scaling but retain different sign information and different positions for their large digits.

In fact a fixed gap already eliminates all the other small digits: uniformly for s/h≥5/4+η with any fixed η>0 and all sufficiently large h, the bounded odd digit must be central 2 or endpoint ±1. Near the 4/3 edge, the table holds to error O(ε+1/h) in the normalized coordinates if |s/h−4/3|≤ε for sufficiently small ε.

## Proof

For any fixed lower bound s/h>1, each even magnitude and the two largest odd digits are bounded below by a positive constant times h: use the cap h and the two ledger equalities. In the exact trace identity

    4abcde = q [c(ab+de−bd)+ae(b+d)],

the right has magnitude O(h⁴). The remaining odd digit is therefore bounded independently of h, and nonzero by the zero-containing classification. If this digit is central k, put x=b/h,y=d/h. The equation gives 1/x+1/y=2k+O(1/h). Negative k is impossible; k=1 forces both x,y=1−O(1/h), which contradicts the exact equation as shown in the capacity proof: 4bd−q(b+d)<0 while ab+de−bd>0. For k≥3, letting S=x+y, the convexity upper bound 1/x+1/y≤1+1/(S−1) gives S≤6/5+O(1/h). For k=2 and S near 4/3, solve xy=S/(4+O(1/h)); the two roots x,y of t²−St+xy lie O(ε+1/h) from 1/3 and 1, since the limiting roots are simple. The sum of the two large odd coordinates then gives the first row.

If the bounded digit is an endpoint k, reverse to make it a, and put x=b/h,z=e/h. The trace gives 2kxz=z−x+O(1/h). For k>0 this implies x=z/(1+2kz)+O(1/h), while for k<0 it gives z=x/(1+2|k|x)+O(1/h). Since the other quantity is ≤1, the respective ledger equality bounds S≤1+1/(2|k|+1)+O(1/h), at most 6/5+O(1/h) for |k|≥2. For k=1, near-edge S forces x≥1/3−ε, so the strictly increasing rational function forces z=1+O(ε+1/h); the remaining coordinates follow by the ledger. For k=−1 apply the same argument exchanging x and z. This gives both endpoint rows. It also gives the gap claimed above (indeed the argument excludes the other digits above 6/5+η for any fixed η>0).

The classification retains the finite signed digit that disappears in a rescaled capacity picture. This is about formal carry ties, not prime adjacency.
