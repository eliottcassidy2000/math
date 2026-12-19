# The minimum Rule 150 lane activity follows a cubic recurrence

Let (M(n)\) count the active lanes in the fixed column at distance (n) from the public Rule 150 singleton, in the sense of [the Fibonacci-polynomial activity law](https://github.com/eliottcassidy2000/abstract-structures/blob/d72bbc463b3b95539398fc6825126d8f86154161/abstract-concepts/rule150-fixed-column-activity-fibonacci-covariance.md). Write (m_h=\min_{2^{h-1}\le n<2^h}M(n)). Then

    m₁,…,m₅ = 1,1,2,3,5;
    m_h = m_(h−2)+2m_(h−3) for h≥6.
The minimum therefore grows like a positive constant times (\lambda^h), where (lambda>1) solves (\lambda^3=\lambda+2) (about 1.52138). In distance coordinates the sharp uniform lower exponent is (\log_2\lambda), smaller than the mean-growth exponent (\log_2\varphi) from [the exact Fibonacci sum](https://github.com/eliottcassidy2000/math/blob/b6a549aab042ff5d9435c7f3fda218d96925df6d/research/rule150-fibonacci-active-lane-exact-dyadic-sum.md). For example, the smallest count for (2048\le n<4096) is **89**, attained at (n=2901).

## Greedy dominance on the three counters

Write (J_n=F_n(1+z)) in (mathbb F_2[z]), and (D(n)=\mathrm{wt}(J_n+J_{n+1})). The doubling identities split the coefficient indices into even and odd. Thus a triple ((a,b,d)=(M(n),M(n+1),D(n))) has descendants

    (2a,d,a+b)       at 2n,
    (d,2b,a+b)       at 2n+1.
For example (J_{2n}=(1+z)J_n(z²)) and (J_{2n+1}=(J_n+J_{n+1})(z²)). Their difference uses (J_{n+1}) on even indices and (J_n) on odd indices, hence (D(2n)=a+b). The odd adjacent difference gives the same sum.

Sort the first two entries of each triple, putting (a\le b). The two descendants when sorted are obtained by sorting ((2a,d)) or ((2b,d)) and keeping third entry (a+b). The first is coordinatewise no greater than the second, and the map that selects this first child is monotone in all three coordinates. Consequently always doubling the smaller entry yields a sorted triple coordinatewise no greater than **any** triple at the same depth. Along the tree from (n=1), the first sorted entry is thus the minimum over all (M(n)) and (M(n+1)) in the dyadic block. This equals the minimum over (M(n)) alone: the only extra point is (M(2^h)=2^h), whereas (M(2^{h-1})=2^{h-1}).

At (h=3) the greedy triple is ((2,3,3)). Thereafter the inequalities (d\le2a) and (a+b\le2d) hold: the update is ((d,2a,a+b)), and the new second check follows from (d\le2b). For (h\ge4) the second entry is (2m_{h-1}). This gives (m_{h+2}=m_h+2m_{h-1}) and the displayed recurrence. Its companion matrix is primitive (cycles of lengths two and three), giving the growth law. Keeping track of whether the smaller counter was originally the left or right entry gives a minimizing address without scanning the block.

This is a spatial lower envelope for the additive rule, not a claim about a fixed Rule 30 column or prime-gap rows. The two spectral interpretations in the linked activity law inherit the same exact coefficient minima at block-aligned shifts and at sufficiently high lines.
