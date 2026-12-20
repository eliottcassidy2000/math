# Exactly how unbalanced an optimal two-star panel can be

In the [global two-name optimum](https://github.com/eliottcassidy2000/math/blob/fc9ef6c57b65caf73b23bff9be874c5ff9dfb025/research/hadamard-gilbreath-two-name-panels-exact-global-even-depth-stars.md), put both star centers at the root of the unread triangle, and split the other n−5 leaves between them. Balancing suffices, but is not necessary. Here is the exact allowable imbalance within this family.

Write H=n²−(1+2p)n+2p+p² for the target norm multiplied by p², and let t be the larger leaf count. The opposite edge of the triangle always costs H, independent of the split. All other triangle edges, pendant edges and measured pairs have cost below H for n≥128. The larger center bridge costs 4n−8−2p+t(2n−6−2p). Therefore the split attains the global optimum exactly when

    t <= floor((H − 4n + 8 + 2p)/(2n − 6 − 2p)).

Set s=2t−(n−5), the absolute imbalance, with s congruent to n−5 mod 2. The condition is equivalently

    s <= ((3−p)n − 7 − p + p²)/(n − 3 − p).
    
For n≥128 and 0<p<1 the right side lies strictly between **2 and 4**. Subtracting 2 leaves numerator (1−p)n−1+p+p²>0; subtracting 4 gives −(1+p)n+5+3p+p²<0. In particular:

- For odd n, the optimal splits have s=0 or 2, for every p.
- For even n, s=1 is always optimal. The s=3 split is optimal iff pn ≤ 2+2p+p², or p ≤ (n−2−sqrt((n−2)²−8))/2.

The square-root formula follows from solving p²+(2−n)p+2≥0; its discriminant is (n−2)²−8. There is no s≥4 split attaining the optimum. Up to interchanging centers, the even case therefore has one or two optimal shapes depending on p. This is a classification within the two-star family, not an assertion that other optimal graphs do not exist.
