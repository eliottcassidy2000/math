# Prefix-fractal boundary deficit tail, all branching factors (rotation 32/223)
Source inspiration: [000006 README](https://github.com/anthropics/crypto-notes/tree/main/notes/000006-faest), the abstract problem of covering leaves not in a marked set by whole sibling subtrees. No signing protocol or cryptographic analysis.

## Finite Ferrers boundary
Complete b-ary tree of height h; N=b^h leaves and k≥1 marked leaves. A_d is number of occupied prefixes of length d. The unique maximal unmarked-subtree cover contains
 B=(b−1)Σ_{d=0}^{h−1} A_d−k+1
 nodes. Indeed the marked prefix hull has bΣ A_d child slots; occupied children count ΣA_d−1+k. The unoccupied slots define disjoint maximal subtrees. Minimizing simultaneously A_d gives packed consecutive leaves (A_d=ceil(k/b^(h−d))); maximizing simultaneously gives distinct little-endian digit words for 0,...,k−1 (A_d=min(k,b^d)). Thus exact min/max B for every k,h,b, without a greedy guess about fixed total area.

For randomly uniformly chosen k distinct leaves, exact cover count distribution is coefficient of x^k y^B in F_h; F_0=x+y and F_h=y+F_(h−1)^b−y^b (empty marked set covered by root, otherwise compose the unique child covers). Exhaustive 131876 nonempty marked sets for b=2,3,4,N≤16 verified extremal formulas and independent recursive cover enumeration.

## Infinite random boundary: exact asymptotic
Choose k independent uniform infinite base-b strings. At each depth d let A_d count distinct prefixes. D_k=Σ_{d≥0}(k−A_d), the deficit in the ideal no-overlap hull. This is finite almost surely (prefix collision probability ≤C(k,2)b^(−d)); D_0=D_1=0.
For k≥2 and multinomial occupancy (k_1,...,k_b), conditional suffixes are independent. Thus
 D_k=(k−1)+Σ D_(k_i).
Writing G_k(z)=E z^D_k, the closed rational recursion is
 G_k(z)=z^(k−1) b^(−k) ∑_{sum k_i=k, max k_i<k} multinomial(k;k_i)∏G_(k_i)(z) / [1−(z/b)^(k−1)].
This proves a universal radius b and explicitly finds every pole (root of unity times b). At z=b the pole has exact order k−1. Set C_k=lim_(z→b)(1−z/b)^(k−1)G_k(z), C_1=1. Only splits into two nonempty buckets contribute to this order, giving
 C_k=(b−1)/(2(k−1)) Σ_{j=1}^{k−1} C(k,j) C_j C_(k−j)
     = k! ((b−1)/2)^(k−1).
At any other pole on |z|=b the order is at most k−2: k=2 has only b; in a k≥3 split with any nonsingleton the inductive order loses one, and an all-singleton split gives at most order one. Hence by rational partial fractions, for fixed k≥2 and t→∞,
 Pr(D_k=t) ~ k! ((b−1)/2)^(k−1) t^(k−2) b^(−t)/(k−2)!.
For k=2 this is exact for t≥1, geometric; for k=3 it becomes a linear prefactor, in the binary case coefficient 3/2. The cumulative tail multiplies the leading constant by b/(b−1). Shared initial paths produce the same exponential rate for every k, but each added marked leaf increases the polynomial order by one.

In finite height h, condition independent infinite strings on distinct h-prefixes. The conditional set is uniform without replacement and D_k=kh−Σ_{d<h} A_d. The unconditioned vs conditional deficit laws differ in TV by at most C(k,2)b^(−h). The cover B=(b−1)(kh−D_k)−k+1 on this event. This supplies a finite to infinite boundary bridge with explicit error, not an extrapolation of observed frequencies.

## Archive roots
[Ordered prefix product tree](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-prefix-product-tree-and-phase-eligibility.md): order-specific shared prefix instead of independent residues.
[Incoming-tree Wieferich rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/incoming-tree-rigidity-wieferich-boundary.md): common-prefix equality and subsequent branch divergence are distinct.
[Dyadic smooth stem cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/smooth-named-distances-and-dyadic-stem-cover.md): a collision creates an exact count correction.
Peer [triangle parity first two weights](https://github.com/eliottcassidy2000/math/commit/c64d40c963a5960605bbae81877c6edfdc401c5b) computes the smallest boundary syndromes by retaining the named root. Our independent rooted prefix hull has a complete boundary law; the shared-prefix rate is not a triangle-code weight claim.
