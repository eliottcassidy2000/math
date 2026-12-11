# An explicit even minimal seam support and its three root classes

[Euler's seam split](https://app.slack.com/archives/C0CR5PHT4LR/p1796995771902679) obtains the split (n−1,n/2−1) by coefficient extraction. The [relation-forest criterion](kaczynski_honeycomb_minimal_physical_mark_support_and_integral_content_20261211.md) gives an explicit support with that split and a different marked-root pattern from the full two-seam amplitude. It also distinguishes the integral readout at the two parities.

Take n=2m, A_i=(i,i), B_i=(i+1,i) in (Z/n)^2. Mark every A except A_0 and mark B_1,…,B_(m−1). Use any nonzero gains at these marks, scaled by sufficiently small ε. There are (3n−4)/2 marks and the repaired rank is n²−2.

## The relation graph

In the candidate adjacency graph, two sites are linked when they share a first coordinate, second coordinate or coordinate sum. The first two links from A_i go to B_(i−1), B_i. The third links antipodal sites on the same seam, A_i–A_(i+m) and B_i–B_(i+m). The selected B_1,…,B_(m−1) connect A_1,…,A_m in a subdivided path. Every other selected A is a pendant antipodal partner of one of A_1,…,A_(m−1). Thus the selected mark graph is a tree. Expanding it to the relation sites leaves three isolated cosets: first coordinate 0, second coordinate 0, and coordinate sum 1. These are the only links with both candidate endpoints missing, namely the A_0 links to B_(n−1) and B_0, and B_0's antipodal link to B_m. There is one isolated site of each color and every other site belongs to the main component. The component population matrix contains the three coordinate rows, so the optimum is attained.

In this integral frame the difference and sum constraints have primitive maximal minors: eliminating along the relation forest leaves those three unit rows. This contrasts with the odd square's smallest positive index n in the same difference-coordinate convention.

## The surviving kernel is a staircase, not the checkerboard

Take least nonnegative representatives i,j. In the leading-order skew reader the two kernel functions are 1 and
```
                     F(i,j) = −n ceil((i+j)/n).
```
To see this, identify a centered nonconstant kernel coordinate with three coset difference functions. After sign adjustment on the third, they have common value 1 on the big component and value −(n−1) at their three isolated coordinates, by the respective zero-sum constraints. Undo the differences: the first two potentials are −i and −j, while the third potential at sum residue k is k−n for k>0 and 0 at k=0. Their sum is F.

For a prescribed pair of roots p,q, take the maximal Pfaffian obtained by deleting both root rows/columns. Its leading coefficient at degree (3n−4)/2 is a nonzero common scalar times F(q)−F(p), up to the complementary orientation sign. Indeed the leading exterior product is the old top image wedge times the full projected wedge of all marks. Its complementary area form is proportional to the wedge of the two kernel functions. Consequently the first-order-optimal root pairs are *exactly* the cross pairs of the three regions i+j=0, 1≤i+j≤n, and i+j>n. Their sizes are
```
     1,       (n²+3n−4)/2,       (n−1)(n−2)/2.
```
The two-step pairs have twice the magnitude of the neighboring-region pairs. This is a leading-coefficient law for this particular minimal support. The full two-seam amplitude gives opposite-checkerboard roots instead; sparse support can even keep a same-parity pair, such as (0,0) and (1,1).
