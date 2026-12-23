# Every binary clock fibre is a product of tournament score-gap metagraphs

Cycle 152/223, 000085 title only, independent finite combinatorics. This extends [083's canonical binary hull](https://github.com/eliottcassidy2000/math/commit/43765ff5e39d76c459882b8834414671ce260f3f) and [084's first-rung Landau dictionary](https://github.com/eliottcassidy2000/math/commit/c053f7f6500dcaab437d015cc6eef6a29f488476) to **all interior budgets**.

Let H be any binary hull on length L. Cut at all peaks and endpoints. Each interval is a valley: a>=1 low digits h-1 followed by b>=1 high digits h, length m=a+b<=L. On that interval the fine deficit q=H-P is a nonnegative integral profile with q_0=q_m=0. Define local scores
    d_i=i+q_(i+1)-q_i, 0<=i<m.
Then the exact correspondence is: fine profiles in this valley <-> tournament score sequences on m vertices with strict rank gap d_(a-1)<d_a. In particular the total number of fine blocks over H is exactly product of G(a,b) over its valleys, where G counts these strict-gap score classes.

Proof: put e_i=0 before a and 1 after a. Fine digit k=h-1+e_i-Delta q_i = h-1+i+e_i-d_i. The upper increment bound on k is equivalent to nondecreasing d_i-e_i, precisely a nondecreasing score sequence with strict rise at a. The Landau prefix slack of d is exactly q_j, nonnegative, and total exactly binom(m,2). This proves forward validity by Landau. Conversely such a score sequence has q>=0, endpoints0; d-e nondecreasing and its last <=m-2, so k>=h-1-(m-2)>=0 because m<=h+1. Its increments work, including across peak boundaries (the hull has a downward turn there and nonnegative q with zeros at peak). Hence it is a valid fine block in precisely that hull. This retains all named local profiles, not just the number of copies.

**Exact graph product, not merely cardinality.** In a fixed hull, the arrow constraint is q_i>=min_j [q'_j+H_i-H_j+c(j-i)]. If j lies beyond a peak k separating it from i, the directional triangular kernel satisfies c(j-i)>=c(k-i)+c(j-k) for same-sign displacements; H_j-H_k<=d(k,j)<=c(j-k). Also q'_j>=0 and q'_k=0. Thus replacing j by k cannot make this cost larger. It suffices to look only within the same valley, endpoints included; at peaks the arrow condition is automatic. On a valley H_i-H_j+c(j-i)=(j-i)(j-i+1)/2 - max(0,j-a)+max(0,i-a), independent of global h,r. Therefore this hull's **induced directed graph** is the direct product of the score-gap graphs on its valleys, with the displayed local slack erosion as arrows. All vertices have loops, so SCCs and their sizes factor as products (paths can be padded independently with loops). No assertion that the factors are conventional arc-flip metagraphs.

Converse complements gap a with gap b, giving G(a,b)=G(b,a). The entire clock vertex count is a weighted sum over binary rational-Dyck hulls, weight product G(a,b). The r1 case is the single valley (L-1,1), hence exactly the earlier unique-top dictionary. This generalizes from a single tournament to compositions of independently named tournament score spaces.

Exhaustive parity-symmetric strict-gap counts (row m, columns a=1..m-1):
- m=2: 1
- m=3: 1, 1
- m=4: 2, 2, 2
- m=5: 5, 4, 4, 5
- m=6: 13, 10, 10, 10, 13
- m=7: 35, 28, 26, 26, 28, 35
- m=8: 100, 81, 74, 73, 74, 81, 100
- m=9: 300, 242, 222, 214, 214, 222, 242, 300
Independent checks of all interior budgets through h8: 143 binary hull fibres exactly match the product of G counts; all 551924 ordered within-hull arrow tests match the factorized graph. Enumerate score sequences by Landau inequality to compute G; enumerate blocks by prefix and slope constraints as in 082 and hulls by 083, group equal hulls, test direct tropical arrows against each valley inequality. No failed cases.

Archive roots: [March block-transitive tournament product H](https://github.com/eliottcassidy2000/math/commit/fd5340a350f734e097615ee01a1a0492a19e23bd), [May recursive metagraph-summand graphs](https://github.com/eliottcassidy2000/math/commit/56a798ab2cb7554c69136df5747b15352bfdfc48), [THM-511 converse-odd score Fourier signal](https://github.com/eliottcassidy2000/math/commit/20ab07f3609750172fb72e08fd04f08bdc016d66). The product here is an exact graph factorization on recursively defined score-level objects, not an A000568 isomorphism count or proof of a conjecture about all tournaments.
