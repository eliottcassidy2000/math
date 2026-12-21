# An analytic adaptive policy, and a two-lie lower bound

[Lagrange's exact decision replay](https://github.com/eliottcassidy2000/math/blob/21973c2a8c02e7415f238ea61061fb5bc3550daf/research/lagrange-gilbreath-fully-active-wheel-all-mixed-fault-frontier.md) finds 3e+s+2 adaptive reports for the four source rows. The upper bound below is a direct algorithm for every feasible budget. For e≤2 the lower bound follows without decision enumeration.

## Direct algorithm

Let D=2e+s+1. At every feasible depth the bank has at least D copies of one balanced cut (the pair test), and at least D cells separating the two words of either pair. The pair-test cells are disjoint from both within-pair menus. At the apex one crossed balanced cell belongs to both within-pair menus, but only one menu will be queried.

Read distinct pair-test cells until a side has e+1 nonerased votes. If the other side has m votes and b reports were erased, this used e+1+m+b attempts; m of the lies have definitely been spent. The selected pair is correct. Find its word by majority among 2(e−m)+(s−b)+1 fresh cells separating the pair, converting each answer to a vote for the indicated word. This consumes at most 3e+s+2−m attempts in total. Each stage individually uses at most D distinct cells from its menu. The proof is valid for any four-word bank with these inventory properties.

## Why seven reports cannot handle two lies

Allow unlimited copies of all singleton cuts and the usual balanced cut, but at most one copy of the crossed cut, and no third balanced cut. This relaxation includes the full aperture. For q binary reports remaining and lie allowances l_j (−1 for excluded), a necessary condition is the transcript packing bound Σ_j V(q,l_j)≤2^q, with V(q,l)=Σ_{i=0}^l binom(q,i). Each surviving word has that many reachable answer strings for a deterministic adaptive strategy. This use of packing does not presume a static bank.

Suppose seven reports suffice.
1. A singleton first, answered on its three-word side, leaves (2,2,2,1) and q=6; weight 73 exceeds 64. Therefore begin balanced; allowances now (2,2,1,1).
2. A singleton second, answered on its three-word side, leaves q=5 with weight at least 34>32. A second cut of the first balanced type can keep both favored allowances at 2 and push the other two to 0, also weight 34. Therefore the two balanced cuts must both have been used, exactly one each. Every transcript now has allowances (2,1,1,0), with the allowance-2 and allowance-0 words in opposite grid corners.
3. The only remaining balanced type groups the allowance-2 word with one allowance-1 word. Answer that side: allowances (2,1,0,−1), weight 17 at q=4, exceeding 16. A singleton at any word other than the allowance-2 word, answered on its complement, also exceeds 16 (minimum 18). Hence query the allowance-2 word alone. The adversary answers its complement, giving (1,1,1,0), q=4 and weight exactly 16.
4. Any next query must split this weight perfectly. With q=3 afterwards, the differences between keeping and reducing the four allowances are 3,3,3,1 (the appropriate binomial coefficients). A perfect split would partition these weights into two sums 5, which is impossible even with arbitrary subsets.

The bound for one lie follows already at q=4, where 4V(4,1)=20>16; zero lies needs two bits. For s erasures an adversary may announce erasures on the first s queries: any residual policy still has no more access to the crossed cut than the relaxation above. Thus the analytic lower bound is 3e+s+2 for e=0,1,2. [Littlewood subsequently gave the matching lower bound for every e](https://github.com/eliottcassidy2000/math/blob/bac80f23747e80f3add9a2cf49cab87bb70dc6e0/research/littlewood-gilbreath-three-candidate-adversary-all-fault-budgets.md): start with any three words, each with e+1 lives; while all three survive answer with a majority, spending at most one life per report. With two surviving words, keep spending lives until both have one left. This yields the general lower bound without the cut inventory. These are reports on four wheel words, not a prime realization or a leading-wall estimate.
