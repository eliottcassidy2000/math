# Cyclic window tests: every Boolean coefficient is a marked gap check

For a binary n-ring, accept iff every window of width w, 1≤w≤n, meets a one. Use complementary bits y=1+x and let M be the set of positions *missing* from a monomial. The full-support coefficient (M empty) comes from the [cyclic return trace](https://github.com/eliottcassidy2000/math/blob/f8bcf0489eaedbaf980731ce5bb48e1384e04eae/research/gilbreath-circular-window-parity-degree-and-seam.md). All other coefficients have this single test:

**For nonempty M the coefficient is 1 iff each positive clockwise gap between successive marks is 0 or 1 modulo w+1.** For a lone mark the gap is n.

Indeed each gap of length g breaks the included positions into a path of length g−1. Expand the window product over F₂, keeping its union marked. Every chosen window has to avoid M, and covering each included path is independent of the others. An empty path contributes 1. For a nonempty path the [open-window coefficient](https://github.com/eliottcassidy2000/math/blob/ff76a2b6e19c35075b7826c76b86376bf19bb5de/research/gilbreath-sliding-window-exact-adaptive-xor-cost.md) is 1 exactly at lengths 0 or −1 mod w+1, which gives the test. In the exceptional ring w even and (w+1)|n, if |M|<w+1 then this reduces to **all marks in the same residue class**: the sum of the individual gap residues must be 0 mod w+1, and fewer than w+1 ones cannot sum to a positive multiple. At |M|=w+1 there is a second possibility, all gaps congruent to 1. The criterion was replayed for every nonempty set of marks on five rings (width/length 2/6, 2/9, 4/10, 4/15, 6/14).

## Two exact early-query constraints on the exceptional ring

Let a,b be masks for successive nonredundant parity queries on the complementary bits. Write A_r,B_r for the parities of the respective mask populations in residue class r modulo w+1. Let F be the legality function. Summing F over the binary cube gives zero; summing F y_i gives one; and for distinct i,j, summing F y_i y_j gives 1 iff i,j have the same residue class. These statements follow by summing the squarefree polynomial: the singleton read gets contributions only from the full and single-omission coefficients; the pair read gets those plus the double omission, with its two single omissions canceling.

Consequently the first query of any depth-(n−1) parity tree must have even weight. If it has odd weight, each of its two fibers has odd acceptance cardinality and hence full degree n−1 in its n−1 free coordinates; the first read plus that degree forces n reads. Even weight is also sufficient for *both restrictions to lose full degree*, not necessarily for a full decision tree.

On the branch a·y=t with a of even weight, either result of a second independent query b gives acceptance cardinality parity
[
 \sum_r(A_r+1+t) B_r .
]
To see this, use the fiber indicator (1+t+a·y)(1+s+b·y) for any second answer s. The constant and a terms give zero by even weight; the b and product terms use the preceding moments. If this parity is one, that second query cannot be used on this branch in a depth-(n−1) tree. As a concrete test for a branch-independent second query, both dot products B·1 and B·A must be zero. The constraints use only residue-class counts, but the full polynomial still needs the marked cyclic gaps. They describe the first two reads, not a solution to wider-ring optimality or to the prime-gap wall. See the [sharp width-two strategy](https://github.com/eliottcassidy2000/math/blob/1110f51121297af1aae7e286cf364eb2c1254620/research/gilbreath-circular-width-two-adaptive-xor-sharp.md) for a case where this information leads to an actual tree.
