# How many addresses can conceal a four-branch obstruction?

**PROVED, with finite integer certificates.** Take the exterior array of four arbitrary branches of a putative degree-57 Moore graph. Its 2,968 rows each select one slot in each branch. Let $z$ be a residue modulo 71 on each of the 224 slots. Assume only that the four selected values sum to zero on every exterior row.

1. If all nonzero entries use at most **five** values up to sign, each branch is constant.
2. The same conclusion holds for either $\{2,4,6,8\}$ or $\{2,4,8,16,32\}$ even after allowing an **independent nonzero multiplier on each branch**, arbitrary signs, arbitrary repetitions and zeros. Both lists also cover the three-state case by restriction. Translation of all the slots on branch $i$ by $b_i$ is also allowed when $\sum b_i=0$.

The four constants must sum to zero. If the array is an obstruction to eigenfunction interpolation, each constant must itself vanish by the branch sums. Nothing about the underlying matchings has been linearized.

## A frequency bound using the missing pairs

In a nonconstant solution **each value appears at most 49 times on each branch**. Suppose $D$ has a value $d$ with multiplicity at least 50. Use the notation of [the overlap proof](OVERLAP.md), taking triples on $A,B,C$ of sum $-d$. If $a=1$ then every list is constant, since every slot of $D$ occurs on an exterior row. Otherwise $M(x)\ge47$ for each $x\in A$ by the 53 distinct exterior routes, shifting the target by $-d$. Thus $38\min(70,2a-2)\le56(c-1)$. For $a\le35$ this contradicts $c\le a$. For $a\ge36$ it gives $c\ge49$. The hole count (4) of that proof now applies outside $-C-d$. It gives
$$
 405=15\cdot27\le(71-c)(a+b-71)\le168+6(127-2c)\le342 ,
$$
again impossible. This bound does not use the equations within the four branches.

## Why four sign classes fail without any computation

Let $N$ denote the exterior array in incidence form, and $D$ now the internal cubic adjacency as in [the quadratic test](ABELIAN.md#three-tests-on-arbitrary-matchings). The real kernel of $N$ consists exactly of the four branch constants summing to zero. Indeed the branch contrasts are invariant under $D$, and there $N^tN=56I-D-D^2$ has eigenvalues at least 44 since $\|D\|\le3$. The constants and contrasts do not mix under this Gram matrix.

Replace each nonzero unsigned value $s$ by a formal basis vector $e_s$, its opposite by $-e_s$ and zero by zero. Each exterior row gives an integral vector of signed counts, of $\ell^1$ norm at most four. Form a matrix $W$ of these rows. If two slots of the same branch have different values, take the difference $h$ of their formal vectors. It belongs to the rational row space of $W$ by the real kernel statement. But it lies outside the row space modulo 71 since the actual values annihilate $W$ without annihilating $h$. Thus rank drops modulo 71. Indeed adjoining $h$ cannot raise rank past the rational rank even after reduction.

Write $r$ for the rational rank. Some nonzero $r$-minor is divisible by 71. A row cannot have an entry of absolute value four because $4s$ is nonzero. Hence every row has length at most $\sqrt{10}$ and Hadamard excludes $r\le3$. At $r=4$ the determinant would have to be $\pm71$. At least one row has odd coordinate sum, else the all-ones vector is a null vector modulo two. That row has $\ell^1$ norm at most three. A lone entry of magnitude three forces divisibility by three, so its length is at most $\sqrt5$. But $\sqrt{5\cdot10^3}<71$. Hence the rational rank must be at least five.

## Five arbitrary sign classes

At exactly five classes we therefore need full rational rank five. Use magnitudes $1,\ldots,35$ for representatives modulo sign. Normalize a set by dividing by any member, taking magnitudes, sorting, and choosing the lexicographically least list. The [checker](check_addresses.py) enumerates all 9,276 normalized sets. Only 100 have rank five even on all formal zero-sum rows over their signed alphabet with zero adjoined.

To decide these cases keep the **individual slots**. For a label $x$ and an integer weight $f$ on the alphabet, let $L(x)$ and $U(x)$ be the least and greatest sums of the three weights on any triple of labels summing to $-x$. If labels $x,y$ occur in the same branch, then
$$
 53(L(x)-U(y))\le9(\max f-\min f).
$$
Indeed each slot sees 53 triples. In each of the other three branches their coordinates use the entire list except for three slots. Subtract the readings for $x,y$ and the full-list sums cancel. Negating both labels gives the same test with the reflected weights. The test applies to arbitrary integer features of the actual residue labels.

[Integer witnesses](separators.txt) are grouped by lines beginning `S` giving the five magnitudes. Weight order is zero, the five listed values and their negatives in the same order. To discover a witness one can maximize $L(x)-U(y)$ with weights in $[0,1]$ and two extra variables bounded by the triple sums, then scale and round. Only strict integer inequalities used by the checker remove pairs. A missed separation merely keeps an extra possibility.

Every actual branch alphabet must lie in a maximal clique of the remaining pair relation. Only cliques of size at least two matter by the frequency bound. Test all unordered quadruples with repetition that cover the five sign classes. Among 12,703 such quadruples none retains rank five on its possible rows. This proves the first result. In particular the previous [Fibonacci multiplier](../moore57_nonlinear_20261227/SEVENTY-ONE.md) $25$ has order five, so arbitrary changes **per slot** along one multiplicative orbit, including sign changes and zeros, cannot conceal a nonconstant solution.

## Moving the whole scale of each branch

For the second result normalize by a common nonzero scalar and individual signs, then permute branches. This leaves 2,109 unordered lists of scales. They include all powers of 25 chosen independently on the branches. The [finite search](moving.cpp) represents each slot by zero or a signed index into its own scaled list. Initially allow every zero-sum tuple. Only the possible values per branch must be tracked, since these determine the whole remaining tuple list.

* For any value $x$ still present in a branch and any other branch, at least two different partner labels must be possible, because $x$ sees 53 distinct slots and no value occurs 50 times. Remove values violating this condition.
* If two labels $x,y$ occur on one branch, then in each other branch their sets of possible partner labels have at least two labels in common. Indeed the two sets of 53 slots intersect in at least 50 slots.
* More generally allow different integer features $f_j$ on the other three branches. The right side of the preceding separator becomes $3\sum_j(\max f_j-\min f_j)$. To find a cut start with zero weights. At each iteration select a least-weight triple through $x$ and a greatest-weight one through $y$, add the first incidence vector and subtract the second. Test the exact inequality at each step. Stopping after 30 attempts never removes any pair by itself.
* For each branch collect all certified conflicts. Every possible list is contained in a maximal conflict-free subset. Recurse on each such subset of size at least two. A single conflict can also be treated by separately omitting each endpoint. Recursion only discards tuples, and identical sets of coordinate projections have identical remaining tuples. The search ends a case if a branch is forced constant or if the signed-count matrix, with separate columns for each branch, has no rank drop. For this last test the ranks modulo 71 and 1,000,003 suffice. Each row has length at most two, and there are at most 20 columns. A minor vanishing modulo both primes is zero since $2^{20}<71\cdot1000003$. Thus any rank drop at 71 would be detected.

After 30 iterations the four-address case needs no further tests. On five addresses **88** normalized scale lists reach a state with a rank obstruction and no further short cut. At such a node the program allows up to 1,200 iterations of the same separator and branches on the first strict conflict. This closes every remaining case. The 88 depends on the test budget and the ordering of tied triples. It is not asserted to be an arithmetic invariant.

The scale choices include independent Fibonacci steps. For example $25\cdot6=8$ modulo 71. A single address moving by powers of 25 can use the first result even if the exponent changes between individual slots. The second result admits several addresses at once but uses a common scale within each branch. Both arguments discard slot order and retain the distinct-partner condition.

Run `python3 -B check_addresses.py` for [the common-alphabet test](check_addresses.out). For the moving alphabets, compile `c++ -std=c++17 -O3 moving.cpp -o /tmp/moore-addresses` and run `/tmp/moore-addresses`. See [the exact counts](moving.out). These tests cover labelings only. They do not enumerate or assume a family of nonlinear permutations.

## What the result lets us prescribe

On any four branches choose up to five disjoint nonempty sets of slots. Give each slot a fixed sign. The signed sums over these sets on a global $-8$ eigenfunction modulo 71 can be prescribed **independently**, and the same holds on the $7$ eigenspace. Otherwise a nontrivial linear combination of their signed indicators would be a supported obstruction by the [restriction argument](OVERLAP.md). This would use at most five nonzero values up to sign. It must vanish, contrary to disjointness. For the moving case one can instead prescribe one weighted sum on each branch, with a nonzero weight vector on each branch drawn from the corresponding signed list including zero. Dual coefficients give precisely the independent scales, with a zero coefficient allowed because zero slots are permitted.
