# Shared binary cooling credit needs a majority-sized Pascal bank

For one full quadratic block, [the sharp short-bank result](https://github.com/eliottcassidy2000/math/blob/7f4ea45ce1e3b69896384505a4e06a52c9518de8/research/lagrange-gilbreath-dyadic-burst-sharp-short-bank-quadratic-credit.md) uses 49 columns on 64 residues. If several blocks read the **same** unseen parity tape, minimizing a sum of their live counts is different from minimizing their counts independently. Even for individually quadratic blocks, three can require **61** columns and five can require **all 64**. This model is for a combined sum of live hits in certified binary blocks; it does not identify a deadline requiring a separate quota in every block.

## Setup and theorem

Let x range over k low address bits. A shared passive flip f(x) toggles all bits in every selected block at low address x; the blocks use the same low address labels and bias signs are recorded in those labels. Assume the number b of blocks is odd. At each address the imbalance (number of zeros minus number of ones before f) of block i is A times (-1)^g_i(x), with the same A>0 for every block and address, and deg(g_i) <= s. Counts of balanced extra cells do not matter. Thus f=0 leaves a positive imbalance low count, while f=1 costs A more there. The independent-address minimizer of the **combined** sum is uniquely h=Maj(g_1,...,g_b).

A length-t Pascal bank consists of masks 0,...,t-1; by Lucas's theorem mask j is the squarefree monomial selecting the bits in j. Put D=2^floor(log2 b), r=min(k,sD) for s>=1. Then the exact universal number of initial columns that can always attain the independent-address minimum is

    2^k - 2^(k-r) + 1.

For individually quadratic zero-phase blocks with full, constant equal nonzero imbalances, use s=2: the fixed-polar translation argument in the single-block reference makes each g_i quadratic. Conversely the lower-bound examples below take each block independent of any high bits; one bit per low address is enough, and copying each bit A times gives equal imbalance A. The statements include k=0 with bank length 1. If s=0 the universal answer is also 1, given the need for a constant flip.

## Degree and sharpness

The coefficient of a j-variable monomial in b-input majority, with threshold T=(b+1)/2, is 0 for j<T and otherwise binomial(j-1,T-1) modulo 2. This follows by summing its truth table on that coordinate face and using the adjacent-binomial identity. Write u=T-1; then b=2u+1 and D/2<=u<D if b>1. At j=D all bits of j-1 are ones. For D<j<=b, j-1=D+v where v<=2u-D<u; v cannot contain the bitmask u. Thus the coefficient at j=D is 1 and coefficients above it vanish, by Lucas. For b=1 the statement is immediate. For general background on this truth-table/monomial conversion see [Canteaut and Videau, Section II](https://www.rocq.inria.fr/secret/Anne.Canteaut/Publications/Canteaut_Videau05.pdf#page=3).

Boolean substitution makes deg(h)<=sD. The largest mask of weight <=r is M=2^k-2^(k-r), proving sufficiency.

For necessity take a maximal D-variable monomial of majority and turn the other arguments to zero. Put v=ceil(r/s) for r>0. Select v of those variables. The v-fold derivative as a polynomial in the other D-v variables is nonzero, since it contains their full product. Fix those remaining variables at a point where the derivative equals 1. The resulting v-input function has nonzero full monomial. Partition the top r low bits into v nonempty disjoint groups, each of size at most s, and substitute each group's monomial for one input. The target flip has coefficient 1 at mask M, and the unique optimum therefore cannot be achieved with t<=M. The proof does not require the g_i to be independent; the shared phase is exactly the constraint. This also yields the cutoff if the actual Boolean degree of an arbitrary fixed fiber-voting function is D, by the same derivative argument.

## Exact cost at the last failing bank

More generally take arbitrary combined imbalance W(x), possibly zero. Choose h(x)=1[W(x)<0] (arbitrary on ties). The excess over independent-address optimum at a flip f is the sum of |W(x)| over disagreement sites. At t=M the only excluded monomials contain all r top bits. Accordingly the bank is exactly the set of functions with even XOR on each top-r face (fix the bottom k-r bits). One direction is by XOR; the converse follows by independence of the face constraints or uniqueness of their Boolean expansion. The exact excess at t=M is therefore

    sum over top-r faces with odd XOR of h, of min_{x on that face} |W(x)|.

An odd face requires at least one change; changing its cheapest address attains the bound independently of other faces. A tied address has zero price, so the result is independent of the tie convention.

For k=6 and b=3 choose masks (48,12) for g_1,g_2, and g_3=0. The target is their product, mask 60. If each block has one cell per residue, the unrestricted sum minimum is 28 of 192; with 60 columns it is 32, since four faces each cost one. With 61 it returns to 28. For k=6 and b=5 choose masks (48,12,2,1) and a fifth zero function. The threshold-three-of-four vote has a nonzero coefficient on all six bits. The full minimum is 85 of 320; with 63 columns it is 86, because the unique face is odd and contains an address of combined absolute imbalance one. The number 61 is also the cutoff for [one cubic fixed-high-quadratic block](https://github.com/eliottcassidy2000/math/blob/235f4c722415bd97e342aaaee56efe7875e335a7/research/euclid-gilbreath-sharp-pascal-bank-higher-degree-fixed-high-quadratic.md), but here the quartic comes from a majority of individually quadratic signs, not completing the square in a cubic register.

## Checks and scope

Checked the degree formula for all 256 odd b<=511 by Pascal recursion. Checked the weighted face-cost identity against every permitted bank flip for 1,800 deterministic small cases (k=1,2,3, each r=1,...,k, 300 cases, arbitrary target signs and weights 0,...,8). The 64-residue witnesses evaluate to (28,32) and (85,86) by the displayed face formula.

The face rule works with measured or synthetic binary words; the majority degree bound specifically assumes constant equal nonzero imbalance. Real prime prefixes need their own evidence for that assumption, an integer-height charge, and a renewal argument. No step here implies the prime-adjacency constraint or the Gilbreath leading-one conjecture.
