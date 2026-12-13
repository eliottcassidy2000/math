# Private square-sum exits from a frozen bank

Start with the [square-sum endpoints](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/square-sum-endpoints) and [marked overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tiling-slides-golden-memory-square-sum-graceful-registers.md) cards. The [first-25 atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/first25_prime_pi_840_clock_20261204/README.md) gives the known 43–101 exit. The [hostile Ogg-prime control](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session32_square_monster_20261023/PRIME_BLOCK_CARDINALITY_HOSTILE.md) shows why ranks cannot be substituted for actual primes.

## Exact shared-exit law

Freeze any finite nonempty bank B of distinct positive integers, let M = max B, and label an exit x>M by its full contact set C(x)={a in B: x+a is a square}. For a<b, put D=b−a. Shared exits correspond bijectively to the factor pairs uv=D with 0<u<v and u=v mod 2, retaining exactly those for which x=((v−u)/2)^2−a > M. Proof: x+a=k², x+b=l² implies (u,v)=(l−k,l+k), with inverse k=(v−u)/2, l=(u+v)/2. Pairwise overlaps therefore become literally empty after a finite height, not just rare. In particular, D=2 mod 4 admits no overlaps at any height. For odd D the largest candidate uses u=1; for 4|D it uses u=2, provided that the partner is strictly larger. The function D/u−u decreases strictly for positive u. If no eligible pair exists, take the pair's last candidate to be minus infinity.

For each a, let L_a be the maximum of M and the largest candidate over pairs containing a. Then the first private contact **after L_a** is
`(floor(sqrt(L_a+a))+1)^2−a`,
and its successors are all subsequent squares minus a. Before L_a the finite factor-pair sieve returns the exact initial private contacts too. Consequently every fixed bank admits a private exit at every port; even the selected exits can be made pairwise nonadjacent. Choose them one at a time, adding the previous exits to the forbidden bank for the next selection. This attaches an induced set of new leaves while leaving all old labels and edges untouched. More specifically, a prescribed modular address x=r mod m is available at arbitrarily large height at port a iff r+a is square mod m: take k in one root progression beyond the finite cutoff. This also lets one force the exit to be composite, if desired. At prime-only exits the additional property is primality of k²−a; this construction does not supply arbitrary prime exits. An all-height infinite prime-exit rule even at a=2 would imply infinitely many primes of the form k²−2.

## What survives a Gram merge

For M<x≤X form the contact column v_x with named coordinates 1_{a in C(x)}. The Gram matrix G(X)=sum v_x v_x^T has exact diagonal floor(sqrt(X+a))−floor(sqrt(M+a)). Its off-diagonals are the finite factor-pair counts above (with x≤X), and hence stabilize exactly. The full Gram separates into fixed mixed terms and independently growing single-port diagonals. Equivalently, at every shared exit retain its sparse named column once; past the cutoff only singleton columns ever arrive. The normalized matrix tends to I at speed O_B(X^−1/2) in operator norm, by entrywise boundedness in fixed dimension. This too is partition-invariant: a coarser reading sums named coordinates; it cannot create any new arithmetic overlap, but can hide the physical port identity. In the prime bank, opposite odd classes mod 4 never share an exit; the port 2 is exceptional and may connect across this separation.

## The isolated first-25 prime ports (actual labels, not ranks)

Enumerating sums of two distinct primes in the bank through 97 gives exactly three isolates. Each array below lists all bank contacts of the first exit.

| Port | First integer exit / contacts | First private integer | First prime exit / contacts | First private prime |
| --- | --- | --- | --- | --- |
| 37 | 107 / {37,89} | 132 | 107 / {37,89} | 863 |
| 43 | 101 / {43} | 101 | 101 / {43} | 101 |
| 67 | 102 / {19,67} | 129 | 257 / {67} | 257 |

The prime exits 863,101,257 are also pairwise nonadjacent, so all three can be appended simultaneously: each isolated port acquires degree one, no old comparison changes, and no new edge appears except these three. The neighboring roots are 30,12,18. They are *physical* exits; the equal cardinalities in competing Ogg or torsion partitions are not used. The replay checks the pair law by two independent loops and certifies the minima. This is a frozen-bank extension theorem, not a Hamiltonicity result for consecutive intervals or an Erdős solution.
