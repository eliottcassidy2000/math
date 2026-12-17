# Mixed omission cones certify all two-prime omissions through 19,997

The [direct two-omission census through 5,987](https://github.com/eliottcassidy2000/math/blob/da1df2bbd0b42eb98006a4c84bb2d8557e6f38ca/research/gilbreath-reset-multiset-obstruction-versus-ordered-fold.md) found nine first failures, including one delayed pair. Using the [single-splice cooling certificate](https://github.com/eliottcassidy2000/math/blob/fbb4284bf29d2fed04f937e97b724bf415da64e5/research/littlewood-gilbreath-omission-cooling-and-separated-splice-certificate.md), there are the same nine through **prime 19,997**, among **2,541,392** pairs for which the wall has not failed before the second omission. Both 2 and 3 remain in the tape. All doubly edited half-gap tapes are entirely binary at depth **100**, even the ones which fail earlier.

## How to check all pairs without recomputing each tape

Let p_0=3 and index the genuine half-gaps from zero. Omitting p_(j+1) merges gaps j,j+1 into position j. A second omission p_(k+1), k≥j+2, puts its merged gap at position k−1 in the doubly edited tape. A depth-d cell i depends on both splices exactly when
```
max(0,k−1−d) ≤ i ≤ min(j, number_of_odd_primes−4−d).
```
Before this band the cell agrees with singly omitting p_(j+1), at i. After the band the cell agrees with singly omitting p_(k+1), at i+1. The latter index shift accounts for the first deletion. Inside the band compute the absolute difference of the two parents, retrieving an outside parent from the appropriate single-omission row. At the initial depth k−j−1 the previous band is empty **between** j and j+1, so the left and right parents come from the different single omissions. The only rows needed for a single-omission template are its own changed band and the genuine rows. For k=j+1 the two omitted primes are adjacent, so replace three consecutive gaps by their sum and use the one-splice recurrence with shift two.

At depth 100 any pair at separation k−j>101 cannot occur together in a window. The other nonadjacent pairs require just **374,778,175** integer cell updates in **220,750** mixed bands. No mixed output at depth 100 remains nonbinary. The separately merged adjacent case checks **2,258** bands, also all binary. For genuine and singly edited rows the [existing algorithm](https://github.com/eliottcassidy2000/math/blob/fbb4284bf29d2fed04f937e97b724bf415da64e5/research/littlewood-gilbreath-omission-cooling-and-separated-splice-certificate.md#replay), rerun with limit 100,000, certifies depth 100, hence certifies all unchanged portions here. Independently checked 20,130 mixed cells by forming their literal local doubly edited window and taking ordinary differences.

For the early leading values an independent ordinary right-edge replay of just the first **104 primes including 2** (through 569) is sufficient: before depth 100 an apex has at most 101 retained odd primes in its dependency window, and allowing two omissions uses at most 103 original odd primes. The original right-edge replay in the first link can use that truncated list. The resulting first failures are:
```
omit        first bad terminal   leading height
5,7          11                   7
7,11         13                   5
11,13        17                   7
17,19        23                   3
19,23        29                   3
23,29        31                   5
29,31        37                   5
47,53        59                   7
59,67        73                   3
```
All but the last occur at the first retained endpoint after the second omission. The last has one successful append after the second omission. There are 2261 odd primes through 19,997. Excluding the last prime and the anchored first odd prime leaves 2259 candidates. Of the binom(2259,2) pairs, 9019 have one of the four known single-omission failures before the second omission. A pair of adjacent omissions cannot have such a failure before the second omission.

## Many double clusters compose

This strengthens the finite single-splice spacing rule: allow any number of omissions in this prefix, as long as **every three successive omitted indices span at least 103 original indices**. A length-101 retained half-gap window contains 102 retained prime positions. If it contained three omissions, the first and third, separated by at least 103 original indices, would have at least 101 retained primes strictly between them (only the second omitted index lies there), in addition to both window endpoints. That needs at least 103 retained primes. Thus every dependency window at depth 100 coincides with one of the genuine, singly edited, or doubly edited templates. The row is binary and later rows stay binary. The entire leading-wall test for this class is consequently reduced to the first 104 original primes. This certifies whole families of separated **clusters**, not just separated individual faults. It does not prevent the nine early failures and gives no inference for the infinite unedited prime tape.
