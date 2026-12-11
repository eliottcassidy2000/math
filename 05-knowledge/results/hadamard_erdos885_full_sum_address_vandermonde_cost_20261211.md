# Full sum-address law at minimum p-adic Vandermonde cost

The [first anchored resonance spacing price](https://github.com/eliottcassidy2000/math/blob/9336ca2d89c08ab395815a1485ceba0dfee35278) charges the first nonzero digit of a node sum. The same occupancy argument gives the exact price of the *entire* sum address, and counts how often minimizers occur.

Take n=p^h labelled p-adic nodes, one fixed at zero, where h≥1 and n≥3, and let V be their Vandermonde. Set S₀=n(n−1)/2 and put δ=S−S₀. Write r=min(v_p(δ),h), with v_p(0)=∞. Among distinct nodes with the *exact integral p-adic sum* S, the minimum valuation is
```
v_min(V)+h−r,  where
v_min(V)=n/2 · ((n−1)/(p−1)−h).
```
If r=h, equality is the ordinary complete residue system modulo p^h. Otherwise equality requires exactly one vacant residue a≠0 and one doubled residue b=a+δ mod p^h, with the two occupants separated modulo p^(h+1). Every such minimum occupancy pattern occurs. The exact sum may be chosen to every further digit without paying an additional Vandermonde digit.

## Proof

Count collisions modulo p^j, j≥1; the sum of the pair counts is v_p(V). For j≤h, the unique minimum occupancy pattern is equal occupancy, and deviating from it costs at least one. Equal occupancy forces S≡S₀ mod p^j, so every level j=r+1,…,h must pay. A single transfer from a to b gives exactly one extra collision at precisely those levels: below them a and b are in the same residue class. If the duplicate splits at level h+1, there is no additional collision at higher levels. Conversely equality forces level h to have exactly one missing and one doubled residue (the squared deviations sum to two), and no higher collisions. Its sum gives b−a≡δ. This also proves the balanced case.

Choose a realization of that residue pattern mod p^(h+1) with the required sum digit there. When n≥4 there is always a nonanchor singleton, even if the anchor is one of the duplicate occupants; changing its digit fixes the sum without affecting any splitting. When n=3, p=3, if the two duplicates are both nonanchor, translate their two high digits by the same amount to match the sum: multiplication by two is invertible and their difference is unchanged. In the other n=3 cases the singleton argument applies. Once the sum mod p^(h+1) is right, adjust any one nonanchor by a multiple of p^(h+1) to hit the exact sum without changing any separating residue. The restriction n≥3 is necessary: with n=2 the entire spacing is fixed by the exact sum of {0,S}.

## How numerous are the optimizing packets?

Sample the n−1 nonanchor coordinates independently Haar. Write P₀=(n−1)!/n^(n−1) for the probability of ordinary minimum spacing. For **each fixed nonzero** δ mod n, the joint probability of that address and its minimum spacing is
```
P₀ · n(p−1)/(2p).
```
There are n−1 possible missing residues a, and exactly one gives b=0. At b=0 the nonanchor labelings number (n−1)!; at each other b, two labels occupy the same residue so the number is (n−1)!/2. The probability of splitting at the next digit is 1−1/p in either case. This gives the displayed factor. In particular for p=2, conditioning on an odd sum-address change before specifying its digits has minimum-price mass P₀·n²/8, by summing over the n/2 odd changes. It generalizes the first smooth-door event to any address valuation: sum over (p−1)p^(h−r−1) residues of a prescribed r<h.

For n≥3 the finer sum digits remain Haar-uniform in the specified residue coset on the optimizing event. At the first finer digit the same singleton or odd-prime duplicate translation preserves the event; all further digits are unrestricted in the nonanchor variables. This is a local address-and-spacing theorem. It does not assert that the necessary sum address is attained by an integer square-difference grid.
