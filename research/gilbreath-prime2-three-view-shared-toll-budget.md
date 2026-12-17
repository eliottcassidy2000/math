# Ordinary toll atoms also share the three-view rank budget

The [three-selector bound](https://github.com/eliottcassidy2000/math/blob/260b29d740e0812f388db8867b8f2aa3df2aef15/research/gilbreath-prime2-three-selector-xor-sharp-endpoint-budget.md) charges each free ternary endpoint at most four ranks across the three views, but budgets the ordinary exterior and costly-turn atoms separately in each view. The same four-rank price applies to **each ordinary atom jointly**. Under the same actual-prime anchor and published finite half-gap cap, a prospective first failure therefore needs at least **3,502 surviving endpoints**, or **1,751 free alternating clusters**, after depth **33,554,431**.

## A common price for the two kinds of atom

After the depth cut, take finite Newton transforms in the high and low directions. An ordinary atom of degree D and shift c has joint matrix entry binom(c,D−Q(K+t)−u) modulo two, with Q=2P. This follows from the same finite-difference calculation as for a rational ternary endpoint, but with denominator 1. Reflected ordinary atoms can first be written in the unreflected coordinate using binom(x,D)=binom(D−1−x,D) modulo two. The even pure bank is one half of that joint matrix, the mixed bank is the other half, and the odd pure bank is their XOR before restricting row counts. Consequently the exact four-case table of the three-selector proof bounds their rank sum by four **before** applying the common cyclic low filter. The filter and the deletion of its final two columns cannot raise that sum. This proves the price for ordinary atoms. For ternary endpoints, use the existing four-rank bound **after** filtering and deletion. Both prices thus apply in the same final coordinates.

## Charge integer losses once

Let L≤735 be the total terminal loss after the cut, and F≤L the number of odd positive tolls there. There are at most floor(F/2)+1 odd runs, each with two exterior atoms. The number of costly active turns is at most L−F+ceil(F/2), as in the [turn cancellation proof](https://github.com/eliottcassidy2000/math/blob/2751085811834ad3d46eb107cf9738a0c8a1f2b2/research/gilbreath-prime2-pascal-turn-cancellation-deep-terminal-collar.md). Hence the joint ordinary rank loss is at most
```
4(2 floor(F/2)+2 + L−F+ceil(F/2))
 = 4(L+floor(F/2)+2) ≤ 6L+8 ≤ 4418.
```
This replaces the old bound 3(3L+4)≤6627. The three physical ranks after high projection sum to at least 3(8192−2048)−2. Deleting two low columns per view costs at most six. Subtracting the ordinary tariff leaves
```
3(8192−2048)−2−6−4418 = 14006
```
rank for the free ternary endpoints. If C free clusters leave B chains after dyadic merging, there are at most C+B≤2C endpoints. Therefore 4(C+B)≥14006, giving C+B≥3502 and C≥1751.

This only restricts a potential failure in the calibrated range. It does not assert that the remaining pattern is arithmetically possible or impossible on the primes.
