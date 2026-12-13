# A Pascal-blind prime slot can choose between cold and hot merged apices

[The earlier reinsertion obstruction](https://github.com/eliottcassidy2000/math/commit/adbed4fba5a3cff894be73b42ed923cfb30e806b) held the terminal parity equal but did not make the inserted *slot* invisible. The following example does both.

For a prime subsequence p_0,…,p_n starting at p_0=3, put q_i=(p_i−3)/2. The parity of the half-gap apex is the n-th forward difference of q mod 2: the half-gap row is the first difference, and absolute values agree with signed differences mod 2. Therefore the apex parity is the XOR of q_i in the marked slots i that are binary submasks of n; this is the Pascal/K4 chart with the slot labels retained. If an insertion is at zero-based slot j and the enlarged word has n gaps, the *value* at the inserted slot cannot affect this parity when j is not a submask of n. Other slots may shift, so this assertion alone does not compare before- and after-insertion parity.

**Exact marked-slot counterexample.** Start with
```
3,5,7,11,17,19,29,31,37,43,67,79.
```
Insert either 71 or 73, both in slot 11. For either insertion the word has 12 gaps. The Pascal slots are exactly 0,4,8,12; they exclude slot 11 and give even parity. Nevertheless the integer apex after inserting 71 is 2, whereas with 73 it is 0. The marks for both insertions and both controls are:
```
inserted primes    initial last half-gap     full-shelf join tick   join height   apex
none                         6                       4                 1         0
71                           4                       4                 1         2
73                           3                       9                 1         0
71,73                        3                       2                 1         0
```
In each list, *all* prefix shelves join and every proper half-gap apex stays binary. No insertion and the insertion of 71 agree in parity, nontrivial merge tick, and merge height, but the remaining words behave differently. The stronger same-slot comparison, 71 versus 73, holds the whole marked Pascal readout fixed. This is an obstruction to a parity-only repair criterion, not a counterexample for consecutive primes.

**Replay.** Use the [right-edge and shelf endpoint recursion](https://github.com/eliottcassidy2000/math/commit/adbed4fba5a3cff894be73b42ed923cfb30e806b). At the last apex, the right-edge height words are respectively
```
none   6,6,3,6,1,6,1,2,0,1,0
71     4,2,8,7,1,0,6,5,3,3,2,2
73     3,0,9,9,0,2,3,3,0,1,1,0
both   3,2,1,8,0,0,1,4,0,2,0,1,0
```
The first failure with four omissions [at the same prime 79](https://github.com/eliottcassidy2000/math/commit/e200ff1bc1571dc48f6d3cdd71312334ca671792) uses a different subset; that result measures how close a witness can be to consecutiveness rather than how much an unchanged observation can hide.
