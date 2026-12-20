# The 19-guard Brier split gives twin obstinate progressions

[Fermat's 7/13 split](https://github.com/eliottcassidy2000/math/blob/fc047ab0b00f49585f051733a9bafff1066fa4d7/research/fermat-brier240-sign-split-seven-thirteen.md) turns each cardinality-optimal Brier template into a pair of **adjacent odd obstinate numbers**, in a full arithmetic progression. Here both numbers separately forbid a prime plus a power of two. This is different from [the two-sided obstinate construction](https://github.com/eliottcassidy2000/math/blob/ed388b31a63121270c4550d9753fdce807018b8d/research/nemenyi-brier240-obstinate-primes-translated-nineteen-guard.md), which forbids two additive signs at *one* target.

Assign the plus-cover residue 2^s mod q to N on its unique 13-prime sub-bank, and the minus-cover residue 2^r mod q to N+2 on the 7-prime sub-bank. The two CRT systems share only q=3. There N is 2, N+2 is 1, exactly compatible. All other prime constraints are independent. The combined modulus is twice the product of the 19 guards. Over a period of 240, for every template and at both targets I checked that no candidate can equal its covering prime: for target T and each guard q on its side, the equation 2^n+q≡T modulo that side's entire modulus has no solution. Thus no enlargement of the modulus is needed for gap two.

The 24 minimal templates give **24 distinct progressions**. The least starting odd N in this family and its step are:
```
N = 8975458956377490197647821261324421950619939337475434075
M = 81420286716504233181663290937363683460661484001683589570
```
This is a minimum among the 24 constructions, not a minimum among all twin obstinate pairs.

For a quick verification of the displayed progression, the pairs below are (prime, covering phase), with phase period equal to ord_q(2):
```
N:   [[11,0],[7,1],[3,1],[331,6],[41,8],[31,2],[13,2],[4562284561,18],[151,9],[1321,44],[61,56],[394783681,78],[4278255361,38]]
N+2: [[3,0],[5,1],[17,3],[257,7],[241,7],[673,47],[97,15]]
```
For example, for each row check T mod q = 2^phase mod q. For n=0,…,239 check that some guard's phase matches n. Also check 2^n+q against T modulo the corresponding product, as above. All powers and products are integer computations.

## How to reproduce the 24-way minimum

Use the first JavaScript routine of the [19-prime classification](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md) to generate its array R. Delete 61681 from each row list. For each sign, keep its exclusive-phase guards and verify that they cover the sign, as in Fermat's source. Combine the CRT data below for each resulting pair, starting with (modulus 2, residue 1). Do the two equality audits across 240 phases before sorting residues.
```
plus guard (q, s):   N ≡ 2^s     mod q
minus guard (q, r):  N ≡ 2^r − 2 mod q
```

**General even separation.** Replacing 2 by h works on modular coverage exactly when h≡2 mod 6 in this ordering; swapping the banks gives h≡4 mod 6. For other admissible h the proper-divisor equality test need not automatically pass, but the [power-of-two refinement](https://github.com/eliottcassidy2000/math/blob/8d29d3388af7c32d999670adc67666084250c508/research/erdos-obstinate-riesel-marked-tower-and-frobenius-sign.md) excludes all finitely many q and q−h residues simultaneously. Choose an odd residue mod 2^b different from every forbidden residue; then for n>=b neither T−q is a power of two, and a sufficiently large lower cutoff excludes the remaining small n. Thus this two-bank fixture realizes every positive even separation not divisible by 3. Three consecutive odd targets cannot be glued using these two particular banks, since their residues run through every class modulo 3 and neither bank accepts 0. This is a limitation of the fixture, not an obstruction to general obstinate triples.
