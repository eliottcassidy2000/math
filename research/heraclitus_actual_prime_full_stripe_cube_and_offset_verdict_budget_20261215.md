# The full nine-sign stripe cube on actual consecutive primes

[Cauchy's four-packet construction](https://github.com/eliottcassidy2000/math/blob/047c53cb8e55bbbd5176b0e5b65e618b62e5b6f6/research/gilbreath_nine_signs_actual_prime_stripes_correlated_offset_lower_bound.md) realizes three individual stripe flips. A different common raw mod-3 word, **12112212121**, realizes all eight choices of stripe bits. Also at each site a one-bit change occurs both between two arbitrary masks and between a uniform and a nonuniform mask. That determines the exact anchor costs for both verdict and recovery on this actual prime family.

For consecutive primes P_0,...,P_10 define bit i by whether |P_i+P_(i+2)-2P_(i+1)|/2 is 1 (bit 1) or 2 (bit 0) mod 3. All nine cells are active. Use mask sum_i bit_i*2^i. The observer reads four XOR offset domains 1,2,3,4 on a cyclic nine-name index, optionally with independently readable singleton anchors at sites A. Cyclic wrap is only an observer rule. The verdict is whether the nine bits are all equal.

Masks constant on the three stripe classes, with first and last prime:
```
0  19178059  19178179
73  13483609  13483777
146  4451389  4451479
219  7559911  7560013
292  3072469  3072613
365  2226517  2226619
438  12872473  12872683
511  25219  25309
```
Arbitrary-mask singleton flips: mask 477 occurs on [67,109], and the following rows give changed site, other mask, first and last prime:
```
0  476  434977  435139
1  479  1296787  1296949
2  473  13539301  13539439
3  469  356077  356173
4  461  5415577  5415733
5  509  207769  207931
6  413  4065427  4065571
7  349  2271781  2271883
8  221  1142269  1142389
```
Verdict singleton flips: the other mask differs from either uniform 0 or 511 at the named site; both uniform masks occur in the cube:
```
0  1  4317403  4317517
1  2  9953179  9953287
2  4  11741287  11741437
3  8  34980247  34980397
4  495  14797  14887
5  479  1296787  1296949
6  447  28209631  28209787
7  383  2163703  2163829
8  255  7265287  7265473
```

Let a be the least of the three anchor counts in the residue classes modulo 3. A nonuniform difference invariant under offset 3 changes precisely offsets 1,2,4 and hits at least a anchors; a cheapest stripe realizes equality. A nonuniform difference not invariant under offset 3 changes all four domains, because 1,2,4 generate the entire cyclic group. Its anchor cost is at least [A is all nine names]; the one-bit witnesses for each index attain this minimum. A nonzero uniform difference changes none of the domains and costs |A|; both uniform masks realize it, but it does not change the verdict.

It follows that verdict distance is exactly min(3+a,4+[A is all nine names]), while full word recovery takes the minimum of that number and |A|. The bounds apply to any abstract bits, and the displayed consecutive primes attain them with a single fixed raw word. For target distances 1,2,3,4,5 the minimum anchor counts are **0,0,0,3,9** for verdict and **1,2,3,4,9** for recovery. No higher distance is possible. One arbitrary bad domain plus one erasure needs distance four, so it needs three anchors for verdict, four for full word.

[Replay](heraclitus_actual_prime_full_stripe_cube_replay_20261215.js) separately certifies each displayed range by trial division and sieves the prefix through 50 million. Ten raw words give full stripe cubes in that prefix. Minimizing the largest needed packet endpoint over raw words gives 19,178,179, with raw word 12112212121. This is a finite onset claim; the distance bounds, once witnessed, apply to arbitrary packets with this same raw input. Neither result settles the Gilbreath wall.