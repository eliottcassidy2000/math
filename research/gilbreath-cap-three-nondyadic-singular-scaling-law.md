# Nondyadic hot-lift counts have a singular continuous scaling profile

Let H(T) be the number of length-T Boolean gate tapes admitting an initial integer lane bounded by 3 whose depth-T apex is at least 2. We use the exact count from [the all-length hot-lift theorem](gilbreath-cap-three-exact-hot-lift-count-all-lengths.md):
```
H(T)=1+sum_(d=1)^T 2^popcount((T−d+1) mod 2^ceil(log2 d)).
```
In particular H(0)=1. The new result describes all positions between dyadic horizons, rather than just their endpoints.

## Exact binary recursion

For u≥1 the even rule is H(2u)=H(u)+2H(u−1). For u≥0 the odd rule is H(2u+1)=3H(u)−1. To see both, pair d=2e−1 and d=2e for e≥2; their two moduli are twice the modulus belonging to e. At even T their residues have low bits 0,1 and upper parts u−e+1,u−e, respectively. At odd T the low bits are 1,0 and the upper part is u−e+1 for both. Include d=1,2 and, at odd T, the last unpaired term d=2u+1. This gives the displayed rules (check u=0,1 directly).

Write E(n)=H(n)−H(n−1)−1, for n≥1. Then E(1)=0, E(2u)=E(u)+1, E(2u+1)=2E(u). Dropping the leading 1 in n, each zero digit contributes 2 to the power of the number of ones strictly to its right. In particular H(2^m−1)=(3^m+3)/2.

## Limiting distribution, with a uniform error bound

Let F be the distribution function of a random binary fractional address generated as follows. Choose I≥1 with probability (1/3)(2/3)^(I−1). Before digit I, use independent fair bits. Set digit I to zero. After I, use independent bits with probability 2/3 of a one. Then uniformly for 0≤x≤1,
```
H(2^m + floor(2^m x) − 1) / 3^m
  = 1/2 + F(x) + O((2/3)^m).
```
This statement concerns *increments in the worst-case count* as horizon length changes, not the law of any prime gap or of the first cooling time.

Indeed the E contribution of a given zero at digit i on a word of length m is 2^ones_after_i. Dividing by 3^m makes this exactly the probability of that word and I=i in the address law. The discarded I>m mass is (2/3)^m. The +1 in every count increment contributes total mass (2/3)^m, and at grid endpoints the two errors have opposite sign. For an off-grid endpoint use the bound on one length-m cylinder: the I≤m contributions sum to at most (2/3)^m, by the geometric sum of the per-position bounds (1/3)(2/3)^(m−1)2^(−(i−1)); the I>m contribution is at most 3^(−m). This proves uniform convergence at the given rate.

The limit is continuous, strictly increasing, and singular with respect to Lebesgue measure. A fixed binary word always has positive probability by choosing I beyond its length. A single infinite word has probability zero, because after I its bits are independent with both outcomes below probability one. Almost every address under this law has limiting one-frequency 2/3, whereas almost every address for Lebesgue measure has frequency 1/2. This is a marked Pascal transform effect; it is not evidence for an independence model on consecutive primes.

For quick checks, let G be the ordinary biased binary distribution with one-frequency 2/3. On the first half F(x)=(F(2x)+G(2x))/3, and on the second half F(x)=2/3+F(2x−1)/3. Thus F(1/4), F(1/2), F(3/4) are 1/3, 2/3, 8/9. The binary count recursion also agrees with direct summation for every T through 400.
