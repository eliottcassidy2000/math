# Staying at one palette address needs almost linearly many reads

The [one-address high-fault construction](https://github.com/eliottcassidy2000/abstract-structures/blob/dcf9850e3e133b1d29a1439459646a80d49c60e3/abstract-concepts/gilbreath-guarded-mask-high-fault-one-address-antichain.md) trades off guards against a fixed address. The [exact one-row alphabet bound](gilbreath-guarded-palette-exact-integer-alphabet-asymptotic.md) gives a logarithmic lower bound when addresses can move. For **any single fixed address**, even changing guards and moduli adaptively and receiving exact integer outputs with no lies, the required number of reports is much larger:
```
r ≥ M exp(−(2+o(1)) sqrt(log M · log log M)).
```
In particular r≥M^(1−o(1)). The bound comes from a large set of sites whose factors have a jointly small prime support; the global row alphabet is not the relevant one after this restriction.

If the address clips any bit, recovery of all masks is impossible. Otherwise the factors are one of the last three progressions of length M in its mod-4 class (the argument below also applies to the divisible-by-four progression, which is one of those three). For a residue r=1,2,3,0 respectively, use the fixed multiplier c=1,2,3,4. Let d=floor(sqrt(log M/log log M)) and Y=M^(1/d). Take the set of primes p in (Y/2,Y] with p≡1 mod 4; by the [prime number theorem in this fixed progression](https://academic.oup.com/qjmath/article/74/4/1505/7240642) its size m is comparable to Y/log Y. Every product of exactly d distinct such primes, times c, appears among the factors at that address: it has the correct residue and is at most cM, below the top factor (and for c=4 the top is exactly 4M). Distinct products are distinct sites. If c=1 and the first would be clipped at 1, none of these products is that site.

Now restrict the unknown mask to those K=binom(m,d) sites, setting every other bit to zero. Every report depends only on the same m primes (plus at most the fixed prime support of c), even if its guard is chosen adaptively. The exponent of each prime is at most dK+O(K), so the log of the number of possible outputs is at most O(m log M). Modulo reductions cannot create more outputs. A decision tree must distinguish the 2^K restricted masks, giving r≫K/(m log M).

For the asymptotic scale, log K≥d(log m−log d)=log M−d log log M−O(d), since d log Y=log M and log(d log Y)=log log M. Also log m≤(log M)/d. Therefore
```
log r ≥ log M − d log log M − (log M)/d − O(d + log log M),
```
which yields the stated coefficient. For fixed d alone the same proof gives a power lower bound M^(1−1/d) up to log factors. This does not contradict the address-moving log-square cover: different shifts move these same coordinates to new arithmetic factors. The result explains why repeatedly changing guards at one fixed address cannot match that cover at small fault budgets. No runtime estimate for evaluating a singular series, nor a prime-occurrence statement, is involved.
