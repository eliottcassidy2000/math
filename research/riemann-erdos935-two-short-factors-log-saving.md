# Using both short factors saves a logarithm in the threshold-12 count

The [fourth-anchor power bound](https://github.com/eliottcassidy2000/math/blob/65c74602c156a836a9091a739f7fb6c902822174/research/erdos-935-threshold12-fourth-anchor-factor-power-saving.md) gives O(X^(1/48)) across the four admissible orders with discard one. Using both short factors sharpens this to
```
O( X^(1/48) (log X)^(-1/624) (log log X)^(5/624) ).
```
Uniformly bounded discard on the neighbor before the fourth power also works, with constants depending on that bound, for these placements and menus.

Write the fourth-power site as W^4. The preceding site W^4−1 has a single nonzero retained remainder s=1 or 5 modulo 12. Since the odd primes of W−1 and W+1 occur in just one of W−1,W+1,W²+1, write each of the original short factors (without changing their difference) as
```
W±1 = c_± b_±^(12+s) u_±^12 .
```
Here c_± come from a finite set: put the entire residue of the 2-adic exponent modulo 12 into c_±, absorbing the other powers of 2 in u_±. Any bounded discarded odd factors may also be put in c_±. Every other odd prime's full valuation belongs to the allowed class, so it goes into u_± alone or also once into the squarefree b_±. Ignore W=1.

Compare the two expressions as cubics with roots u_±^4, coefficients A_±=c_± b_±^(12+s), and exact gap 2. The [effective coefficient fence, in degree 3](https://github.com/eliottcassidy2000/math/blob/c0af3e04ee7e4e7dde9e59ee5371e83f0e808b36/research/erdos-higher-full-effective-pointwise-remainder-fence.md) from the [Bugeaud–Győry Thue estimate](https://matwbn.icm.edu.pl/ksiazki/aa/aa74/aa7437.pdf#page=4) forces max A_± ≳ T=(log Y)^(1/4)/(log log Y)^(5/4) for W in [Y,2Y]. It is crucial to compare the unmodified W±1, not the two odd parts, which need not have fixed difference.

Now count via whichever coefficient is large. Dropping squarefreeness only increases the count. Its b is ≳ T^(1/(12+s)), so the number of choices of (b,u) is
```
O(Y^(1/12) Σ_(b ≳ T^(1/(12+s))) b^(-(12+s)/12))
  = O(Y^(1/12) T^(-s/(12(12+s)))).
```
Each factor choice determines W, so summing over the finite c bank and two signs proves this bound for the dyadic Y interval. Summing dyadic intervals up to X^(1/4) preserves the logarithmic gain. The weaker s=1 loss is T^(-1/156), yielding the stated powers; s=5 gives T^(-5/204). This exploits the two short factors together, but is still a counting upper bound, not an exclusion of all large starts.
