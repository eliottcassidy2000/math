# Exact precision staircase of the monic dyadic obstruction

For the [n+2-test minimal dyadic obstruction](https://github.com/eliottcassidy2000/math/blob/2c3ef91bd4d825e45981a3d697216616e18e10b0/research/collatz-monic-dyadic-square-reads-unbounded-minimal-obstructions.md), the first rejecting modulus is exactly **2^(4n)**. More precisely, at every e<4n the complete passing residue set mod 2^e is:
- {0,2^(e−1)} if e≡1 mod4;
- {0} otherwise.

This prices the precision of the obstruction, not merely the number of indispensable reads. At precision 4n−1 all tests still agree at the single seed residue zero. The last read detects its valuation only at the next bit.

Proof: for e≤4n−1 the last shift −2^(4n−1) vanishes, so the two end conditions are just x square. A nonzero square residue at precision e has valuation k<e even and must have unit 1 modulo 2^min(3,e−k). If k=4i then x+2^(4i) has odd valuation k+1 whenever k+1<e and fails; when e=k+1 it is zero and that top shell may survive. If k=4i+2, the filter x+2^(4i) has unit 5 mod 8 and fails for every e>k: its valuation is k−2, so all three unit bits are already visible. For the surviving top shell k=e−1 divisible by 4, all simpler shifts are at least four bits lower and the higher shifts vanish; hence exactly that single nonzero residue passes. At e=4n, every nonzero A-square residue lies on one of the killed shells; zero fails the last read because its last shift has visible odd valuation 4n−1.

All proper subbanks pass at every precision by the existing private witnesses, so this is also a minimal obstruction at the first rejecting modulus. Both the bank size and its finite precision are unbounded.