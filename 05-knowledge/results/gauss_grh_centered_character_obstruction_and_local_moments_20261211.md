# Nonprincipal averaging still has a coherent obstruction; local moments remove it

This follows [Shannon's prime conductor-time threshold](https://github.com/eliottcassidy2000/math/commit/a73a28569332e3370c379ae088de8a141e30b1ad). All energies below use actual primes. The obstruction is for bounded variable coefficients. The cancellation theorem imposes local moment hypotheses and is not claimed for untreated arithmetic coefficients, individual zeros, or GRH.

Use Shannon's smooth window W with nonnegative compactly supported Fourier transform K and integral one. Write H=Y/T, f=phi(q), x_p=T log(p/Y), and b_p=a_p p^(-it_0). Only primes p in (Y,2Y] coprime to q are present. Write E_S for the mean squared polynomial over a character bank S (or a probability distribution on it) integrated with W. Its diagonal is sum |b_p|^2. For the nonprincipal bank, the exact pair kernel is 1 on the same reduced residue and -1/(f-1) on different reduced residues.

## The complete-bank lower bound survives principal removal

For b_p=epsilon_(p mod q), take independent fair residue signs. For any nonempty character bank the expected ordered off-diagonal is exactly the complete aligned-bank off-diagonal: distinct residue pairs vanish under sign averaging and same-residue pairs have character factor one. Thus a bounded coefficient choice attains at least that much for each bank, including any single character. There is no uniform gain merely from removing one or several characters. Shannon's actual-prime lower bound YH/[f log^2 Y] in the dense-collision regime applies directly.

Even global residue balance does not fix the nonprincipal bank. For q>2, f is even. Choose exactly f/2 plus signs uniformly. On distinct classes the sign product has mean -1/(f-1), so
```
E_sign[ordered off-diagonal over nonprincipal chars]
 = sum_same K(x_p-x_l) + (f-1)^(-2) sum_different K(x_p-x_l),
```
where both sums exclude the diagonal. Both terms are nonnegative. Thus there is an exactly balanced class-sign example with at least the full coherent lower bound. These signs are on residues, not a claim of exact balancing over their unequal prime loads in every short interval. At t_0=0 the coefficients are literal real signs.

Another realization uses just a character twist: twisting all aligned coefficients by psi permutes the energy table across characters. Averaging that table over psi shifts any chosen bank back to the complete mean. In the nonprincipal case one can omit the principal twist in the existence statement: the aligned principal energy is a maximum since K is nonnegative, so a minimizing omitted energy is found among nonprincipal characters (or they all tie).

Conversely, if 2H<q and H is larger than a sufficiently large constant times log Y, the aligned nonprincipal correction is negative of order YH/[f log^2 Y]. Indeed no congruent pair contributes, and the same-cell packing lower bound at modulus 1 forces total unequal positive pairs of order YH/log^2 Y. This statement assumes q<=Y^A with fixed A so removing p|q does not spoil the prime count. Both obstruction signs use actual prime counts, not a signed Hardy-Littlewood model.

## A local filter that does pay a power of the frequency-cell width

Partition x_p into intervals of length delta, 0<delta<=1, and split each interval by residue a modulo q. In each resulting cell C choose its bin center c_C. For a fixed r>=1 assume that
```
sum_(p in C) b_p (x_p-c_C)^j = 0  for j=0,...,r-1.
```
For |b_p|<=1, the full or nonprincipal bank then satisfies the bound on *total energy*
```
E_S  <<_(W,r) delta^(2r) [Y/log Y + YH/(f log^2 Y)].
```
For a single character, or an arbitrary bank not having the small cross-residue kernel above, the same holds with f replaced by one. The target is the complete nonnegative energy, not freedom to discard its diagonal when interpreting signs.

For two cells, the character kernel is constant throughout the pair. Taylor expand the smooth function K(x-y) in x about c_C through r-1, and then in y about c_D through r-1. The moment equations remove every polynomial contribution in either variable, leaving the product integral remainder with mixed derivative of order (r,r), bounded by C_(W,r) delta^(2r). If the centers differ by more than 1+2delta then the original and all intermediate arguments stay outside the Fourier support and the cell contributes zero. Thus only actual prime pairs with |p-l|<<H are used. For full/nonprincipal banks, bound the same-residue pairs by Shannon's sieve giving O(YH/(f log^2 Y)) and the different-residue pairs after their factor at most 1/(f-1) by the q=1 version. The identical-prime terms cost O(Y/log Y). For an individual character bound all pairs by the q=1 version. No distribution of coefficients beyond the stated cell moments is used. For r=1 one can achieve the moment equation by subtracting the actual average of b_p in each cell; this costs at most a factor two in the coefficient bound. In natural-prime applications the removed means must still be estimated. In particular a global residue average cannot replace this local step, by the obstruction above.

## Exact finite replay

For 11 moduli from 3 to 20 construct the same- and different-residue collision counts using actual primes in (2500,5000] and positive gaps at most 80. Enumerate all 1,460 balanced residue sign vectors across those moduli. The summed signed counts satisfy the displayed expectation exactly with integer denominators cleared. Separately use alternating binomial differences at orders r=1 to 6, nine integer translates, and polynomial degrees below 2r, to verify all 378 double moment cancellations exactly.
