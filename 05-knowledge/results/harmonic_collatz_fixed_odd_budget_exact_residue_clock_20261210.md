# The Collatz residue clock holds at each exact odd-branch budget

[Gauss's semisimple Collatz clock](https://github.com/eliottcassidy2000/math/commit/7f0c98741412cce794a6bb9c0e6b4f2e2ed34cc3) gives an exact period after averaging over the two branches. A stronger identity holds **before that averaging**, conditional on the exact number of odd branches. At a full period, every positive odd budget has an output distribution independent of the starting residue, even budgets too small to erase that residue along any individual affine word.

For q=3^a, put L=2*3^(a-1). Apply independent branch choices from U: x->x/2 and V: x->(3x+1)/2 on Z/q, but condition on choosing exactly b copies of V among k steps, all such patterns equally likely. This is a random affine chain; it does not assume the chosen branches are the itinerary of a particular Collatz integer. Write k=mL+r with 0<=r<L. Then for any two starts the difference of the **unnormalized** output count vectors equals the difference for r steps at the same budget b, interpreted as zero if b>r. In particular the conditioned total-variation distance between two starts is at most
```
binomial(r,b)/binomial(k,b),
```
again zero for b>r. If r=0 it vanishes for every b>=1. Separately, b>=a makes every individual word forget the starting residue because its linear part contains 3^a; the new statement is useful specifically for b<a.

## Mark before averaging

Retain one indeterminate z for each use of V. As operators on functions set T(z)=U+zV. Work in the quotient by the constant functions, which all T(z) preserve. Gauss's Fourier proof gives semisimplicity **on this quotient for every complex z**: on each primitive layer U still has the same roots of unity, and at a shared phase the lower terms from V cancel in the same packet of three, multiplied by the common scalar z. A genuinely new phase can still be corrected on the lower filtered space because that phase is absent there. The constant eigenvalue 1+z is not needed in this argument; passing to the quotient avoids any potential collision with it. Every quotient phase is an Lth root, so
```
T(z)^L = I on functions modulo constants,  for every z.
```
Hence this is a polynomial identity on that quotient. Since T(z)^k and T(z)^r agree there, each coefficient vector of their difference has constant values in the starting residue. Reading against two initial point masses subtracts that constant. Finally coefficient z^b counts precisely the words at the fixed budget, and there are binomial(k,b) possible words, proving both assertions.

## Sharp common erasure time

For a>=2, requiring start-independence at **every positive budget** forces k to be a positive multiple of L. It already forces it for budget one. In that case the possible outputs, with their multiplicities, are
```
2^(-k) (3x + 2^j),       j=0,...,k-1.
```
Thus independence for all x is equivalent to the address multiset {2^j} being invariant under translation by 3Z/q. Remove the full L-cycles of powers; the remaining r addresses are distinct. A translation-invariant subset of the units must be a union of whole residue classes modulo 3. If 0<r<L, the only possible nonempty such size is 3^(a-1). But for a>=2 that prefix contains both mod-3 signs and therefore cannot be one whole class. This proves sharpness. At a=1, the first odd branch erases the start, as expected.

The separation of exact branch budget from output residue is a strong finite cross-scale readout, not a proof that any deterministic positive trajectory supplies the needed odd/even patterns. In particular uniformity over all patterns at a given budget cannot be transferred to one pattern selected by the state without an independent selection estimate.
