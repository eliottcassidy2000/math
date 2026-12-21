# From three-site to five-site apex selectors: a fixed collar stops working

This extends [Erdős's unique fixed three-site collar](https://github.com/eliottcassidy2000/math/blob/a3d13b7b38b4e2bd7391b5430b61c0680026d18c/research/erdos-gilbreath-tiled-apex-unique-uniform-collar-length.md). Take r blocks of five residual labels (0,0,e,0,0), where each e is an independently chosen bit, and append c common zero labels. To obtain increasing half-offsets, add the same linear drift s i, s≥2. In contrast to the three-site model, **no fixed append length c balances the apex for all r**. Each c fails at infinitely many r. But **a choice of at most two appended zeros depending only on r mod 4 suffices**, and two are necessary already for r=1.

## Literal heights and the parity selector

The first difference is positive before taking the absolute value because the slope is at least two. The second absolute difference around an isolated 1 is the stencil (1,2,1); possible centers are five apart, so these stencils are separated by two zeros. The literal third row is therefore binary, and every later row remains binary. The apex (at depth N=5r+c−1) is a linear function mod 2 of the original bits. The coefficient of the addressed bit at 5i+2 is binom(N,5i+2) mod 2, since absolute difference is XOR modulo two. By Lucas, the apex splits the choices evenly iff N has a binary submask of the form 5i+2, 0≤i<r.

If c−1 is nonzero modulo 5, let N range over arbitrarily large powers of two congruent to c−1 modulo 5. Such powers exist because 2 generates the nonzero residues mod 5. The only submasks are 0 and N, neither an eligible address (even if N has residue 2, it is beyond the last mark). If c≡1 modulo 5, let N=2^u+2^v with 2^u≡1 and 2^v≡4 modulo 5 and both exponents arbitrarily large. Then the four submasks have residues 0,1,4,0, never 2. In each construction r=(N−c+1)/5 is integral and tends to infinity. In fact, *any* padding common to the choices fails to make the apex parity depend on the marks at those widths, whether or not that padding preserves binary height.

For an adaptive length, force the coefficient of the *first* middle address, 2, by making bit 1 of N equal to one. For r≡0,1,2,3 mod4 choose respectively c=0,2,1,0. All other labels in the collar may be zero. At r=1, c=0,1 give N=4,5, both missing bit 1; so a uniform length budget of two is optimal.

The same no-fixed-collar argument applies to any odd prime block length p≥5 for which 2 is primitive mod p, and any interior address m≠0: when c≠1 mod p use the one-bit exponent; when c≡1 choose an antipodal pair of nonzero residues avoiding m. This contrasts with the three-site case, which has just one antipodal pair. For any block length b≥5 and an isolated mark separated from the two boundaries by at least two sites, an adaptive zero collar of length at most 2^bitlength(m)−1 can always force the *first* mark by reaching a nearby depth whose lowest bitlength(m) bits are all ones. All statements here concern affine integer tapes; no adjacent-prime realization is claimed.

## A fixed two-ended collar does not help

With `l` fixed left labels and `c` fixed right labels, the depth is N=5r+l+c−1 and the addresses are l+2 mod 5. Both 0 and N remain outside the marked interval. If l+c−1 is nonzero mod 5, the same one-bit construction fails. Otherwise choose two binary powers with opposite residues avoiding l+2 mod 5. If l+2 is zero mod 5, either nonzero opposite pair works. The two proper nonempty submasks then miss the marked residue, and the empty and full submasks are outside the interval. Thus no fixed two-ended collar works either.

For any fixed width, the entire adaptive zero-collared family passes a common prime wheel: take the drift divisible by the odd primes up to twice the number of sites. Its common offset union consists of at most two values mod each such prime; larger primes cannot be exhausted by the union. Dickson would realize each tape separately on consecutive primes with the same chosen starting phase, after assigning separate guards to its skipped sites. This is conditional, not a finite prime census.

## Exact shortest collar and sparse failures

The earlier mod-4 prescription was a sufficient budget, not always the shortest padding. Set N=5r−1 and record the multiset of the residues modulo 5 of the set-bit powers of N. Appending nothing fails **exactly** for the following multisets:
```
{4}       : needs two appended zeros
{1,3}     : needs one
{1,4,4}   : needs one
{3,3,3}   : needs one
```
At these three tested lengths c=0,1,2, any submask of residue 2 is automatically an eligible mark: N+c minus that submask is respectively 2,3,4 modulo 5 and hence at least c+2. In particular it cannot hit the appended suffix.

Four nonzero residues always have all residues among their subset sums: adjoining a nonzero residue enlarges any proper nonempty subset of the prime cyclic group by at least one. For at most three powers, enumerate multisets of {1,2,3,4} with sum 4 modulo 5; those lacking subset residue 2 are exactly the four displayed. When N is odd in a failing case, its low set bit is the only trailing one (the residue-2 bit is absent), so adding one immediately supplies residue 2. When N is even, adding one adds residue 1 to the multiset; this repairs every failing set except {4}. In the latter case N is a power of two congruent to 4 mod 5, so N+2 supplies the required bit.

Below 2^(4k), each class of binary powers occurs k times. Thus the exact number of widths needing any padding (indexed by 5r−1<2^(4k)) is
```
k + k^2 + k*binom(k,2) + binom(k,3),
```
and exactly k need two zeros. The fixed append length therefore fails infinitely often, but zero padding by itself succeeds at a density-one set of widths.
