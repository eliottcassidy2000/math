# The universal eventual deck period is the lcm of lower-cube basis exponents

The [forced-face period for one stock](https://github.com/eliottcassidy2000/math/blob/22e468dc74d42b18939379ff3e654d782162ecf5/research/deck-orientation-forced-face-eventual-scaling-congruence.md) and the [exact six-sheet multiplier theorem](https://github.com/eliottcassidy2000/math/blob/c831fb27aa86e0d7ccafec8be268fb576682afc0/research/deck-six-sheets-all-universal-multipliers-farey.md) lead to a dimension-uniform question. The eventual *universal* period has an exact answer. In particular for **seven sheets** every universal multiplier is divisible by **60**, and **every multiple of 60 from 3420 onward is universal**, for arbitrary capacities. The least universal multiplier at seven sheets is not determined here. No extra geometric sheets are claimed.

## The period theorem

There are d relative bits, so a column is (1,r), r in the d-cube. Let E be the least common multiple of the **exponents** of the integer cokernels of all full affine bases of the (d−1)-cube. For d=1 use E=1. Then
- any universal stock-lattice scale h is divisible by E;
- all sufficiently large multiples of E are universal, with an explicit bound depending on d only.

The exponent, unlike the determinant/order, asks for the smallest integer that kills every residue. It need not equal the determinant for a noncyclic cokernel.

**Necessity.** Put a full affine basis B of the lower cube at final coordinate zero, with capacity one for each label. Supply every word with final bit one at capacity one as well. These extra words generate the bit differences in all lower coordinates, and one basic column supplies the total, so the entire stock generates the full integer lattice. For any class c in Z^d/BZ^d, the vector f consisting of the coordinatewise fractional parts of B^{-1}c is in [0,1)^d. The target (Bf,0) is integral, in the zonotope and in the stock lattice. The last margin zero forces all extra columns off, leaving the unique allocation hf in the basis. This packs precisely when h kills the class c. Let c and B vary.

**Sufficiency of the eventual period.** Expose the minimal zonotope face and subtract the forced contributions. If the remaining columns have rank d+1 then the face is the whole zonotope, and the target is already in the stock lattice. Otherwise project injectively onto a total row and r−1 bit rows, where r is the remaining rank and r≤d. A basis of its projection is an affine basis of an (r−1)-cube. Its quotient exponent divides E: pad its corners by zeros to the (d−1)-cube and add one independent unit-bit corner for each new bit. In integer coordinates obtained by subtracting the first corner, the new difference matrix is the old one with an identity block, so the cokernel is unchanged. Thus E times the reduced integral target is in the basis lattice after projection and hence in the true free stock lattice. Rank zero requires no correction. It remains to make a *uniform* capacity guarantee whenever the scaled target lies in the free stock lattice.

## An explicit uniform cutoff

Write Δ for any integer upper bound on absolute nonsingular affine minors of the d-cube. One can take floor((d+1)^((d+1)/2)/2^d) from Hadamard after changing the bit rows to ±1; lower dimensional bases can be padded. Choose a maximum determinant basis B in an injective coordinate projection of the free columns, preserving the total row and with r coordinates. Its determinant D≤Δ, and every coordinate of B^{-1}v for a free stock column v has absolute value at most one, by maximal replacement determinants.

The quotient L/L_B has order at most D and has a generating sublist of at most floor(log₂Δ) nonbasis labels (greedily each added generator at least doubles the group). Every class can be reached by at most D−1 signed generator steps, by a shortest simple path in their Cayley graph. Mark the basis and this generator sublist. At scale one take a vertex of the free fiber. Every coordinate of every vertex has denominator at most D: extend the independent nonbound columns to a stock basis and use the integral bounds on the other coordinates. The free fiber has strictly positive slack at every coordinate somewhere, by the definition of the exposed face. For each marked coordinate on a bound at the starting vertex, choose a witness vertex off that bound. Averaging the starting vertex and these witnesses gives both slacks on every marked coordinate at least
```
1 / [ Δ (d+2+floor(log₂Δ)) ].
```

At scale h hold the basic coordinates fixed and float the others in their individual floor/ceiling intervals, preserving their joint vector contribution. An extreme point of this bounded fiber leaves at most r fractional coordinates. Rounding them to nearest moves the basic compensation vector by at most r/2 in each coordinate. Then correct the quotient class by at most D−1 signed steps on the marked nonbasis generators; this makes all basic coordinates integral. The total displacement of any basic coordinate is at most r/2+D−1, and of any marked nonbasis coordinate at most D. Unmarked nonbasis coordinates stay in their original integer intervals. A sufficient uniform scale is therefore
```
h ≥ Δ (d+2+floor(log₂Δ)) (d+Δ+2).
```
This proof only buys slack for coordinates it might have to correct, not for the whole stock. The bound is deliberately conservative; the theorem's period is exact.

## Seven-sheet application

Here d=6. The five-bit affine basis census has determinants only 1,2,3,4,5, so their exponents divide 60. The linked [explicit six-sheet bases](https://github.com/eliottcassidy2000/math/blob/4ee9d4bf53a53ee7f5dad3111963f3105fec2cd1/research/deck-orientation-six-sheet-sharp-universal-twelve.md) include cyclic witnesses of orders 3, 4 and 5: their outside replacement numerators are collectively coprime to the respective determinants. Consequently E=60. Hadamard gives Δ≤14 for the six-bit affine minors, so the displayed bound is 14·11·22=3388, and the first multiple of 60 not less than that is 3420. This establishes a universal eventual spectrum even though the first positive allowed scale remains undecided.
