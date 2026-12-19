# The exact hexagonal orientation phase diagram at a Pythagorean trade height

Extend [Neményi’s second positive lift](https://github.com/eliottcassidy2000/math/blob/aaae4af637367ae50998d71f01ee31908939b9a0/research/nemenyi-pollock-hexagonal-extra-positive-lifts-at-common-square-height.md) from (3,4,5) to the [raw square–hex trade](https://github.com/eliottcassidy2000/math/blob/cd8207d82598b6d20f8e5f0ac7bffef4d0f76c1d/research/euler-pollock-pythagorean-raw-square-hex-height-trade.md) for every positive right triangle a<b<c. Put h=bk and Q_h=(ak)².

For a canonical Eisenstein pair x≥y≥0, let θ∈[0,π/6] be the argument of x+y exp(iπ/3). The three possible narrow-pair differences, in increasing order, are
```
x−y   = 2ak cos(π/3+θ)
x+2y  = 2ak cos(π/3−θ)
2x+y  = 2ak cos θ.
```
An orientation is positive exactly when its displayed difference is ≤bk−2, provided k is large enough that 2ak/√3≤3bk−2 (the wide-pair bound). For all k with ak≤bk−2 the first orientation always passes. The axis y=0 is exceptional: the first two differences give one unordered packet together, and the third gives a second packet if it passes.

## Keeping the marked axis does not require it to be largest

The quartet is a Hadamard read of the coordinates (x,y,h). An unordered quartet acts on these by signed permutations with an even number of sign flips. If an identification of two charts moves the marked axis h to another slot, that slot must have magnitude h. A signed swap of the two equal-magnitude slots fixes the destination point, has an even number of sign flips, and restores the original slot. Therefore the only identifications among lifts with the named third axis h are exchange of the first two axes and simultaneous negation of both. This works even when h is not the largest axis.

Thus all surviving differences give distinct packets, except coincident differences at a stabilizer. The diagonal x=y is impossible at the square norm (ak)² with x>0. For the axis y=0 the first two differences coincide; the third, if positive, gives a second packet. That third lift has both first coordinates nonzero, whereas the first packet is the common centrally symmetric square packet. More generally the centered third moment is zero exactly when xy=0, so no nonaxis lift duplicates a square packet.

## Limiting fractions

Let ρ=b/a, and vary k=q^r for a fixed prime q split in the Eisenstein ring. For each fixed allocation of the primes already dividing a, the q-exponent allocation ranges over a linearly growing interval of iterates of one irrational rotation. Folding gives the uniform distribution of θ in [0,π/6]; the finite number of fixed other allocations does not change it. Irrationality follows from the distinct prime-place valuations at the conjugate factors of q, as in Neményi’s proof. The shift −2 in the fence vanishes after rescaling. Therefore the limiting fraction of nonaxis labels with a second orientation is
```
0                                   if ρ≤1
2 − (6/π) arccos(ρ/2)                if 1<ρ<√3
1                                   if ρ≥√3,
```
and the fraction with a third orientation is
```
0                                   if ρ≤√3
1 − (6/π) arccos(ρ/2)                if √3<ρ<2
1                                   if ρ≥2.
```
The formulas concern multiplicities at this explicit common height, not densities of represented integers.

## Example: 5–12–13 gives three lifts per nonaxis orbit

For a=5,b=12,c=13 and k=13^r, all three orientations pass for every r≥1. The prime 5 is inert on the hex side, which has r nonaxis orbits and one axis orbit. Thus there are 3r+2 positive hex packets (the axis contributes **two**), and r+2 square packets. Their intersection is exactly the one centrally symmetric axis lift, so the total is **4r+3**. At k=13 the nonaxis pair (40,35) gives (151,161,393,543), (46,266,428,508), and (41,271,433,503). The axis orbit has pair (65,0) and the orientation (65,−65); the latter gives (26,286,468,468), a positive additional packet distinct from the square list. Direct substitution in F(x)=(x³−x)/6 verifies equality at the common height. All counts allow positive repetitions.
