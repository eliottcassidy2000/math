# Joining centered Gilbreath screens: two neighbors need no bounded CRT search

The [centered gcd/range screen](https://github.com/eliottcassidy2000/math/blob/4762b09a57ae678de65ff92151cab746891a4e96/research/gilbreath-centered-gcd-shared-run-screen.md) gives a finite progression for each possible parent. Here we ask when two or more such screens allow *the same* height, which is necessary for the next fold to vanish. This is not a claim that every screen value is achievable or that the actual wall is known.

For an input window W of length t+1, write G for the gcd of its adjacent differences, R for its range, and b for the Pascal parity of its apex in centered units. Its screen is the set of multiples of G in [0,R] with quotient congruent to b mod 2. A constant window has the singleton screen {0}.

## Nonconstant common core: compatibility is exact for the screens

Suppose several windows have a nonconstant common block of input sites. Let L be the lcm of their centered gcds and U their maximum 2-adic gcd valuation. Every G divides every difference between two entries of that common block, so its range is a positive multiple of L. In particular **each individual range is at least L**. Thus:

* If all b are zero, 0 is common.
* Otherwise a common height must be an odd multiple of L. This gives exactly the required b-pattern iff the windows with b=1 are *precisely* the windows attaining valuation U. When that holds, L itself is common.

This is an exact equivalence about the finite screens: bounded intervals contribute no additional compatibility obstruction. In particular, 0 and L suffice as witnesses of compatibility; you do not need to form L merely to return yes/no. There is no growth in the arithmetic just from taking more overlapping windows: monitor whether a bit is on below the maximum valuation or off at that maximum.

## For two adjacent windows that covers the only nontrivial case

If the shared core of two adjacent windows is constant c, their only possible exceptions are their outside endpoints a and z. After the first fold each window has at most one nonzero cell, at its exterior edge. The two apex heights are exactly |a−c| and |z−c| at every respective full depth. The centered progressions are already those singletons (their ranges are 0 or G, and the endpoint has odd Pascal coefficient). Therefore on **two adjacent windows**, overlapping interval hulls and compatible progressions never leave a hidden bounded-CRT obstruction. The next merge is provably nonzero from these screens iff those progressions are incompatible. In the constant-core case its value is already explicit.

The condition on a *nonconstant common core* matters for three or more windows. At depth two use the positive half-gap tape (22,31,1,36,50). The three screens are
```
{3,9,15,21,27}, {5,15,25,35}, {7,21,35,49}.
```
They meet pairwise at 15,21,35, but have no common value. The unbounded congruences do agree at 105; the actual common core is just the constant site 1. This is a synthetic tape. A pairwise merge test cannot be reused as a certificate of one shared height across all three.

## The minimum positive separation is exactly one gcd unit

For adjacent windows with nonconstant common block, if their two congruences are incompatible, the minimum distance between their centered progressions is exactly D=gcd(G₁,G₂), not merely nonzero. Write G₁=Da,G₂=Db with coprime a,b. All differences are multiples of D, so it remains to attain ±D. There is a Bezout solution a x−b y=1 with 0≤x≤b and 0≤y≤a (use the modular inverse of a mod b, or x=1,y=a−1 if b=1). Its complement (b−x,a−y) solves the negative sign. The two solutions have different parity pairs, differing by (b mod2,a mod2), and they are exactly the two parity pairs for which a·b₁−b·b₂ is odd. Therefore the required parity pair is attained by one of them. Both heights lie between zero and L=Dab=lcm(G₁,G₂); the shared range puts them inside the screens. With a constant common block the exact minimum is instead the distance between the two explicit singleton heights. Checked 8,100 two-progression instances with both ranges set to the worst-case common cap L.

## Actual consecutive-prime replay

In the odd-prime half-gaps below 100,000 and for depths 2–48, the scan covers 449,508 neighboring pairs. The interval hulls overlap at 447,320. Of those, 223,200 have a strictly positive minimum separation of the two centered progressions. Most are already explained by ordinary parity, but **1,068** have the *same* ordinary parity and still cannot merge to zero. There are no compatible-CRT finite holes, as proved above.

For example the consecutive primes 463,467,479,487,491 give half-gaps (2,6,4,2). At depth two the left parent must be 2, while the right screen is {0,4}. Both parents are even and the two interval hulls overlap; the merge nevertheless has height at least 2. Its actual parent heights are 2 and 0. This is a local lower certificate, not a bound that forces the wall to remain 1.

### How to replay

Use the centered-screen source's sieve, gcd, range and Pascal-parity calculations. At each depth take successive centered screens [first,last] of step 2G (step zero for {0}). Check ordinary interval overlap via max(first)≤min(last). For the exact positive-separation counts, enumerate both progressions up to their small sample ranges, and take the minimum of |x−y|. For the same-ordinary-parity count compare the first values of the progressions modulo two, not the locally normalized bits. This replay uses only actual consecutive prime labels; the exact intersection decision does not need to enumerate heights.
