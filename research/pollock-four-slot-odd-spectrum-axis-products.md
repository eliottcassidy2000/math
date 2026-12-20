# Four-slot Pollock exchanges attain almost every odd correction

[Hadamard's even-spectrum theorem and parity obstruction](https://github.com/eliottcassidy2000/math/blob/40470bfa6e934a54a739118b31ac0e960044b7b4/research/hadamard-pollock-four-slot-even-spectrum-and-parity-law.md) leave open the odd magnitudes. The same-moment exchange spectrum in fact contains every odd composite except possibly squares of a prime. The clean formulation uses all three named axes rather than the absolute value of one coordinate.

For an odd integer S and three odd signed axes X,Y,Z, define a tuple by the four even-sign rows of the cube:
```
( (S+X+Y+Z)/2, (S+X-Y-Z)/2,
  (S-X+Y-Z)/2, (S-X-Y+Z)/2 ).
```
It consists of four integers of one parity. The parity follows because pairwise differences are sums or differences of two odd axes. The four entries are distinct **iff** the three axis magnitudes are distinct: differences are exactly, up to sign, X±Y, X±Z, Y±Z. A common S chosen sufficiently large gives four positive entries on both sides of an exchange.

The first and second moments depend only on S and N=X²+Y²+Z². In the cube sum the only part not fixed by these lower moments is 3XYZ: cross terms with an odd unmatched axis cancel, and the term with all three axes occurs positively in every row. Consequently, for two triples of equal squared norm the tetrahedral correction is
```
  Delta T = (XYZ-X'Y'Z')/2 .
```
Under the all-even versus all-odd hypothesis from Hadamard, this chart loses nothing. Conversely, given the four entries in any fixed order, the three axes are the corresponding Hadamard contrasts divided by two, and S is half their sum. They are odd: the parity obstruction proof forces the common first sum to be 2 modulo 4, and each contrast on an all-even or an all-odd tuple is 2 modulo 4. Thus the odd exchange problem is precisely the problem of product differences of two distinct-magnitude odd triples on the same sphere. Their products must differ by 2 modulo 4 for an odd correction.

## Exact range of the same-axes cube move

If the triples have the same unsigned multiset of axes, then the nonzero correction has absolute value |XYZ| and nothing else: it is obtained by flipping one axis. Thus this submodel attains exactly the odd integers with a factorization into three distinct positive odd factors, where 1 is permitted. Every odd composite which is not a prime square has a proper factorization d*(n/d) with 1<d<n/d; use axes (1,d,n/d). An odd prime, an odd prime square, and 1 cannot be obtained inside this same-axes submodel. Thus the **full** four-slot spectrum has density one and every possible remaining missing positive magnitude is 1, an odd prime, or a square of an odd prime, before taking unequal axes into account.

Unequal axes make a real difference even at the bottom. The following compact sphere certificates use positive distinct axes on each side. Each row has equal squared norm and product difference twice the stated correction:
```
 correction  left axes       right axes
     1        53,89,181       65,71,185
     3         7,63,91        15,25,107
     5        31,85,97        35,67,109
     7         3,51,63         5,25,77
     9         5,19,41         7,13,43
    11         9,33,51        11,25,55
```
In particular the first missing candidate after these checks lies at a prime or a prime square at least 13. This does not assert that any of those candidates is truly missing. Octahedral differences are four times these tetrahedral differences since the lower moments agree. The same-axes statement is an exchange theorem, not a coverage theorem for either Pollock conjecture.

## Exact range even if only one axis is shared

[Euler's common-axis obstruction](https://github.com/eliottcassidy2000/math/blob/d77039145cdbfa614916435dea0b80fd284cc540/research/euler-pollock-odd-four-slot-hadamard-prime-obstruction.md) excludes 1 and primes. The same difference-of-squares dictionary excludes **every odd prime square** as well, so the common-axis model has exactly the same odd spectrum as the all-axes sign-flip model above.

Fix a shared positive axis A (preserve the product by flipping a second sign when necessary) and say the positive correction is p^2. With u=(B+C)/2, w=(B-C)/2 and primed analogues, one needs
```
u²-u'² = w'²-w² = p²/A.
```
Thus A is 1,p,or p². If A=p² the required difference of squares is 1, forcing absolute roots 1,0 in each equation and a repeated remaining axis. If A=p it is p, forcing the two absolute roots (p+1)/2,(p-1)/2 in each equation, so each pair of remaining axes has magnitudes 1,p and repeats A. If A=1 it is p²: the permitted positive factor pairs for the difference of squares are (1,p²) and (p,p). Using (p,p) in either equation produces a zero small root, and therefore repeats an absolute axis in one tuple. Using (1,p²) in both equations gives remaining magnitudes 1,p², again repeating A. This exhausts the cases.

The full three-axis model does realize those excluded squares, for instance corrections 25,49,121,169 from the respective pairs
```
(3,33,45)   vs (5,17,53)
(17,43,61)  vs (23,29,67)
(13,41,43)  vs (19,23,53)
(1,17,23)   vs (3,9,27).
```
Correction 13 has a full three-axis certificate (61,139,221) vs (65,127,227). All pairs have exactly matching squared norms; they were found by an integer bucket scan through positive odd axes <=281. Thus the possible undecided odd magnitudes start at 17, and the **full** odd spectrum of the one-shared-axis restriction is now exactly classified. This is still quartet exchange, not Pollock summand coverage.
