# All three- and four-cell circuits in Gilbreath parity

Write X=x, Y=1+x in F₂[x], so the parity read at column a, depth d, is the linear form X^aY^d. This applies to the parity of every absolute-difference tape, including prime half-gaps. It does not say the tape is fair or that parity controls the integer wall. It extends the [displaced strip and Frobenius triple](https://github.com/eliottcassidy2000/math/blob/41de85e5a25b718e56c6e6b8c97326b862eb84c2/research/littlewood-gilbreath-two-strip-rank-and-dyadic-xor-circuit.md) and the [aligned vertical register](https://github.com/eliottcassidy2000/math/blob/672e1557a78cf5e59bb41681e4d63d2b59551549/research/gilbreath-many-aligned-strips-one-vertical-register.md). It applies also to individual transformed strip checks, whose forms are X^aY^{d+j}.

## Classification

Normalize any sum of distinct cells by removing their common monomial (independent translations in column and depth). Allow swapping X and Y and uniformly multiplying all normalized exponents by a power of 2. The only three-cell relation is (1,X,Y). The four-cell relations are precisely the rows below, where B runs over powers of two ≥2.

| normalized cells | single helper cell joining two XOR triangles |
| --- | --- |
| X,Y,X^B,Y^B | 1 |
| X,Y^B,X^{B+1},Y^{B+1} | XY^B |
| 1,X^{B+1},Y^B,X^BY | X^B |
| 1,X^{B−1},Y^B,X^{B−1}Y | X^B |
| 1,X,Y^{B+1},X^BY | Y |
| 1,X³,Y³,XY | **none** |

Every equation means the four listed linear forms sum to zero. Distinct cells represent distinct nonzero polynomials, so these equations are circuits, and any proper subset of the four forms is independent. In particular the exceptional pattern has rank three, and with fair top-row bits any three reports are independent yet the four reports have only eight possible words.

## Proof of completeness

At X=0, the number of terms with X-exponent zero is even; at Y=0 the same holds for Y. In a relation of three or four distinct terms the count is exactly two at each end: if all four have exponent zero in X they are distinct pure powers of Y and independent, and similarly for the other end. For three terms, the two positive-exponent slots lie on different terms (otherwise there are two copies of 1). Hence the equation is X^a+Y^b=1. Degrees give a=b, and the only solutions are powers of two by the binary expansion of (1+X)^a. Equivalently, after stripping squares, differentiating forces its remaining odd exponent to be 1.

For four terms the two sets of positive-exponent slots have intersection zero or one; two would again repeat 1.

* Disjoint slots give X^u+X^N=Y^v+Y^N, with the largest X and Y exponents both N by degree. Valuations give u=2^{v₂(N−v)} and v=2^{v₂(N−u)}. Divide all exponent coordinates by the smaller of u,v, which divides N, and swap if necessary. Now u=1. If v=1 this is X^N+Y^N=1, whence N is dyadic. Otherwise v is even and N is odd. Differentiate to get X^{N−1}+Y^{N−1}=1, so N−1 is dyadic. The original equation then gives v=N−1. These are the two pure-axis rows of the table.
* One shared slot gives 1+X^a+Y^b=X^cY^d with a,b,c,d>0. Strip common powers of 2 from the exponents; if a and b are both even the left side is a square, so c and d are both even too. By swapping, take a odd. If b is even, differentiation forces d=1 and c=a−1 (c even) or c=a (c odd), because the derivative is the single monomial X^{a−1}. Substitution gives 1+Y^b=X^b with b respectively a−1 or a+1. These give rows 3 and 4. If a=1 and b>1 is odd, the derivative 1+Y^{b−1} is nonzero at Y=0. Thus d=1 and it must be a pure X-power; as above b−1=B is dyadic. Substitution gives X^BY, row 5. The case a=b=1 gives zero on the left and is impossible. If a,b>1 are both odd, the derivative is nonzero at both ends. Thus c=d=1 and the derivative is 1. It follows that X^{a−1}+Y^{b−1}=1, so a=b=B+1 with B dyadic. The original left side equals X+X^B, which equals XY only for B=2. This gives row 6.

For the first five rows, pair the entries so each pair sums to the listed helper: their two triangles share that cell. In the last row, every possible pairing has pair sum divisible by Q=X²+X+1: the three sums involving 1 are XQ, YQ and Q, respectively. Q is coprime to X and Y. The obstruction survives common translation, transpose and Frobenius dilation; none of those sums can be one cell. A sum of two distinct three-cell circuits with four surviving cells must share exactly one cell, so the obstruction rules out all two-triangle decompositions. Three triangles cannot give an even support size. Four suffice, as the following triangles XOR to the exceptional support:
```
{1,X,Y}, {X,X³,XY²}, {Y,Y³,X²Y}, {XY,XY²,X²Y}.
```
This is an exact small tetrahedral obstruction: four marked cells with no three-report dependency and no single intermediate cell for a pair of triangle checks, but precisely four elementary/dyadic triangle checks suffice if hidden cells are permitted.

## Finite check and scope

An independent check used all 784 cells (a,d) in [0,27]². Encode X^aY^d as a BigInt bit set, hash each unordered pair by its XOR, and take distinct disjoint pairs in each bucket. Keep only normalized quadruples, so the minimum a and d are both zero. Exactly 94 distinct supports remain and all match the six families after swap and dyadic scaling; generating the six families independently also yields exactly 94. Neither this check nor the proof analyzes the distribution of actual prime top bits. At odd primes the sign gauge is a separate obstruction; see [the diamond sign audit](https://github.com/eliottcassidy2000/math/blob/de58a863710894a7262151857c5c79115e22edb2/research/littlewood-gilbreath-odd-prime-flat-cones-pascal-floor.md). The next question is which larger binary circuits need new internal cells or a genuine non-graphic gluing.
