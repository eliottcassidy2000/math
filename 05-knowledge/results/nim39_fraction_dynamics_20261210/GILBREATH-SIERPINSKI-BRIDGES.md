# Gilbreath via two different Sierpiński constructions

**Gilbreath remains OPEN.** The [main result for a winner](GILBREATH-FOURTEEN.md) constrains which prime gap could cause a first failure. The [three-window result](GILBREATH-THREE-WINDOWS.md) also applies when the winning height stays odd for a long time.

Start the odd primes at 3 and halve their gaps. Each cell of the triangle is the absolute difference of its parents. Gilbreath asks whether the first column of this triangle stays in $\{0,1\}$. Indeed the original first gap is 1. An original leading 1 followed by $2a$ gives a new leading 1 exactly for $a=0,1$. From a putative first bad cell, trace the larger parent backwards. Read forward, this path starts at one half-gap $G$ and loses exactly the skipped parent's height at each step. We call that loss a payment. Following this one path keeps track of **who** pays.

## What the results say

Let $s<n$ be the last wall one before a first failure of half-gap height $h$ at $n$. The winner is at column $n-s$ with height $h+1$ on row $s$. It pays a final unit and then pays nothing. Let $L$ be the longest uninterrupted stretch at odd heights up through row $s$. Fix $0<\alpha<1$. The bounds below concern sufficiently large $n$ and give no numerical onset.

| Scope | Necessary condition |
|---|---|
| $L\le n^\alpha$ | [At least eight odd payments for even $h$, seven for odd $h$](GILBREATH-SURVIVING-ARC.md), all after $n^\alpha$. Two additional earlier positive payments are compulsory. |
| Same hypothesis, using the opening comparisons | [The source gap is at least 28](GILBREATH-FOURTEEN.md). If $n-s\le n^\alpha$ too, it is at least 30. Both are ordinary prime gaps. |
| Source gap 28 and $L\le n^\alpha$ | The payment amounts start with $(1,2,1)$ or $(1,1,1,1)$ and continue with $10-h$ units, $h=2$ or $3$. Both $s$ and $n-s$ must have exponent tending to one. |
| Source half-gap six and $h=2$ | [Three widely separated free turns at height three](GILBREATH-THREE-WINDOWS.md#what-six-must-do-beside-zero) persist even allowing unrestricted directions. This uses no bound on $L$. |
| Arbitrary prime prefix, regardless of safety | [Separated switches with distinct residues](GILBREATH-SWITCH-MESH.md) occur simultaneously at polynomially many cut depths for a common width selected from any higher fixed power band. |

The first two rows also hold for any wall segment $1,0,\ldots,0,h$ with earlier history unrestricted. A consecutive stretch can include odd heights of different sizes. For a bounded source an almost full-exponent stretch therefore contains a **constant** odd plateau of the same exponent. Neither the finite experiments nor these necessities rule out such a plateau.

## What transferred across subjects

The starting points were [the paid Nim estimate](GILBREATH-EIGHT-NIM.md), [the merged spike](GILBREATH-MERGED-SPIKE.md) and the [single cheap switch](GILBREATH-SOLE-SWITCH.md). The corrected near miss was counting many switches anywhere in the cone as many losses on the chosen path. The underused information was the **phase of a translated half-period**, retained even when the total number of activated sites is known. The method cards used here are [keep observer, recurrence class and finite head](../../../00-navigation/META-PATTERNS.md#keep-observer-recurrence-class-and-finite-head) and [preserve the selected side](../../../00-navigation/META-PATTERNS.md#preserve-the-selected-side-not-only-the-walls).

* **Sierpiński numbers and wheels.** In the [78,557 calculation](SIERPINSKI-CLOCK-78557.md) individual divisor tests cover exponents. We instead keep the names of the primes deleting positions in a wheel. Two neighboring deletions can make a high gap. The [exact wheel calculation](GILBREATH-WHEEL-FRONTS.md) gives two scaled Sierpiński triangles on the wheel of $3qr$ and distinguishes prime distances 2 and 4 by their first interactions. A real prime block starting at 18,540,463 forces the hole count from two to six with **zero** charge to the surviving three. Thus the prediction that a sieve could make omissions compulsory works locally. Their proposed conversion into payment fails.
* **Sierpiński gasket and Nim.** Parity makes a cell an XOR over the Pascal submasks. A turn through an odd height can contribute one such read for free. The [two-mask test](GILBREATH-TWO-MASKS.md) measures the fraction of surviving subblocks. [Three masks](GILBREATH-THREE-MASKS.md) bring in opposite phases. At a shared digit, the overlap of two translated semicircles is one arc. Every higher test from these same two lists keeps or drops each copy whole. Retaining the signed sum on one arc makes cancellation testable. This gives the [third deletion](GILBREATH-SURVIVING-ARC.md), then the [three whole windows](GILBREATH-THREE-WINDOWS.md). A fourth mask could introduce a cut inside such an arc.
* **Rule 30 and binary rank.** A rank calculation distinguishes many different rows when the spectral edge is attained. The [missing-column identity](GILBREATH-SWITCH-MESH.md#a-missing-column-leaves-one-possible-background) instead separates the full blocks of a finite Newton polynomial from its partial last block. Together these give the unconditional distinct-residue statement. An occupied grid alone has no rank guarantee.
* **Collatz and integer folds.** The [prefix occupancy argument](GILBREATH-GROWTH-CODE.md) counts repeated uses of one stretch of weak comparisons. It reaches $1.10\log_2\log X$ rows for the stated prime-window escape test, up from $1.01$, with smaller escape fraction and tolerance. It controls the distribution of integer heights. A small divisor with arbitrarily many allowed multiples remains possible.
* **Block means and small rational coefficients.** [Sparse periods](GILBREATH-SPARSE-PERIODS.md) treats arbitrarily many fixed masks with aligned shared bits. This result assumes $\beta<1$ for the mod-four character. Complete periods expose a bounded-dimensional vector of means with controlled denominators. A single unaligned shared bit can invalidate that denominator bound.

## Next obstruction

In the case $G=6$, $h=2$, the late free turns are compulsory. The [three arithmetic seeds](GILBREATH-THREE-SEEDS.md) give a test involving the actual ordered prime bins. What remains is to exclude the reconstructed prime orientations with **these particular turns** at all entrance depths, or to force one more positive sibling on this same route. Extra charges to parallel winners do not do it.

## Reproduction

The six Python checkers use the standard library. Run each with `python3 -B` or `python3 -BO` in this directory. The [combined run](gilbreath_sierpinski_checks.txt) records matching outputs and SHA-256 digests. The scripts test finite statements and proof mechanisms. The prime-sign and primitive-cut estimates used in the asymptotic arguments are inherited with the hypotheses linked in the individual proofs.
