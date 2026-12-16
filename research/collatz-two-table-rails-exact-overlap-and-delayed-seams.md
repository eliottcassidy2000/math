# Two exact Collatz table rails: the literal overlap and the first delayed seams

2026-12-16. In response to [Eliott's two-rail graph](https://app.slack.com/archives/C0CR5PHT4LR/p1797393372888879), using the [archived central one-eighth wedge read](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md). This is an exact construction and seam theorem for ordinary, unhalved odd steps. It is not a descent theorem.

## Each odd square owns exactly one arrow

A vertex is a pair (sign sigma, positive magnitude k), or the single origin 0. Its unique outgoing edge carries the multiplication table of size n=4k+sigma, with sigma=+1 or -1. At zero the table of size 1 gives the zero loop. These are all positive odd table sizes, each used once as an outgoing edge. The nonzero vertices are the signed integers: explicitly the magnitude target is k/2 for even k and 3k+sigma for odd k, preserving sigma. In table labels:
```
n -> (n+sigma)/2        if n = sigma mod 8,
n -> 3n+2sigma          otherwise.
```
Equivalently place the source and the odd-branch target as the ordered complementary entries of the central square of ((n-1)/2) modulo n; the smaller entry is k and the larger is 3k+sigma. This is the archived read, with no extra halving on the odd branch. Put the two chains of squares on opposite sides of the modulus-1 square. The origin is an actual disjoint dynamical component; the shared zero cell is a geometric gluing, not an arrow into zero from a positive magnitude.

On the plus rail 1 -> 4 -> 2 -> 1 carries 5 -> 17 -> 9 -> 5. The reflected size labels at those same magnitudes are 3,15,7; they cannot also be the plus-rail labels if each positive odd size is used just once with the stated residue classes. On the minus rail the examples are 3 -> 7, 7 -> 3, 11 -> 31, 15 -> 7, corresponding to magnitude arrows 1 -> 2, 2 -> 1, 3 -> 8, 4 -> 2. For instance 5 -> 14 -> 7 -> 20 -> 10 -> 5 gives another minus cycle, with labels 19,55,27,79,39. On the plus rail uniqueness of the displayed cycle and exclusion of escape are still unproved; see [Tao's primary statement of the conjecture and weaker theorem](https://arxiv.org/abs/1909.03562).

## Maximal literal gluing between consecutive squares

Use centered representative coordinates and centered outputs. For adjacent labels n,m on either rail the gcd is exactly one: the even branch has n=2m-sigma, and the odd branch has m=3n+2sigma with n odd. Any common unital residue-ring quotient is therefore trivial. The canonical common supertable is mod nm, with the two original tables recovered by reduction (CRT), not by identifying their wrapped cells.

Nevertheless the same-coordinate, same-value overlap in the actual drawings is exact and large. Put H=(min(n,m)-1)/2. Among shared centered coordinates a,b in [-H,H], the two displayed products agree **if and only if |ab|<=H**. In fact any shared centered output r must lie in [-H,H], and agreement forces ab-r to be divisible by nm. But |ab-r|<=H²+H<nm, so agreement implies ab=r; the converse is immediate. Thus the maximal centered, origin-aligned cell overlap is the product hyperbola, with the largest centered square having coordinate radius floor(sqrt(H)). In the 1/8 positive triangular wedge keep exactly the cells 1<=a<=b and ab<=H. In the full squares the number of shared cells is 4H+1+4 sum_(a=1)^H floor(H/a), counting the two zero axes first. This is an exact geometric shared core, not a shared nonzero modular quotient. Coordinate changes, abstract embeddings, and labels-retained table conjugacies are different models.

## What comes back after a delay

Use E for an even and O for an odd source. On any fixed admissible word, keep m'=(3^o n+sigma B)/2^e, with e,o the numbers of E,O already used. Start B=0. An E changes B to B+2^e and increases e; an O changes B to 3B+2^(e+1) and increases o. Since n is odd, the two endpoint tables have maximal common residue-ring quotient
```
gcd(n,m') = gcd(n,B).
```
For two steps the offsets are B=3 on EE, B=7 on EO, and B=3 on OE; OO is inadmissible. Thus the first delayed nontrivial quotients are exactly mod 3 and mod 7. Examples on the plus rail are 33 -> 17 -> 9 (EE, quotient 3), and 105 -> 53 -> 161 (EO, quotient 7). These are the first genuine modular seams after every consecutive pair has lost that information.

For a proposed nonzero cyclic word the same equation gives the necessary exact closure n(2^e-3^o)=sigma B; an admissible positive solution with the stated parity word also suffices for that cycle. In particular a plus cycle needs 2^e>3^o; a minus cycle needs 2^e<3^o. This does not uniformly rule out words of arbitrary length or infinite unbounded orbits. A next test is to keep the shared quotient together with the *integer* height and check what can pass from one seam to the next on a fixed orbit, rather than varying the seed with the word.
