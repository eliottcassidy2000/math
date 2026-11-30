# AMM 12592 on the Collatz parity tape: equal coin weight versus equal endpoint

**Status:** exact cylinder and same-endpoint pairing theorems; finite
minimum certificates for seven small prefix weights. No improvement
claimed to the original AMM deadline, or solution of Collatz or Chan–Pak.

## 1. The fair tape is real in the spatial model, not on a fixed orbit

In the [primal model](../collatz_primal_finite_return_20261130/README.md),
an odd step forces even next. After an even step, the new parity
is spatially fair: uniform dyadic lifts split equally. Use the
shortcut clock S(x)=x/2 on an even state E, and S(x)=(3x+1)/2
on an odd state O, combining the mandatory first halving. Each
branch maps Haar on its specified parity class onto Haar on
all of Z_2. Hence the shortcut parity tape is iid fair under
Haar sampling, independent of any marked initial odd-modulus
residue. This is the finite-cylinder version of
[Bernstein–Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).

Two successive O **inputs** require x=3 mod 4 and give

    S^2(x)=(9x+5)/4.

They have probability 1/4 before observing any parity, or 1/2
given that the first input is odd. If what is required instead
is two consecutive *accelerated valuations* k=1, then the
final output must also be odd: x=7 mod 8, probability 1/4 given
an odd start. The full primal pattern is O,E,O,E,O (including
the three odd endpoints). The 9/4 is a slope, not an exact ratio
for a positive x, and is unrelated to the computational
matrix-multiplication exponent apart from its numeric value.

For signed choices eps_1,eps_2 in {-1,+1}, keeping both halvings
exactly one gives (9x+3 eps_1+2 eps_2)/4. On the four odd classes
mod 8 the unique sign choices are (--), (+-), (-+), (++),
respectively at x=1,3,5,7. To see this solve
9x+3 eps_1+2 eps_2=4 mod 8; the resulting congruence also forces
the intermediate state odd. The four carries are -5,1,-1,5,
respectively. This is a four-sheet version of the same two-step
slope, not four possible moves of the fixed plus rule.

## 2. What an AMM balance does and does not preserve

[Elliot Glazer's AMM Problem 12592](https://sites.math.rutgers.edu/~zeilberg/EM26/AMM326.pdf#page=3)
gives an unknown-bias coin and asks for an exactly fair output
by a deadline depending on the initial constant-run length n:
2n or max(2,2n-1). The repository's
[spine and Bernstein-balance work](../../../06-writeups/amm12592-minimal-c-frontier-synthesis.md)
keeps the length and the number of symbols of each type. Two words
with equal length and equal odd count have the same probability
for every hypothetical Bernoulli bias. Actual Collatz parity is
fair under the spatial experiment above; the unknown bias is a
separate test for a robust combinatorial pairing.

Let a shortcut word w of length L have m odd steps at zero-based
positions i_1<...<i_m. Its affine formula is

    S_w(x)=(3^m x+C_w)/2^L,
    C_w=sum_(j=1)^m 2^(i_j)3^(m-j).

For a fixed word the admissible input class is the unique class
mod 2^L given by 3^m x+C_w=0 mod 2^L. This follows either by
solving the branches backwards over Z_2 from an unrestricted
endpoint, adding one parity bit each step, or by composing the
affine maps and comparing the resulting unique residue.
An integer endpoint y has a start for w iff
2^L y=C_w mod 3^m; when this holds x=(2^L y-C_w)/3^m is integral,
has the correct parity itinerary, and is positive for all
sufficiently large such y.

Thus same length and same m preserve coin probability and slope,
but **exact common integer endpoints are possible iff the carry
also agrees modulo 3^m**. The shortest failure is OE versus EO:
same coin weight, carries 1 and 2, disjoint endpoint classes mod 3.

More generally, freeze a shared prefix of length h and odd weight a.
For suffixes w,w' of equal length and odd weight m, the complete
carry is 3^m C_prefix+2^h C_w. Therefore the exact joint guard is

    C_w = C_(w') mod 3^(a+m).                              (*)

This is a replacement for a plain Bernstein cell by a ternary
refinement. Matching words inside a cell of (length, weight, carry
residue) is bias-blind and permits equal exact integer tails.
It need not give a full prefix-free extractor with the original
deadline. At the level of odd-modulus residues coprime to 3,
an input offset for this pairing is always solvable; the guard
above is specifically about a common *integer* endpoint.

## 3. Exact obstruction to a critical-shell, same-tail extractor

An adjacent swap of E and O inside a word changes its carry by
2^i times 3 to the number of later odds. It never meets (*).
If the j-th odd site moves by d>0 without crossing another odd,
the change is 3^(m-j) 2^i (2^d-1). Hence the exact condition
for a single such move is

    d = 0 mod (2*3^(a+j-1)).

Indeed the order of 2 mod 3^b is 2*3^(b-1), from the order mod 3
and v_3(4-1)=1. Simultaneous moves can cancel: at a=1 the length-six
suffixes OEEOEE and EOEEEO have m=2 and carry difference 27.
With shared prefix OE they give the same terminal 2 at time
eight from starts 17 and 13, respectively. Another example
keeps the actual two-odd 9/4 block on one side: 227 follows
OOEEEEEE and 213 follows OEEEEEEO to the common endpoint 8.
Their carries are 5 and 131, congruent mod 9.

For distinct suffixes of fixed length L and positive weight m,
their carries are different integers: the least bit position
where they differ gives the exact 2-adic order of the difference.
The minimum carry puts all odds first, yielding 3^m-2^m;
the maximum puts all odds last and multiplies this by 2^(L-m).
So any equal-endpoint pair must satisfy

    3^(a+m) <= |C_w-C_(w')| <= (2^(L-m)-1)(3^m-2^m),
    in particular L-m > a log_2 3.

In the AMM critical shell O^n E the prefix has a=n, and a
deadline of 2n gives only L<=n-1 extra symbols. Thus **there
is no same-length, same-weight pair in that shell which
also permits a common exact Collatz endpoint by the AMM deadline**,
even before attempting to cover all input streams. This is not
a lower bound for AMM itself: its extractors may balance across
different cylinders or simply forget the arithmetic endpoint.
The opposite shell E^n O only has a=1. The same critical length
has very different arithmetic cost depending on the leading symbol.

## 4. Coordinated changes have a linear upper bound

Let L_a be the shortest suffix length allowing a nontrivial
same-length, same-weight, same-endpoint pair for prefix odd
weight a. It depends only on a, not on the other prefix details,
by (*). If binom(L,m)>3^(a+m), two different words of weight m
have the same carry residue. The binomial identity

    sum_(m=0)^L binom(L,m)/3^m = (4/3)^L

shows that a pair is guaranteed as soon as (4/3)^L>(L+1)3^a.
(The extreme weights cannot meet the strict inequality for a cell.)
Thus

    1+a log_2 3 < L_a <= a log(3)/log(4/3) + O(log(a+2)).

Here 4/3 is not a guessed growth multiplier: it is the exact
factor from weighing each added odd bit by the extra factor
of 3 in the residue guard. A single movable odd can need an
exponential gap, but coordinated ones guarantee a linear-length
collision. The replay enumerates only the small suffix fibres
and finds L_a=3,6,7,9,12,13,15 for a=0..6. It checks the two
short-step signed cylinders and the explicit endpoint examples.
Finding such a pair is weaker than partitioning all words into
fair pairs, and neither assertion makes a fixed Collatz orbit
sample its fair spatial law.

Replay with python3 replay.py (standard library).
