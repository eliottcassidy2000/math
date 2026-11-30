# Modular flip observability and the information in sliding windows

**Status:** exact classification, structural proofs and small finite
replay. This does not give a new Hamilton counter or prove Collatz or Chan–Pak.

## 1. The modular quotient of a labelled tournament

Fix n>=3 and permit every named arc-flip mask, reading H modulo m at
each. The only identifications are:
* m=1 or 2: all tournaments have the same readings.
* m=4 and n=4: cuts (Seidel switching) and simultaneous converse.
* Every other m>=3: just converse.

The distinction between a scalar and its operation-indexed readings
is the same as in [exact two-flip tomography](../exact_behavior_two_flip_tomography_20261130/README.md).
Here larger masks can be necessary: at n=5 the lexicographic edge masks
22 and 51 have equal mod-4 readings on every mask of weight at most
two. The weight-three mask 26 gives H=11 and 13 respectively.
All integers at the marked evaluations are ordinary counts.

### Proof away from modulus four

Let b be the Boolean edge bits, x_e=1-2b_e the signs, and
D=2 floor((n-1)/2). The raw Walsh expansion in the prior note says
the coefficient of a linear forest consisting of r nonempty even-edge
paths is +/- 2^r (n-|F|)! / 2^(n-1), and all other nonconstant
coefficients vanish. Thus H has degree D. On a D-edge path, mixed
differences across its D bits have absolute value exactly 2:
multiply its sign-variable coefficient by 2^D, and no higher term
can contribute. The sign, after correcting for a reference traversal,
gives the product of the path's signs at the initial tournament.
When m does not divide 4, +2 and -2 are distinct. Compare paths with
initial sequences a,b,c and b,a,c and identical suffixes. The common
edges cancel, giving x_ac x_bc. Such comparisons give all pairs of
incident edges, and the line graph of K_n is connected. This recovers
all signs up to common reversal. Mod 2 gives no information by Redei.

### The extra argument at modulus four

Put g=(H-1)/2 mod 2 as a Boolean polynomial. Its integer multilinear
coefficients before reduction follow by Boolean Möbius inversion:
(H-1)/2 takes integral values. Its top-degree monomials, of degree D,
are exactly the D-edge paths, each with coefficient 1. Indeed at odd n
no other even-path forest of that many edges is possible. At even n
a forest of that degree with two components has raw b-coefficient
divisible by 4 by the Walsh formula, so it vanishes after division by 2.
There is no larger term.

Equal readings for two starts are precisely a translation symmetry
b -> b+d of g, since all masks are tested. In g(b+d)-g(b), compare
the coefficient of degree D-1 on a path with D vertices, endpoints
a,b. Only top-degree monomials can contribute at that degree.
If n is odd, the outside vertex u can attach at either end, giving
d_ua+d_ub=0 for every such triple. This forces one constant flip bit
on every edge. If n is even, the two outside vertices u,v give

    d_ua + d_ub + d_va + d_vb = 0

whenever a,b,u,v are distinct. Fix a vertex 0. For each k!=0 the
equations make d_ki+d_0i constant in i outside {0,k}; call it t_k.
Symmetry gives a common c=t_k+d_0k. Therefore d_ij=s_i+s_j+c for
s_0=0 and s_i=d_0i+c. This allows only cuts plus converse.

The translation stabilizer is a subgroup invariant under relabeling.
If it contains a nontrivial cut, transposing one site of that cut
with a site outside and adding its image gives a two-site cut.
Every two-site cut would then be a symmetry. But at even n>=6,
take an ordinal join of transitive blocks A,B,C of sizes 1,2,n-3,
and switch B against its complement. The result is a directed
three-cycle of blocks. A simple directed odd cycle uses A once
and one nonempty run from each other block. Choosing only one B
vertex contributes twice, an even number. Using both, the allowed
C subsets have positive even size, numbering 2^(|C|-1)-1, odd.
By the [odd-cycle pack formula](https://arxiv.org/abs/2307.05569),
H rises from 1 to 3 modulo 4. Hence no nontrivial cut is a symmetry
at those orders.

At n=4, vertex-switching toggles the cyclic status precisely on
triples through that vertex whose other two incidences are
opposite. Their number d(3-d) is even. There are no other odd
cycles, so cuts really are symmetries here. This attains the
upper bound already proved. Conversely reversal always
preserves H by reversing each path.

One need not really query all mask sizes. The restrictions through
weight D uniquely determine the full response polynomial
over Z/m by multilinear Boolean Möbius inversion. This is a
depth bound, not the 2*binom(n,2)-query bound for exact integers.

## 2. What an exact sliding count forgets

For a binary tape let W_L(t)=sum_(i=0)^(L-1) b_(t+i).
Its difference W_L(t+1)-W_L(t)=b_(t+L)-b_t. Thus equal window
records imply that the tape difference is L-periodic and sums
to zero over one window, and these conditions suffice. A column
of indices congruent modulo L containing both symbols is
anchored. Only all-zero and all-one columns may be exchanged,
and their number must be preserved. With both L and M observed
on the infinite tape, the difference has period gcd(L,M) by
the Euclidean algorithm. Coprime widths therefore recover
every bit. A single width already recovers a sparse tape among
sparse tapes: a nonzero periodic difference would force one
tape to be one on an entire arithmetic progression. For the
[exact prime error register](../exact_prime_error_register_symmetry_20261129/README.md),
the baseline plus the endpoint difference gives these exact
prime-window counts, and prime density is zero.

For N=RL finite fair bits, if a and b columns are constant zero
and constant one, respectively, the preimage has size binom(a+b,a).
The chance of both kinds of constant column is exactly

    1 - 2(1-2^(-R))^L + (1-2^(1-R))^L,

by independence and inclusion–exclusion. For fixed L>=2 this is
asymptotic to L(L-1)4^(-R). In the fair dyadic Collatz experiment
this is also the chance of nonunique recovery of the initial
residue mod 2^(RL), by [parity conjugacy](https://doi.org/10.4153/CJM-1996-060-x).

For positive integers, if one shortcut Collatz orbit reaches 1
and another has the same infinite width-L record, the second
has an eventually periodic parity tape of density 1/2: the
difference is periodic with mean zero. Injectivity of the full
parity tape gives eventual periodicity of the orbit. In a positive
cycle with k odd and k even steps the ratio product is
(3/4)^k times the product of 1+1/(3x) over its odd sites.
It can equal 1 only when each odd site is 1. Thus the second
orbit also reaches 1. If phases agree eventually, the periodic
difference is zero everywhere. If phases disagree, L is even
and the entire tapes are complements. Backwards from 1 and 2,
the only predecessors of opposite parity are 2 and 1:
1 has only the even integer predecessor 2, and the odd
predecessor of 2 is 1. Therefore the only distinct starts
in this situation are 1 and 2 for even L. This does not
prove eventual periodicity for unrelated starts.

## 3. The same filter hides a factor of three on blue rows

On 2m+1 vertices in increasing path order, keep every free arc
forward except the gap-two row. Reverse that row's even slots
or its odd slots. The row has length 2m-1, so both alternating
patterns are palindromic and both boards are blue. Every
width-two sliding count is the same on the two full boards
(where a one-cell row has no full window). The former is the
m-seam [unit spacer ribbon](../zeckendorf_aliquot_permutohedron7_20261130/README.md)
with H=3^m. The latter keeps an ordinal singleton at each end
and has the (m-1)-seam ribbon inside, hence H=3^(m-1).
For example 9 and 3 at order five are invisible to this
filter. Thus aggregation which is almost surely reversible
on a fair tape is not reversible on the structured blue boards.

Run node replay.js for the finite checks. It verifies the
classification on all masks through order five at the listed
moduli, the explicit radius-two collision, finite window
ambiguity, and the ribbon counts through order eleven.
