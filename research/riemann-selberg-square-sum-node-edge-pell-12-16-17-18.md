# The 3–4–5 node/edge switch: 12 gives the last node, 16–18 give three named edges

This follows Eliott's [node-to-edge and odd-square instruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797611036723949)
and builds on the repo's [prime/square decoder](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/decoder_prime_square_20260925.md),
[odd-square primitive triangle chart](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/odd_square_20260921_triangles.md),
and [normalized triangle shape and altitude](https://github.com/eliottcassidy2000/math/blob/5d30998d85d21fc990caf5bc5dc71fc310b04005/05-knowledge/results/odd_square_20260921_shapes.md).
The analytic source is [Henriksson, §§2–5](https://hexagonmath.org/pdf/2612.03876v1).
The arithmetic and graph results below are unconditional. The
degree-25 function construction for the new prime scale uses the
preprint's correction argument and is not independently Lean-audited.

## The same endpoint test controls two events

At a right-closed odd-square bracket with top C², a node n inside the
bracket can have a second hit 2n inside it iff n<=floor(C²/2).
A square-sum graph Q_N on 1..N has a C²-edge for the first time at
N=floor(C²/2)+1 (C odd): the first edge is
(floor(C²/2),floor(C²/2)+1). Proof: x+y=C² with x<y implies y>=ceil(C²/2),
and the two central integers attain the bound. The last node which
can double and the first new node which cannot form the first edge.
In the degree-C² packet bookkeeping, marking primes near N^n
makes their products near N^(2n). Thus the very same integer comparison
decides whether two marked primes could contribute below N^C²
(at equality the one-sided choice of window decides). For an odd C
there is no equality.

The historical prime escape set really is {2,3,11}: the only successful
node lists are (2,3,4) below 9 and (10,11,12) below 25. With the exact
right-closed convention B_m=((2m-1)²,(2m+1)²], the gap between twice
the least included integer and the upper end is 4m²−12m+3, positive
for m>=3. Replacing the upper weak bound by a strict bound does not
change these prime doubles. This is the same lower-bound condition
that must be stated in the packet comparison; counting p itself would
make the question trivial.

## Why the first 12 are natural for 3–4–5

For any primitive right triangle with legs a<b and odd hypotenuse C,
the hypotenuse altitude in ordinary units is ab/C, hence ab/C² after
normalization. The last doubling node satisfies
```
floor(C²/2) = ab + floor((b-a)²/2).
```
Therefore the normalized altitude numerator equals the last doubling
node **exactly for consecutive legs**. This is not just matching
numbers at (3,4,5); it characterizes the negative Pell family
(2a+1)²−2C²=−1. For 3–4–5 the common numerator ab=12 also equals
the perimeter. The first new edge is (12,13), precisely the even leg
and hypotenuse of (5,12,13) in the archived u=5 odd-square fibre.
The second triangle in that fibre is (15,8,17), giving the edge (8,17).
The two are the entire primitive fibre: the lower odd roots are 1
and 3. Keeping the endpoint difference recovers the lower root
since (h−e)=v²; recording only the upper square 25 loses it.

More generally the two ordinary square reflections R_a(x)=a²−x and
R_b(x)=b²−x compose to a translation of length b²−a². The next
reflection R_C differs from R_b by a translation of length a².
Since gcd(a,b)=1 the two translations generate the integers on
the unrestricted line. Truncating to actual positive interval
addresses destroys that transitivity and leaves genuine finite
endpoint obligations: the graph filtration below is a concrete case.

The unchanged numerical test for a right-hand zero in the packet
model with count exponent a² and position exponent b² is
a²<b²<2a². Every nondegenerate consecutive-leg Pell triangle passes
this test because b/a<=4/3. If we also impose Henriksson's original
correction norm inequality a²/b²<3/5, **3–4–5 is the only such
consecutive-leg triangle**: a=1,2 give no integer hypotenuse, a=3
passes, and for a>=4 the ratio (a/(a+1))² is at least 16/25>3/5.
This explains why the first geometric model and the published
norm window meet at this triangle, without asserting that other
norms or degrees cannot work.

## The three literal edges and the analytic half-line

In Q_12 the exact connected components are the paths
```
8–1–3–6–10,     2–7–9,     12–4–5–11 .
```
Only sums 4,9,16 occur. In Q_15 there is the Hamilton path
```
8–1–15–10–6–3–13–12–4–5–11–14–2–7–9 .
```
At 16,17,18, the only edges born with the new vertex are
```
(9,16), (8,17), (7,18), all on x+y=25.
```
The first two extend the two path ends. The third attaches to
interior vertex 7; all three new vertices are leaves in Q_18,
so no Hamilton path exists there. At 18 the next would-be edge is
the forbidden diagonal 18+18=36. The number 16 therefore makes a
literal square-to-square edge (9,16), 17 holds the other u=5
triangle edge, and 18 is the diagonal-hole switch. The triple
(9,16,25) now controls actual edges, not merely three labels.

Keep the packet count N^9 fixed and read its moving exponent b
at the three new endpoints b=16,17,18. The model
1-N^(9-bs) has balance lines 9/16, 9/17, 1/2, respectively.
Thus precisely at the first leaf-overload edge, the same endpoint
number moves the packet line onto the critical line. The first
two edges give genuine rightward zero models. This is a transfer
of named indices and exact transition tests, not an equivalence
between Hamiltonicity and GRH.

The b=17 line also passes the quantitative preprint audit. Keep
the original correction and ζ(25s) background. Take N^9 negative
primes in the window above N^17 of length N^(68/5), and use the
box 21/40<=σ<=27/50, |t|<=3. The prescribed norm is O(N^-6/5).
The bounds in Lemma 5.1 are
N^(25−50σ)+N^(10−25σ)=O(N^-5/4). The largest reflected exponent
in Proposition 5.2 is
50(1−2σ)+9−17(1−σ)=42−83σ<=−63/40.
The packet k^25 tail exponent is 9+8/25−25σ<=−761/200, and the
relative-width error exponent is 9−17σ−17/5<=−133/40.
Hence the new box has the same form of approximation with error
O(N^-5/4). Rouché on disks of radius 1/(17 log N) centered at
9/17+2πij/(17 log N) gives one zero in each fixed-index disk,
including a conjugate nonreal pair, conditional on the preprint's
repair. At b=18 the proxy lies exactly on the line where the
reflected Mellin integral is no longer a uniformly smaller term;
do not transfer the b=17 approximation there.

For the tournament project use the actual matching of opposite
labels x and 25-x as the comparison ports, retaining the marked
endpoint b. The unmarked 25-round board cannot tell which of
16,17,18 has been activated. Comparing only the pair-sum value
25 would lose both the leaf obstruction and the changing balance
line. The old tournament finite reciprocal product has a different
analytic role; nothing here supplies Dirichlet or automorphic GRH.
