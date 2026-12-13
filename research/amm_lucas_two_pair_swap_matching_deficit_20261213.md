# Word-dependent single swaps can miss the fair optimum for Lucas bands

[Hadamard's optimal swap matching for the length-one XOR band](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da)
does not extend to all [actual cap-three Lucas bands](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489).
There is an exact infinite-family deficit already for length two.

Let n=m+4, and give the first two and last two positions their
own blocks, with m unselected gap positions. Use high bit
H=(product on the first pair) XOR (product on the last pair).
This is an actual Lucas band whenever n−2 is a power of two:
there are exactly two interval starts, 0 and n−2. A one-swap
rejection scheme here means an accepting involution which preserves
weight and pairs opposite H values by one transposition. The
involution may depend on the entire word.

## Exact matching curve in every layer

On weight w set C_j=binom(m,w−j), with out-of-range values zero.
The H=0 words with both marked pairs empty form an isolated
bank of size C_0. The rest of the opposite-output swap graph
has five banks, in this order:

| Bank | Marked pair weights up to reflection | H | Size |
|---|---|---:|---:|
| X | (1,0) | 0 | x=4 C_1 |
| A | (2,0) | 1 | a=2 C_2 |
| Y | (1,1) | 0 | y=4 C_2 |
| B | (2,1) | 1 | b=4 C_3 |
| Z | (2,2) | 0 | z=C_4 |

Cross edges are exactly between consecutive nonempty banks in
this displayed path, without skipping any empty bank. To check:
a swap either moves one 1 between marked blocks or between
a marked block and the gap; keeping only parity-changing
completions gives precisely these four adjacencies. An empty
pair cannot become full by one swap.

Permuting the m gap slots, permuting within the two pairs, and
reflecting the pairs is transitive on each listed bank. Average
any fractional vertex cover over this group. It becomes a
cover of the weighted bank path of the same cost. Conversely
every weighted path cover lifts to the whole word graph.
The bipartite weighted path has an integral optimum, by the
shared-threshold argument in the length-one proof. Consequently
the largest matching of actual opposite words has size

    ν_w = min(a+b, x+y+z, a+y+z, b+x+y).

For example, this follows by taking X,Y,Z as the donor side:
X is restricted to A, Z to B, and Y has both choices.
The only possible positive Hall deficits among subsets of the
three banks are dominated by x−a, z−b, or x+y+z−a−b.
The path description also handles empty banks because a zero
capacity has no cost or available matching slots. The best
one-swap acceptance contains 2ν_w words of weight w.

At n=10, w=6 the two outputs have sizes 100 and 110. The
minority contains the word with all six gap slots on and both
pairs empty, so it is not fully matchable. The formula gives
ν_6=99: 198 accepted words instead of the unrestricted 200.
This is a true Lucas band, not an arbitrary union of intervals.

## The deficit does not disappear on long bands

Let p=1/sqrt(2). In any layer w=pn+o(n), the law of the four
marked bits tends to independent Bernoulli(p). There is no
need to assume any independence about prime data. Normalize
each bank by binom(n,w); the five limiting masses are

    x=4p(1−p)^3,  a=2p²(1−p)²,  y=4p²(1−p)²,
    b=4p³(1−p),  z=p^4.

Here x<a and z<b, the H=1 mass tends to 1/2, and the
nonisolated H=0 mass tends to 1/2−(1−p)^4. Hence the
minimum in the formula tends to this latter mass. For
iid input with common bias p, the weight concentrates at
w=pn+o(n) and the optimal single-swap total acceptance tends
to

    1−2(1−1/sqrt(2))^4 = 6 sqrt(2)−15/2 = 0.98528....

With no one-swap constraint the exact balanced-layer optimum
tends to 1, because both output classes have asymptotic mass
1/2 in the central layers. Thus the limitation persists at
a fixed unknown-bias instance as the gap grows, including
along n=2^k+2. It is a failure of the one-swap matching
restriction, not a claim about the original AMM deadline.

## Two swaps restore the information-theoretic optimum, for every layer

The [ten-slot repair](https://github.com/eliottcassidy2000/math/commit/11a73aa945fb674a76c87d8e9e2b2c485c26dfc4)
generalizes to every gap size. Allow opposite-output pairs at
distance at most two transpositions. The formerly isolated bank
I of size C_0 can reach A by filling one pair, but cannot reach B
(which needs three marked ones). Each of X,Y,Z can reach each of
A,B whenever both banks exist. For the new contacts, X→B fills one
slot in each pair using two gap ones and Z→A moves two ones of
one pair to the gap. Therefore, with Q=x+y+z, the capacity matching
size is min(I+Q,a+b,Q+a), using the same symmetric-cover argument.

If I≤a, the third quantity is at least I+Q. Otherwise the
nontrivial case w≥3 with C_0,C_3>0 has
C_2/C_0<1/2 by I>a. The binomial ratios
r_j=C_(j+1)/C_j decrease in j on their common support, so
r_2≤r_1≤sqrt(C_2/C_0)<1. Thus b=4C_3≤4C_2≤Q.
If C_3=0 the same inequality is immediate; if I>0 and C_3>0
then C_2 is also positive. In all cases the third quantity is
irrelevant. Two swaps attain min(I+Q,a+b), the unrestricted
optimum, in every Hamming layer.

For w the nearest integer to pn with p=1/sqrt(2), the cold
side is the minority for all sufficiently large n. Indeed if
q=(w)_2/(n)_2 and r=(w)_4/(n)_4, then the hot mass is
2q(1−q)+2(q²−r)=1/2+8p³(1−p)/n+O(n^−2).
The inequalities x+I<a and z<b hold there for sufficiently
large n by the strict limiting ratios. One can reserve exactly
I slots in A for the two-swap donors and match X,Y,Z by one swap
using the path Hall conditions. So exactly I pairs require the
second swap in a saturation matching in these central layers:
the original isolated bank is the entire repair budget.

## Exact bias phase of the asymptotic one-swap loss

At a fixed iid bias p∈(0,1), put q=1−p. As the gap grows,
normalized bank weights converge in probability to
x=4pq³, a=2p²q², y=4p²q², b=4p³q, z=p⁴.
Of the four matching cuts, only the first two can be strictly
smallest: b−y−z=−p²(3p−2)²≤0 and x+y−a≥0.
Hence the limiting acceptance is

    2 min(2p²(1−p²), 1−2p²(1−p²)−(1−p)^4).

Without the swap restriction its limit is 4p²(1−p²).
The deficit is positive precisely for 2/3<p<sqrt(3)−1,
and there equals twice the difference of the arguments, since

    4p²(1−p²)+(1−p)^4−1
      = −p(3p−2)(p²+2p−2).

At either endpoint the limiting deficit is zero.
