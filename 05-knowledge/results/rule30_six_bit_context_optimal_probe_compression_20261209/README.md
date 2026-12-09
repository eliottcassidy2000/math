# Optimal six-bit Rule 30 context compression

Following the [marked Rule 30 dictionary](../rule30_cusp_mazur_15_probe_dictionary_20261209/README.md),
fix the seven initial sites from -3 to +3. After three steps the center
is the XOR of the leftmost initial bit and \(F(a,b,c,d,e,f)\), with
the other named coordinates at -2,-1,0,1,2,3 respectively. Set the
leftmost bit to zero for the calculations; choosing its other known
value complements the raw samples and changes no separation result.
For a set S of context sites write
\(\Delta_S F(x)=\bigoplus_{T\subseteq S}F(x+\mathbf1_T)\).
A derivative is one binary query in the first model; raw evaluations
are a separate cost model below.

## Optimal fixed derivative panel: six bits

Use
\[
u=\Delta_aF,\quad v=\Delta_bF,\quad
w=\Delta_{ac}F,\quad z=\Delta_{ad}F,\quad
q=\Delta_{ace}F,\quad r=\Delta_{acf}F.
\]
Let \(R=e\lor f\). Direct expansion of the three triangular Rule 30
steps gives, over \(\mathbb F_2\),
\[
 q=1+f,\quad r=1+e,\quad w=1+d+R,\quad z=1+c+R,\quad
 u=b+(1+c+R)(1+d+R),\quad v=1+a+c+cdR.
\]
This reads the last pair individually, unwraps their shared OR
to find the middle pair, then reads the left pair:
\[
 e=1+r,\quad f=1+q,\quad d=w+1+R,\quad c=z+1+R,\quad
 b=u+wz,\quad a=v+1+c+cdR.
\]
Six binary answers are necessary for 64 inputs even with adaptivity,
and six suffice without it. Working through order three, the
replay gives 21 optimal fixed panels after identifying equal or
complementary queries. All contain the two cubic query classes
represented by \(\Delta_{ace},\Delta_{acf}\).
A six-bit fixed panel must consist entirely of balanced queries
since its answer table must fill the six-cube.

The complete second jet has 60 distinct signatures: 58
singletons and two triples. Numbering the context by
\(a+2b+4c+8d+16e+32f\), the triples are
\(\{21,37,53\},\{25,41,57\}\).
No number of lower-order probes can distinguish members of either
triple; two higher-order bits are necessary in a fixed panel
and on some adaptive path. If the entire first jet (value and
six first responses) must remain, three added probes suffice:
\(\Delta_{ace},\Delta_{acf},\Delta_{aef}\).
Three are necessary because the first jet has a seven-element fiber.
So the legacy interface can be kept with 10 total bits, but is
unnecessary for optimal compression.

## Adaptive derivatives: optimal expensive-query cost 3/16

Keep worst-case total at six and allow orders through three.
The full six-level binary decision tree must split both remaining
capacity and candidate count exactly in half at every node.
For each of the two triples mark its first actual split and the
subsequent split of the remaining pair. All four marks are at
cubic queries. Charge 4 to each first split and 2 to each pair split.
For nodes shared by two marks, the two disjoint triples contribute
at least 6, 5 or 4 viable inputs at such a node (first/first,
first/pair, pair/pair), and node sizes are powers of two; the
combined charge fits the size in each case. The total number of
cubic queries summed over inputs is therefore at least 12.
Balanced subset dynamic programming reaches the bound: 56 contexts
use zero cubic queries, four use one, four use two. Thus the
average is exactly \(12/64=3/16\) under the uniform distribution.
The worst case is still two cubic queries.

## Raw evaluations at shifted contexts: another sharp answer

If one query is instead one native center evaluation \(F(x+s)\)
at a prescribed xor-shift s, every first query splits 24:40.
Six raw adaptive queries are impossible since the larger arm
would have only five further queries. The replay constructs and
verifies a seven-query tree with first query s=0.

A **fixed** raw panel requires at least 12, for a different reason.
Write \(F(x)=G(a,b,c,d)+H(a,b,c,d)(e\lor f)\).
The two-bit OR is active only at the four lower addresses
\(0,2,12,15\), verified directly from the Rule 30 formula
(\(H=1+a+c+ac+d+ad+bcd\) in binary arithmetic).
On any prescribed lower four bits, distinguishing all four
upper pairs requires at least three active queries with
different upper shifts: each active OR test singles out just
one pair. Each fixed raw sample is active at precisely four
of the sixteen possible lower addresses. Double counting gives
\(4m\ge16\cdot3\), i.e. \(m\ge12\). Equality is achieved by
\[
 0,17,20,21,32,33,36,37,50,51,58,59
\]
as xor masks in the displayed bit order. Their signatures are
all distinct. The six-derivative panel above uses 15 distinct
raw samples if its differences are materialized directly,
so choosing the oracle model really does change the answer.

Run the two JS replays independently. This is a finite exact
three-step context result, not a fixed-seed or asymptotic
Rule 30 center-column result.
