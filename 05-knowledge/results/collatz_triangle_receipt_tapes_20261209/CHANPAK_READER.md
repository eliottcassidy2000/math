# Turn the hidden Collatz pointer into an absolute Chan–Pak count

## 1. One additional vertex reads both tape coordinates

Start with a singleton chain A of length a, a directed triangle C, and a singleton chain B of length b, in that order. Assume a,b≥1. This is the raw receipt of order \(n=a+b+3\) and Hamilton count 3. Add one vertex x that beats all of A, loses to all of B, and loses to exactly one vertex of C. Call the resulting tournament \(R(a,b)\). It is strong: x, A, a spanning path of C, B, x is a directed Hamilton cycle. The exact readout is
\[
 \boxed{H(R(a,b))=12\cdot 2^{a+b}-9\cdot 2^a-6\cdot 2^b+11.}
\]
Changing the contact so that x loses to two triangle vertices interchanges the coefficients 9 and 6. The two readings differ by \(3(2^a-2^b)\), with sign reading which side is wider and, when nonzero, 2-adic valuation reading the smaller width.

**Proof.** Use the repository's odd-cycle packing identity: a set of j vertex-disjoint directed odd cycles contributes \(2^j\) to H, with all unused vertices filled by singletons. Before adding x there is just the triangle C. Every new cycle is x and a path in the ordered core, starting at an out-neighbor of x and ending at an in-neighbor. If the path has even length measured in vertices, the cycle is odd. Put \(U=(1+z)^a-1,\ V=(1+z)^b-1,\ F=1+3z+3z^2+3z^3,\ L=z+z^2+z^3\). For t=1 or 2 in-neighbors of x in C, the path polynomial is
\[
 UVF+ t UL+(3-t)VL+(z^2+z^3).
\]
The four terms allow both chains, only A, only B, or neither. In particular a mixed cut of the triangle has one two-vertex path and one three-vertex path starting outside the in-neighbor set and ending inside. To be disjoint from C, the cycle instead has polynomial \(UV\). Take even parts by evaluating at 1 and −1, weighing new cycles by 2 and the disjoint packs with C by 4. With U=V=−1 at z=−1, the first polynomial evaluates to 1. Expansion gives
\[
 12\cdot2^{a+b}-(12-3t)2^a-(3+3t)2^b+11,
\]
as claimed.

The one reading for t=1 is already injective in \((a,b)\). For fixed \(w=a+b\), writing \(z=2^a\) makes the deficit from \(12\cdot2^w+11\) equal to \(9z+6\cdot2^w/z\). If two different positive powers of 2 gave the same deficit, their product would be \(2^{w+1}/3\), impossible. Different total widths have disjoint ordered bands: the minimum over width w is \((15/2)2^w-1\) (the largest deficit is at \(a=w-1\)), and the maximum at width w−1 is strictly less than \(6\cdot2^w+11\). For w≥3 the former is at least the latter strict bound. Thus H by itself decodes the order and the prefix length. For example the 27 certificate uses (15,9) and the 23 certificate (1,19); their reader totals are 201,028,619 and 9,437,177, in that order.

The reader is a strong tournament with an absolute total, whereas the tape itself is a non-strong tournament of fixed H. In this family numerical descent of the seed implies numerical descent of the reader total, for *any* child marker (provided both gaps are nonempty). This neither solves Collatz nor supplies an order-descent rule for every prescribed Chan–Pak count. The image below X has size \(O((1+\log X)^2)\); a useful marked encoding is not a universal inverse.

## 2. A literal seven-adic rail

All reader counts are 5 modulo 6. Reading a,b modulo 3 shows that 7 divides H exactly when \(a\equiv0,\ b\equiv1\bmod3\). For clarity the nine mod-7 remainders, with rows and columns ordered 1,2,0, are \((1,2,4),(3,3,3),(0,5,1)\). For any fixed \(b\equiv1\bmod3\), write \(a=3j\). Now H equals
\[
 (12\cdot2^b-9)8^j-(6\cdot2^b-11).
\]
The two coefficients are units mod 7 with ratio 1 mod 7. Since \(v_7(8^s-1)=1+v_7(s)\), powers of 8 exhaust the principal units modulo \(7^r\) with period \(7^{r-1}\). Hence for each r a single exponent class gives divisibility by \(7^r\), and exactly six of its seven lifts give valuation precisely r. Arbitrarily large strong witnesses exist for every specified positive valuation. At \(b=1\) the rail is \(15\cdot8^j-1\); its first term is 119=7·17. No primality statement is made for later quotients.

This is the same *construction* as the packet inverse on a different clock: in Collatz, solve for the number of even moves against \(3^k\); in the reader, solve for the tape width against \(7^r\). In both cases one unit calculation places an actual object, not just a residue of an unspecified witness.

## 3. Exact capacity of tapes at fixed Hamilton count

For any realizable fixed H=q, strip singleton strong components. The remaining **ordered** word W of nontrivial strong components has product q; write \(\ell(W)\) for its length and \(s(W)\) for its total order. There are only finitely many words: each strong order is bounded by its H (by cutting a Hamilton cycle), and each factor contributes at least 3. Reinsert arbitrary singleton runs in the \(\ell(W)+1\) gaps. Because the strong components are intrinsically and totally ordered, this counts isomorphism classes exactly:
\[
 \sum_{N\ge0}A_q(N)z^N
 =\sum_W\frac{z^{s(W)}}{(1-z)^{\ell(W)+1}},\qquad
 A_q(N)=\sum_{W:s(W)\le N}\binom{N-s(W)+\ell(W)}{\ell(W)} .
\]
Here \(A_1(0)=1\) by the empty board convention. The family for prime q (or q=7p with 7 unrealizable and p prime) has just one nonsingleton component per word. Its eventual count is linear with slope the number of strong witnesses of that total. Thus a known prime or sevenfold witness can carry a variable pointer while leaving its absolute total intact; a missing witness supplies no tape at all. The analogue of the micro/macro boundary is explicit: after the largest stripped order, the class count is a fixed polynomial. This is a capacity formula, not a new existence conjecture.

For a tape of exactly d triangles, the exact capacity is \(\binom{N-2d}{d}\) for \(N\ge3d\), with H fixed at \(3^d\). This is also the leading term, to degree d, of the whole fixed-\(3^d\) family: d nonsingleton factors force every factor to be 3, whose only strong witness is a triangle. If H may vary, using all mono/triangle tapes gives the recurrence \(A(N)=A(N-1)+A(N-3)\) by reading the first SCC. Ranking and unranking follow the two branches recursively, the gap-three version of the older no-adjacent-digit/Ferrers code. The exponential capacity comes with changing H; it cannot be claimed on a single prime rail.

Inside the fixed H=3 tape a physical handoff needs only the difference between positions. If the accepted child at order m wants c singletons before its triangle, the parent can delete n−m singletons without moving the triangle iff \(a\in[c,c+n-m]\). Otherwise first slide the triangle to the nearest endpoint of this interval, then delete. This minimizes slides among simple triangle-slide/singleton-delete paths; each slide uses the three flips from the main proof. The child, not the parent, supplies its own checkpoint. 
