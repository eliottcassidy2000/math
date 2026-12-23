# The derivative length law and a five-bit comparison of two integer counts

**PROVED.** The cyclic step in the
[affine tournament correspondence](tournament-affine-odd-hall-mean-correspondence.md)
uses the same staggered Rule 90 operator as a
[cooled Gilbreath strip](gilbreath-cooled-prefix-dyadic-period-and-rule90-time.md).
On dyadic cyclic words the complete distribution of the required
derivative length is independent of the choices of incoming edges
to cut. It has a geometric limit with mean two. Separately the
next bit of two absolute folds and the fourth binary digit of
a tournament product realize the same five-bit truth table.

## A law on actual necklace types

Let \(m=2^s\), let \(R\) rotate a binary word, and put \(D=1+R\).
Use the ordinary odd-weight source necklaces at the last stage of
the [derivative construction](../05-knowledge/results/circulant_necklace_bijection_20261020/CIRCULANT_NECKLACE_BIJECTION.md).
The initial derivative with the offset of the twisted action
has already been taken. Each step follows \(D\). At a target
with two predecessor necklaces cut one of the two incoming arrows.
Stop just after traversing the first cut arrow. Zero has a loop,
so prescribe the cut into zero from all ones. Count steps from
the odd-weight word, including the final arrow.

Define \(N_m(t)\) as the number of source necklaces stopping
at step \(t\). Then
\[
 N_m(m)=1,\qquad
 N_m(m-h+q)=\frac{2^{h-q-1}}{h}
 \quad(h=2,4,\ldots,m\text{ dyadic},\quad 1\le q<h/2).
\]
All other counts vanish. Thus the absent steps below \(m\)
are exactly \(m-2^i\), \(0\le i<s\). For example the 16
sources at \(m=8\) stop at depths \(1,2,3,5,8\) with
frequencies \(8,4,2,1,1\).

To see why, identify the word with a polynomial modulo
\(X^m-1=(1+X)^m\) over \(\mathbf F_2\). Rotation is multiplication
by \(X\) in a suitable indexing. Define the valuation of zero
to be \(m\). Every odd-weight word has valuation zero, and each
derivative until zero raises the valuation by one. This valuation
is unchanged by rotation.

The cut rule matches sources bijectively to necklaces whose
primitive period has even weight. Indeed an even-total word
has two complementary integrations. Translating an integration
by the output period complements it precisely when that period
has odd weight. Hence the two integrations give distinct necklaces
exactly at the specified targets. After cutting, the sources
and the tails of the removed edges are paired by disjoint paths
since each remaining indegree and outdegree is at most one. The
remaining loop at zero is isolated. Thus a source paired to a
target of valuation \(t\) always takes exactly \(t\) steps.

Repeating a word of length \(h\mid m\) contributes the multiplier
\((1+X)^{m-h}\). A word of length \(h>1\) has least period \(h\)
precisely when its own valuation \(q\) is below \(h/2\), since
having period dividing \(h/2\) means being a repeated half.
Even primitive weight requires \(q\ge1\). There are \(2^{h-q-1}\)
words at this valuation and \(h\) per primitive necklace. At
period one only zero qualifies. This proves the formula,
including \(m=1\).

**Sierpiński consequence.** Give each source necklace equal
mass. Every source has period \(m\), so the denominator is
\(2^{m-1}/m\). At \(1\le t<m/2\) the probability is exactly
\(2^{-t}\). The remaining mass is \(2^{1-m/2}\) for \(m\ge2\).
The limiting expected depth is two. For a prescribed depth
\(t<m\) a single output bit has \(2^{\operatorname{popcount}(t)}\)
formal input terms, by
\[
             (1+X)^t=\prod_{i:\,t_i=1}(1+X^{2^i}).
\]
At \(m\) the cyclic output vanishes. Thus the limiting average
number of formal terms in a single output coordinate, once
the depth is specified, is
\[
 \sum_{t\ge1}2^{-t}2^{\operatorname{popcount}(t)}
        =\prod_{i\ge0}(1+2^{1-2^i})-1
        \simeq 2.40147099.
\]
The neglected tail of the finite average is at most
\(m\,2^{1-m/2}\). The exact product comes from independent
binary choices of exponents in the generating series. This
does not count the effort of choosing the depth, comparing
necklaces or computing the full correspondence.

## The gate in the supplied attachment

Page 1 of Claude, *Public-Key Encryption from Three XORs and an AND
Gate*, December 2026, uses the Boolean expression
\[
                  F(A,B,C,X,Y)=A+B+C+XY
                     \quad\text{over }\mathbf F_2.
\]
Only the displayed expression is used here. The mathematical
question is how two elementary integer operations give these
five input coordinates. No cryptographic inference is intended.

### Two absolute folds on actual prime gaps

Let \(a,b,d\) be three nonnegative integers. Put
\(r=|a-b|,\ c=|b-d|,\ Z=|r-c|\) and write
\([z]_i=\lfloor z/2^i\rfloor\bmod 2\). The lowest bit is
\([Z]_0=[a]_0+[d]_0\), two staggered Rule 90 updates.
Assume \(c\) even. Then
\[
 [Z]_1=F\big([a]_1,[b]_1,[c]_1,\ [a]_0+[b]_0,\
                           [b]_0+[a<b]+[r<c]\big).
\]
In fact, for any nonnegative \(u,v\), the borrow in the signed
difference is \((1+[u]_0)[v]_0\). Negating it when \(u<v\)
toggles bit one precisely at an odd difference. Hence
\[
 [|u-v|]_1=[u]_1+[v]_1+
         ([u]_0+[v]_0)([v]_0+[u<v]).
\]
Apply this twice and use \([c]_0=0\). Forgetting the outer
comparison can change bit one even when the same bottom bit
survives. For example \(a,b,d=1,2,4\) gives \(r=1,c=2\)
and \(Z=1\), whereas omitting the outer sign predicts bit one
equal to one. The parity rule is exact at ties as well.
For a larger scale of the folded triangle compare the
[reflected top carry](gauss-gilbreath-top-carry-reflected-rule90-copy.md).

**FINITE-EXACT.** Take every four consecutive odd primes with
last prime at most one million and use their three successive
half-gaps as \(a,b,d\). Require \(r,c>0,\ r\ne c\) and \(c\)
even. The 29,235 surviving windows realize **all 32 input
words in each of the eight strict comparison chambers**. The
last prime at which each chamber first completes its list is
shown below. The chamber bits are \([a<b],[b<d],[r<c]\).

| Chamber | Last prime | Chamber | Last prime |
|---|---:|---|---:|
|000|257077|100|235967|
|001|726787|101|208441|
|010|206543|110|597209|
|011|182233|111|989719|

The last new example has primes \(989663,989671,989687,989719\),
giving \(4,8,16\). No infinitude of such windows or assertion
about the whole leading triangle beginning at 2 follows. These
windows disallow excluding any input word using just strict
comparisons, adjacency of these primes and the evenness of \(c\).

### The same five bits on ordinary Hamiltonian path counts

For positive odd \(h\), put \(x(h)=[h]_1+[h]_2\),
\(w(h)=[h]_3\). Direct multiplication gives
\[
 x(hk)=x(h)+x(k),\qquad
 w(hk)=w(h)+w(k)+x(h)x(k).
\]
Indeed write \(h=1+2u+4v+8w\bmod16\) and
\(k=1+2p+4q+8z\bmod16\). The two contributions \(up\)
in the fours column, one by carry and one by multiplication,
cancel there and give \(up\) in the eights column. That column
is \(w+z+uq+vp+up+vq=w+z+(u+v)(p+q)\).

This is exactly the reduction modulo two of the counting
operation in the [four-operation construction](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md).
The rule \(f\) on records \((a,u),(b,v)\) gives
\((a+b,u+v+ab)\). Encoding the two reduced bits by
\(g(a,u)=a+2u\bmod4\) gives ordinary addition with its carry.
In particular \(h\mapsto x(h)+2w(h)\bmod4\) takes multiplication
of odd numbers to addition. Its kernel on odd residues modulo 16
is precisely \(\{1,-1\}\), by checking the eight residues.
Thus \((\mathbf Z/16)^\times/\{\pm1\}\) is cyclic of order
four. Sending the class of 3 to multiplication by \(\mathrm i\)
identifies it with the Gaussian quarter-turn group. This identifies the
two groups with a specified generator, without identifying the
spaces they act on.

Take tournaments \(T,U,V\) with \(x(H(V))=0\). The ordinal
sum multiplies their Hamiltonian path counts. Therefore
\[
 w(H(T\oplus U\oplus V))
       =F\big(w(H(T)),w(H(U)),w(H(V)),x(H(T)),x(H(U))\big).
\]
All 32 input words occur. For the five specified bits
\((A,B,C,X,Y)\), use respectively \(X+2A,Y+2B,2C\)
directed triangles in the three ordinal sums, using a singleton
at zero. Indeed the powers \(1,3,9,27\) give all four pairs
\((x,w)\), in order \((0,0),(1,0),(0,1),(1,1)\).

This gives a concrete transfer in both directions. Read the five
bits of a prime window to choose a tournament whose fourth bit
equals the second bit of the folded half-gaps. Conversely use
the first recorded prime witness for the tournament bits in any
chosen chamber. The transfer preserves that output bit. It loses
everything beyond the five inputs and cannot reconstruct a
tournament or a prime sequence. Requiring the five-bit pattern
is stronger than asking for the output bit alone.

## Why the adjacent powers single out depth two

Among the positive even rungs of the
[five-adic square ladder](chan-pak-five-adic-square-ladder.md)
put \(q=3^j\), \(h=7q\), \(a=(h-1)/2,\ b=a+1\).
The canonical symmetric path uses internal vertices
\((q+1)/2,(q-1)/2\). The following three conditions are
equivalent on this family.

* The smaller internal vertex is a power of two.
* The two binary affine chain lengths are exactly \(q-1,q\).
* \(j=2\).

The first asks for \(3^j-1\) a power of two. Since \(j\) is
even, both \(3^{j/2}-1\) and \(3^{j/2}+1\) must be powers of
two differing by two. Only 2 and 4 work. This instance of
the Catalan consecutive-powers phenomenon needs no general
theorem. For the chain lengths, the formula in
[Theorem 1 on five-frames](quillen-five-frames-and-binary-matrix-ranks.md)
gives \(c(31)=8,\ c(32)=9\). For \(j\ge4\) even,
\(q\ge81\) and already \(c(b)\ge b/4+b/20-2>q\).
Thus \(31,5,4,32\) is the unique positive even-rung witness
with both properties in this prescribed family. The assertion
does not classify arbitrary paths in the square-sum graph.

At this rung the arithmetic of the digit formula also gives
\(w(3^j)=\binom j2\bmod2=1\) and \(x(3^j)=j\bmod2=0\).
The triangle pair multiplies by 9 in every order. An actual
63-path tournament still needs its own construction since
there is no 7-path starting tournament.

## Replay

The [checker](../04-computation/experiments/gilbreath_sierpinski_and_hamiltonian_parity.py)
uses a sieve for the full scan, checks every one of the 256
first windows independently by trial division including the
intervening integers, tests all odd residues modulo 16 and
enumerates the dyadic necklaces through length 16. The proof
of the distribution applies to every power of two.

    python3 -B 04-computation/experiments/gilbreath_sierpinski_and_hamiltonian_parity.py
    python3 -OB 04-computation/experiments/gilbreath_sierpinski_and_hamiltonian_parity.py
