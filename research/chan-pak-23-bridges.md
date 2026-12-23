# Two ternary completions at 23 and one Hamilton endpoint bit

**PROVED with FINITE-EXACT lemmas.** The [Paley octad comparison](paley-golay-octad-exterior-parity-at-23-and-31.md) distinguishes two families by counting exterior arrows. We can recognize both families from Hamilton paths even without a promise on the internal tournament. An affine copy of the signed Collatz numerator gives an exact tie in total counts, resolved at the endpoint.

On \(V=\mathbb F_{23}\) orient \(x\to y\) for \(y-x\in Q=\langle 2\rangle\), the eleven nonzero squares. Let \(M\) be its binary adjacency matrix. Write \(h(U)\) for the number of ordered Hamilton paths on \(U\) and \(E(U,x)\) for those ending at \(x\).

Take
\[
 A=\{0,5,11,12,15,21,22\},\qquad
 \mathcal C=\{uA+c:u\in Q,\ c\in V\},\qquad
 \mathcal D=-\mathcal C.
\]
These are the weight-seven supports in the punctured binary Golay code from the cited Paley construction and its reflection. Each family has 253 sets of size seven, called heptads. Each covers the 8,855 four-sets exactly once, since \(253\binom74=8855\) and the four-subsets cover. Thus **every four-site parent has three children in each family**. The three children are the sites added to complete its unique heptad. This defines a local branching rule. There is no assumption of a global tree.

## A Hamilton characterization among all seven-sets

For a seven-set \(U\) record the sixteen bits
\[
 e_U(x)= E(U\cup\{x\},x)\bmod 2,\qquad x\notin U.
\]
Then
\[
 e_U\equiv0\iff U\in\mathcal C,\qquad
 e_U\equiv1\iff U\in\mathcal D.
\]

Indeed, let \(w\) be the endpoint parity vector of \(U\), extended by zero elsewhere. Its weight is odd by tournament path parity (or the odd cycle formula in [THM-002](../01-canon/theorems/THM-002-ocf.md)). Appending \(x\) shows that \(e_U\) is the exterior restriction of \(b=M^{\mathsf T}w\). The image of \(M^{\mathsf T}\) is the span of the translates of \(Q\). The finite lemma below identifies its minimum nonzero weight as seven, with minimum supports exactly \(\mathcal C\). Reflection gives the corresponding statement for \(M\) and \(\mathcal D\).

If all exterior bits vanish, \(b\) has odd weight since each row of \(M\) has eleven ones. Its support lies inside \(U\), forcing equality and \(U\in\mathcal C\). If all exterior bits are one, \(\mathbf1+b\) is an even word in the same span since \(M^{\mathsf T}\mathbf1=\mathbf1\). It is supported inside \(U\), so it vanishes. Then \(M+M^{\mathsf T}=I+J\) gives \(Mw=w\). Hence \(w\) has support \(U\in\mathcal D\).

Conversely all seven endpoint counts of \(A\) are odd. As \(\mathbf1_A\) belongs to the image of the idempotent \(M^{\mathsf T}\), we have \(M^{\mathsf T}\mathbf1_A=\mathbf1_A\). Idempotence follows from the cyclic binary row polynomial squaring to itself, since \(2Q=Q\). For the reflected heptad all endpoint counts are also odd by the same finite recurrence, and \(M\) fixes its indicator. Hence \(M^{\mathsf T}\) sends that indicator to \(\mathbf1\). Square-affine relabeling proves both assertions throughout their orbits.

**FINITE-EXACT sharp gap.** Away from the two families, the weight of \(e_U\) lies between 3 and 13 inclusive, with both extremes attained. The total \(h(U)=95\) still allows twelve square-affine orbits, ten of which belong to neither family. Their exterior weights are \(7,8,9,12\) with multiplicities \(2,3,4,1\). So restricting to \(h=95\) improves the minimum distance from either constant to four.

## Two appearances of 23 in the 35 parents

Normalize the first completion to \(A\). Every possible opposite heptad is \(S=gA\) for a unique \(g(t)=c-ut\), \(u\in Q\). This reverses all arrows. On the sixteen exterior sites the ordinary count \(x\mapsto h(A\cup\{x\})\) takes **sixteen distinct values**. Consequently, for every \(x\notin A\cup S\),
\[
 h(A\cup\{x\})=h(S\cup\{x\})
 \iff x=g^{-1}x
 \iff x=c/(1+u).
\]
The first equivalence uses reversal of a Hamilton path and injectivity. The fixed point exists uniquely since \(-1\notin Q\). The same injection survives reduction modulo \(128\). Modulo \(64\) the values \(305,369\) collide.

The 253 affine maps give the following complete table for overlaps of at least four.

| overlap | fixed point inside \(A\) | fixed point outside \(A\) |
|---|---:|---:|
| 4 | 8 | 12 |
| 5 | 3 | 0 |

There are \(8+12+3=23\) distinct opposite completions sharing a parent. Weighting each overlap by its number of four-subsets gives \(8+12+3\cdot5=35\) parents. Exactly \(8+3\cdot5=23\) parents distinguish the two completions by **every** common exterior total. The other twelve each admit exactly one tie. For every parent, any two distinct common exterior sites suffice. A single endpoint parity suffices even at a tie.

## A signed tripling collision

Set \(g(t)=-(3t+1)\). Here \(3=2^8\bmod23\), so the positive numerator is a tournament automorphism and negation reverses it. The parent and the two lists of children are
\[
 A\cap gA=\{0,5,12,22\},\qquad
 A-gA=\{11,15,21\},\qquad gA-A=\{2,7,9\}.
\]
The parent has \(h=3\), both lists of one-child extensions have sorted counts \(5,5,13\), and the full completions have \(h=95\). Thus every symmetric read of the three counts, including their Nim sum, agrees. The children themselves induce a directed triangle on one side and a transitive triple on the other.

The unique exterior tie is \(17=-1/4\bmod23\). Both eight-site totals are \(275\). Paths ending at 17 number **44 and 27**, respectively. The affine branch identifies a real collision and the endpoint recovers the missing bit. This is a finite observation about distinguishing addresses. It gives no lower bound for the number of addresses hitting an arbitrary target \(p\) or \(7p\).

## Reproduction

Run `python3 -B 04-computation/experiments/chan_pak_23_bridges.py` from the repository root. The finite lemmas enumerate the \(4096\) binary row sums after deduplication, the 253 opposite maps, and one representative of each of 969 square-affine orbits on the \(\binom{23}7\) seven-sets. For Hamilton counts the only recurrence is \(E(U,x)=\sum_{y\in U,\ y\to x} E(U-\{x\},y)\) with singleton value one.
